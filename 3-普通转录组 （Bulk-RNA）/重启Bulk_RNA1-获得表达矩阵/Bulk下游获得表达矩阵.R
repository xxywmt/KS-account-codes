
# ==============================================================================
#                            Bulk RNA-seq下游分析
# ==============================================================================

# ===========================数据读入和基本整合=================================
#这里读入的数据是featureCount定量的样本count
setwd("D:/KS科研分享与服务公众号/Bulk")
a <- dir("./")#当前文件夹下的文件
filelist <- list()
for (i in 1:length(a)){
  data <- read.table(a[i], header = T)
  data <- data[,c(1,7)]
  filelist[[i]] <- data
}
#合并数据，只留下count和gene_id列
my_data <- do.call("cbind", filelist)
my_data <- my_data[, -c(seq(3, 24, 2))]#去除不需要的列
#将ENSEMBL后面的版本号去除
ENSEMBL <- gsub("\\.\\d*", "", my_data$Geneid)
row.names(my_data) <- ENSEMBL
my_data <- my_data[, -1]
my_data <- cbind(ENSEMBL, my_data)
colnames(my_data)<- c("ensembl_gene_id","Fbrain1","Fbrain2","Fbrain3",
                      "Fbrain4","Fhom1","Fhom2","Fhom3","Mbrain1",
                      "Mbrain2","Mbrain3","Mbrain4","Mbrain5","Mhom1",
                      "Mhom2","Mhom3","Mhom4")#对应样本名添加上

# =================将ensembl_gene_id转化为gene_symbol===========================
library(biomaRt)
library(curl)
#我这里的示例是人的
mart = useMart('ensembl')
listDatasets(mart)
mart <- useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
# mouse <- useMart('ensembl',dataset = "mmusculus_gene_ensembl")
my_ensembl_gene_id <- row.names(my_data)
human_symbols <- getBM(attributes = c("ensembl_gene_id", "external_gene_name", "description"),
                       filters = "ensembl_gene_id", values = my_ensembl_gene_id,mart = mart)

rowcount <- merge(my_data, human_symbols, by = "ensembl_gene_id")
write.csv(rowcount, file = "rowcount_genesymbol.csv")

# =================去除没有注释到的基因、处理重复的gene_symbol==================
#将一些新的转录本、没有基因名的行去除（因为一般研究中也不涉及新转录本）
rowcount[, "external_gene_name"][rowcount[, "external_gene_name"]==""] = NA
rowcount <- na.omit(rowcount)

#去除重复的基因名，参考：https://zhuanlan.zhihu.com/p/513309653
#这里使用的方法是将具有相同gene symbol的count合并
library(tidyverse)
library(data.table) 

table(duplicated(rowcount$external_gene_name)) #查看重复的基因
# FALSE  TRUE 
# 40322  1439 
head(sort(table(rowcount$external_gene_name),decreasing = T),500)#看看具体哪些基因重复
count_gene <- aggregate(rowcount[,2:17], by=list(rowcount$external_gene_name), FUN=sum)
rownames(count_gene) <- count_gene$Group.1
count_gene <- count_gene[, -1]
write.csv(count_gene, file = 'count_gene.csv')

#至此我们就拿到了注释好的count矩阵，接下来就可以进行差异分析了。