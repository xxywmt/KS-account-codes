setwd('D:\\KS项目\\公众号文章\\Bulk多组差异基因分析函数')

#一、两组分析（样本数相等）-------------------------------------------------------------------

df1 <- read.csv("Two_group.csv", header = T, row.names = 1)
colnames(df1)
# [1] "Cancer1" "Cancer2" "Cancer3" "Health1" "Health2" "Health3"

meta1 <- data.frame(Cancer=c("Cancer1" ,"Cancer2" ,"Cancer3"),
                    Health=c("Health1", "Health2", "Health3"))

deg1_Deseq2 <- KS_bulkRNA_MultiGroup_DEGs(exprSet = df1,
                                          meta = meta1,
                                          methods = "DESeq2",
                                          test = "Cancer",
                                          control = "Health",
                                          repNum1 = 3,
                                          repNum2 = 3)


deg1_edgeR <- KS_bulkRNA_MultiGroup_DEGs(exprSet = df1,
                                          meta = meta1,
                                          methods = "edgeR",
                                          test = "Cancer",
                                          control = "Health",
                                          repNum1 = 3,
                                          repNum2 = 3)

deg1_limma <- KS_bulkRNA_MultiGroup_DEGs(exprSet = df1,
                                         meta = meta1,
                                         methods = "limma",
                                         test = "Cancer",
                                         control = "Health",
                                         repNum1 = 3,
                                         repNum2 = 3)


#二、两组分析（样本数不同）-------------------------------------------------------------------

df4 <- read.csv("two_diff_group.csv", header = T, row.names = 1)
colnames(df4)
# [1] "HC_1"  "HC_2"  "HC_3"  "HC_4"  "PPC_1" "PPC_2" "PPC_3" "PPC_4" "PPC_5" "PPC_6"

meta4 <- data.frame(HC=c("HC_1","HC_2","HC_3","HC_4","",""),
                    PPC=c("PPC_1","PPC_2","PPC_3","PPC_4","PPC_5","PPC_6"))

deg4_Deseq2 <- KS_bulkRNA_MultiGroup_DEGs(exprSet = df4,
                                          meta = meta4,
                                          methods = "DESeq2",
                                          test = "PPC",
                                          control = "HC",
                                          repNum1 = 6,
                                          repNum2 = 4)

deg4_edgeR <- KS_bulkRNA_MultiGroup_DEGs(exprSet = df4,
                                          meta = meta4,
                                          methods = "edgeR",
                                          test = "PPC",
                                          control = "HC",
                                          repNum1 = 6,
                                          repNum2 = 4)


deg4_limma <- KS_bulkRNA_MultiGroup_DEGs(exprSet = df4,
                                         meta = meta4,
                                         methods = "limma",
                                         test = "PPC",
                                         control = "HC",
                                         repNum1 = 6,
                                         repNum2 = 4)

#韦恩图
deg4_Deseq2_sig <- deg4_Deseq2[which(abs(deg4_Deseq2$log2FoldChange)>0 & deg4_Deseq2$pvalue <=0.05),]
deg4_edgeR_sig <- deg4_edgeR[which(abs(deg4_edgeR$logFC)>0 & deg4_edgeR$PValue <=0.05),]
deg4_limma_sig <- deg4_limma[which(abs(deg4_limma$logFC)>0 & deg4_limma$P.Value <=0.05),]


library(ggvenn)
library(tidyverse)
Venn_list <- list(deg4_Deseq2_sig=rownames(deg4_Deseq2_sig),
                  deg4_edgeR_sig=rownames(deg4_edgeR_sig),
                  deg4_limma_sig=rownames(deg4_limma_sig))
#使用list_to_data_frame将list转化为data.frame
data_veen = list_to_data_frame(Venn_list)

ggvenn(Venn_list,
       show_percentage = T,
       show_elements = F,
       text_size=3,
       digits = 1,
       set_name_size=4,
       stroke_color = "grey30",
       fill_color = c("#FF8C00","#4DAF4A","#B64E89"),
       set_name_color = c("#FF8C00","#4DAF4A","#B64E89"))




#三、多组分析-------------------------------------------------------------------

df2 <- read.csv("test_counts.csv", header = T, row.names = 1)
meta2 <- data.frame(X8_d14 = c("X8_d14_1","X8_d14_2","X8_d14_3","X8_d14_4","X8_d14_5","X8_d14_6"),
                    X8_d1 = c("X8_d1_1","X8_d1_2","X8_d1_3","X8_d1_4","X8_d1_5","X8_d1_6"),
                    C4_d14=c("C4_d14_1","C4_d14_2","C4_d14_3","C4_d14_4","C4_d14_5","C4_d14_6"),
                    C4_d1=c("C4_d1_1","C4_d1_2","C4_d1_3","C4_d1_4","C4_d1_5","C4_d1_6"),
                    NC_d14=c("NC_d14_1","NC_d14_2","NC_d14_3","NC_d14_4","NC_d14_5","NC_d14_6"),
                    NC_d1=c("NC_d1_1","NC_d1_2","NC_d1_3","NC_d1_4","NC_d1_5","NC_d1_6"))

deg2_Deseq2 <- KS_bulkRNA_MultiGroup_DEGs(exprSet = df2,
                                          meta = meta2,
                                          methods = "DESeq2",
                                          separator="_")




deg2_edgeR <- KS_bulkRNA_MultiGroup_DEGs(exprSet = df2,
                                          meta = meta2,
                                          methods = "edgeR",
                                          separator="_")



deg2_limma <- KS_bulkRNA_MultiGroup_DEGs(exprSet = df2,
                                         meta = meta2,
                                         methods = "limma",
                                         separator="_")



#四、多组test------------------------------------------------------------------

df3 <- read.csv("count_gene.csv", header = T, row.names = 1, check.names = F)
colnames(df3)
# [1] "Fbrain 1" "Fbrain 2" "Fbrain 3" "Fbrain 4" "Fhom 1"   "Fhom 2"   "Fhom 3"  
# [8] "Mbrain 1" "Mbrain 2" "Mbrain 3" "Mbrain 4" "Mbrain 5" "Mhom 1"   "Mhom 2"  
# [15] "Mhom 3"   "Mhom 4" 

meta3 <- data.frame(Mhom = c("Mhom 1","Mhom 2", "Mhom 3","Mhom 4",""),
                    Fhom  = c("Fhom 1","Fhom 2","Fhom 3","",""),
                    Mbrain=c("Mbrain 1","Mbrain 2","Mbrain 3","Mbrain 4","Mbrain 5"),
                    Fbrain=c("Fbrain 1","Fbrain 2","Fbrain 3","Fbrain 4",""))

deg3_Deseq2 <- KS_bulkRNA_MultiGroup_DEGs(exprSet = df3,
                                          meta = meta3,
                                          methods = "DESeq2",
                                          separator=" ")


deg3_edgeR <- KS_bulkRNA_MultiGroup_DEGs(exprSet = df3,
                                         meta = meta3,
                                         methods = "edgeR",
                                         separator=" ")

deg3_limma <- KS_bulkRNA_MultiGroup_DEGs(exprSet = df3,
                                         meta = meta3,
                                         methods = "limma",
                                         separator=" ")



#-------------------------------------------------------------------------------


















