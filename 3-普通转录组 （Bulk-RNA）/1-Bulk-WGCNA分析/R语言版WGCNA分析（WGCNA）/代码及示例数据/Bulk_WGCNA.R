#==============================================================================#
#                                                                              #
#                 普通数据（Bulk RNA/蛋白组）WGCNA分析详细流程                 #
#                                                                              #
#==============================================================================#

#原论文::https://bmcbioinformatics.biomedcentral.com/articles/10.1186/1471-2105-9-559#additional-information

BiocManager::install('WGCNA')
library(WGCNA)
library(ggplot2)
library(ggrepel)
enableWGCNAThreads(8)#R语言运行比较慢，可设置线程（量力而行），示例而已
setwd("/home/tq_ziv/data_analysis/WGCNA/Bulk WGCNA/")

#==============================================================================#
#                 1、读入表达数据和表型数据，例如这里Bulk RNA FPKM             #
#==============================================================================#
#读入数据并检查

human_data <- read.csv('GSE44183_human_expression_mat.csv', header = T, row.names = 1,check.names = F)
human_data <- t(human_data)#分析数据需要转置，行为样本，列为基因/蛋白
dim(human_data)
# 29 14766
human_data <- data.frame(human_data)
rownames(human_data)
# [1] "oocyte1"     "oocyte2"     "oocyte3"     "pronuclear1" "pronuclear2" "pronuclear3"
# [7] "zygote1"     "zygote2"     "2_cell1"     "2_cell2"     "2_cell3"     "4_cell1"    
# [13] "4_cell2"     "4_cell3"     "4_cell4"     "8_cell1"     "8_cell2"     "8_cell3"    
# [19] "8_cell4"     "8_cell5"     "8_cell6"     "8_cell7"     "8_cell8"     "8_cell9"    
# [25] "8_cell10"    "8_cell11"    "morula1"     "morula2"     "morula3"   


#如果有整理好的表型数据或者临床数据直接读入即可，和表达数据的样本分组对应即可
#这里我们的数据比较简单，所以直接构建一个即可
datTraits <- data.frame(sample_id = rownames(human_data),
                        group = c(rep("oocyte",3),rep("pronuclear",3),rep("zygote",2),
                                  rep("2_cell",3),rep("4_cell",4),rep("8_cell",11),
                                  rep("morula",3)))
# write.csv(datTraits, file = 'datTraits.csv')
rownames(datTraits) <- datTraits$sample_id
 

#检查下数据，检查数据中的缺失、离群
gsg = goodSamplesGenes(human_data, verbose = 3)
gsg$allOK
gsg$goodSamples

#本示例数据数据ok，如果数据有不好的，可通过以下代码过滤
if (!gsg$allOK){
  # Optionally, print the gene and sample names that were removed:
  if (sum(!gsg$goodGenes)>0) 
    printFlush(paste("Removing genes:", paste(names(human_data)[!gsg$goodGenes], collapse = ", ")));
  if (sum(!gsg$goodSamples)>0) 
    printFlush(paste("Removing samples:", paste(rownames(human_data)[!gsg$goodSamples], collapse = ", ")));
  # Remove the offending genes and samples from the data:
  human_data = human_data[gsg$goodSamples, gsg$goodGenes]
}


#做一下聚类图看看样本情况，是否有离群值
#binarizeCategoricalColumns函数构建一个trait数据，这个函数挺有用，这里是为了聚类指示样本
datTraits1 <- datTraits[,2] 
datTraits1 <- as.data.frame(datTraits1)
rownames(datTraits1) <- datTraits$sample_id

pheno <- binarizeCategoricalColumns(datTraits1, dropFirstLevelVsAll = F,minCount=0)
colnames(pheno)
pheno <- pheno[,c("datTraits1.oocyte.vs.all","datTraits1.pronuclear.vs.all",
                  "datTraits1.zygote.vs.all", "datTraits1.2_cell.vs.all",
                  "datTraits1.4_cell.vs.all", "datTraits1.8_cell.vs.all",
                  "datTraits1.morula.vs.all")]
colnames(pheno) <- c('oocyte','pronuclear','zygote','2_cell','4_cell','8_cell','morula')


#样本聚类
sampleTree = hclust(dist(human_data), method = "average")
traitColors = numbers2colors(pheno,signed=T)

# 做一个聚类图，下面显示样本
pdf("1.traits_samples.pdf", width = 8, height = 4)
plotDendroAndColors(sampleTree, traitColors,
                    groupLabels = names(pheno),
                    main = "Sample dendrogram and trait heatmap",
                    addTextGuide=T,cex.colorLabels=1,
                    cex.dendroLabels = 1)
dev.off()


#------------------------------------------------------------------------------
#如下可以不跑
#用ggtree做一个聚类树
library(ggtree)
sampleTree = hclust(dist(human_data), method = "average")

col_cluster <- setNames(c(rep("#AEC7E8",3),rep("#FFBB78",3),
                          rep("#9467BD",2),rep("#7200DA",3),
                          rep("#17BECF",4),rep("#FF7F0E",11),
                          rep("#2CA02C",3)),
                        c("oocyte1","oocyte2","oocyte3",
                          "pronuclear1","pronuclear2","pronuclear3",
                          "zygote1","zygote2",
                          "2_cell1","2_cell2","2_cell3",
                          "4_cell1","4_cell2","4_cell3","4_cell4",
                          "8_cell1","8_cell2","8_cell3","8_cell4",
                          "8_cell5","8_cell6","8_cell7","8_cell8","8_cell9",    
                          "8_cell10","8_cell11",
                          "morula1","morula2","morula3"))
# #绘制聚类图
p <- ggtree(sampleTree) +  #聚类树
  geom_tippoint(size = 2, color=col_cluster) +  #不要节点的时候设置为0， color设置颜色，这里不同的组使用不同的颜色
  xlim_tree(0.1)+#树的长度
  geom_tiplab(hjust = -0.5, color=col_cluster)#设置树端文字和颜色


#设置聚类树的分组
cluster_tree<-list(oocyte = c("oocyte1","oocyte2","oocyte3"),     
                   pronuclear=c("pronuclear1","pronuclear2","pronuclear3"),
                   zygote=c("zygote1","zygote2"),     
                   cell2=c("2_cell1","2_cell2","2_cell3"),     
                   cell4=c("4_cell1","4_cell2","4_cell3","4_cell4"),     
                   cell8=c("8_cell1","8_cell2","8_cell3","8_cell4",
                           "8_cell5","8_cell6","8_cell7","8_cell8","8_cell9",    
                           "8_cell10","8_cell11"),   
                   morula=c("morula1","morula2","morula3") )#根据上面的聚类结果设置分组，存储为list
library(treeio)
tree1 <- as.phylo(sampleTree)#将hclust组的tree对象转化为phylo
tree2<-groupOTU(tree1,cluster_tree)#将分组添加到tree


# MRCA(tree2, "8_cell1","8_cell2","8_cell3","8_cell4",
#      "8_cell5","8_cell6","8_cell7","8_cell8","8_cell9",    
#      "8_cell10","8_cell11")

ggtree(tree2, #聚类树
       aes(color=group), #分组颜色
       size=1) +  #树枝大小
  guides(color ="none")+#不要legend
  scale_color_manual(values = c("black","#AEC7E8","#FFBB78",
                                "#9467BD","#7200DA","#17BECF","#FF7F0E","#2CA02C"))+
  geom_highlight(node = 33, fill="#9467BD")+
  theme_tree2()+ 
  coord_cartesian(xlim=c(0,20000))+
  geom_cladelabel(node=33,label="8-cell", offset=10,barsize =1,color=c("black","#9467BD"), fontsize = 4)+ 
  geom_cladelabel(node=34,label="Morula",offset=10,barsize =1,color=c("black","#7200DA"), fontsize = 4)+ 
  geom_cladelabel(node=46,label="Pronuclear",offset=10,barsize=1,color=c("black","#FF7F0E"), fontsize = 4)+ 
  geom_cladelabel(node=49,label="oocyte",offset=10,barsize=1,color=c("black","#17BECF"), fontsize = 4) + 
  geom_cladelabel(node=7,label="zygote",offset=10,barsize=1,color=c("black","#2CA02C"), fontsize = 4)+ 
  geom_cladelabel(node=8,label="zygote",offset=10,barsize=1,color=c("black","#2CA02C"), fontsize = 4) + 
  geom_cladelabel(node=35,label="2-cell",offset=10,barsize=1,color=c("black","#AEC7E8"), fontsize = 4) + 
  geom_cladelabel(node=41,label="4-cell",offset=10,barsize=1,color=c("black","#FFBB78"), fontsize = 4) 



#==============================================================================#
#                               2、确定软阈值                                  #
#==============================================================================#
powers = c(c(1:10), seq(from = 11, to=20, by=1))
sft = pickSoftThreshold(human_data,#转置的表达矩阵
                        powerVector = powers,
                        verbose = 5)
#作图
pdf("2.softpower.pdf", width = 8, height = 5)
par(mfrow = c(1,2))

plot(sft$fitIndices[,1], 
     -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",
     ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"));

text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2], labels=powers,cex=0.9,col="red");
abline(h=0.9, col="red")

# Mean connectivity as a function of the soft-thresholding power
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=0.9,col="red")
dev.off()

#-----------------------------------------------------------------------------
#当然了，这个作图你需要修饰的话，也可以提取数据用ggplot完成
data_sft = data.frame(x=sft$fitIndices[,1],
                      y=-sign(sft$fitIndices[,3])*sft$fitIndices[,2])

p1 <- ggplot(data_sft, aes(x,y))+
  geom_point(color='#2f5688', size=5)+
  labs(x='Soft Threshold (power)',y='Scale Free Topology Model Fit,signed R^2',
       title = 'Scale independence')+
  theme_bw()+
  theme(axis.text = element_text(colour = 'black', size = 10),
        legend.position = "none")+
  geom_text(aes(label=x, color='red'), size=3)+
  geom_hline(yintercept = 0.9, linewidth=0.5)

data_mean <- data.frame(x=sft$fitIndices[,1], y=sft$fitIndices[,5])
p2 <- ggplot(data_mean, aes(x,y))+
  geom_point(color='#2f5688', size=5)+
  labs(x='Soft Threshold (power)',y='Mean Connectivity',
       title = 'Mean connectivity')+
  theme_bw()+
  theme(axis.text = element_text(colour = 'black', size = 10),
        legend.position = "none")+
  geom_text(aes(label=x, color='red'), size=3)

p1+p2

#sft$powerEstimate返回的是最佳的阈值，但是具体采用哪个，需要实际运行探索

#软阈值的数值确定一般是选择Scale independence靠近0.9的数字。或者
#Mean connectivity中最靠近0的数字。可以看到9可能就是选择的合适阈值，
#其实用ggplot用点表示出来之后，看阈值也更加清晰。

#==============================================================================#
#                               3、网络构建（1）                               #
#==============================================================================#
#power选择9,构建邻接矩阵
softPower = 9
adjacency = adjacency(human_data, power = softPower,type="signed")
#“signed”表示将  不连接强负相关的基因表达谱，原文中使用signed
#邻接矩阵转为拓扑重叠
TOM = TOMsimilarity(adjacency, TOMType = "signed")
dissTOM = 1-TOM

# Call the hierarchical clustering function
geneTree = hclust(as.dist(dissTOM), method = "average")
# Plot the resulting clustering tree (dendrogram)
sizeGrWindow(12,9)
plot(geneTree, xlab="", sub="", main = "Gene clustering on TOM-based dissimilarity",
     labels = FALSE, hang = 0.04)


#使用动态混合树切割算法来切割层次聚类树
# We like large modules, so we set the minimum module size relatively high:
minModuleSize = 50;#按照自己的需求设定大小，最小模块大小
# Module identification using dynamic tree cut:
dynamicMods = cutreeDynamic(dendro = geneTree, 
                            distM = dissTOM,
                            deepSplit = 2, pamRespectsDendro = FALSE,
                            minClusterSize = minModuleSize, 
                            method = 'tree')

dynamicColors = labels2colors(dynamicMods)#为每个module赋予颜色
# table(dynamicColors)#查看基因分成了多少module、每个module的基因

# Plot the dendrogram and colors underneath
sizeGrWindow(8,6)
plotDendroAndColors(geneTree, dynamicColors, "Dynamic Tree Cut",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05,
                    main = "Gene dendrogram and module colors")


#合并模块（对相关性比较高的模块）
#计算特征基因eigengenes
MEList = moduleEigengenes(human_data, colors = dynamicColors)
MEs = MEList$eigengenes
# Calculate dissimilarity of module eigengenes
MEDiss = 1-cor(MEs);
#对模块eigengenes进行聚类
METree = hclust(as.dist(MEDiss), method = "average");
# Plot the result
sizeGrWindow(7, 6)
plot(METree, main = "Clustering of module eigengenes",
     xlab = "", sub = "")

MEDissThres = 0.3#cut为0.3，对应相关>=0.7及以上的module合并,自行设置
abline(h=MEDissThres, col = "red")


# Call an automatic merging function
merge = mergeCloseModules(human_data, dynamicColors, cutHeight = MEDissThres, verbose = 3)
mergedColors = merge$colors
mergedMEs = merge$newMEs
table(mergedColors)
#作图--看一下合并前后的对比
plotDendroAndColors(geneTree, cbind(dynamicColors, mergedColors),
                    c("Dynamic Tree Cut", "Merged dynamic"),
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)

#接下来可视化合并的模块，并将每个样本也添加在上面，看看效果
#单独看merge module
pdf("6.module_merge.pdf", width = 6, height = 5)
plotDendroAndColors(geneTree, mergedColors,c("colors"),
                    dendroLabels = FALSE, hang = 0.01,
                    addGuide = TRUE, guideHang = 0.01)
dev.off()

#==============================================================================#
#                               3、网络构建（2）                               #
#==============================================================================#
#上面的动态网络构建可以慢调整参数，选择合适的结果。
#WGCNA也可以一步构建网络，我们可以看一下效果

mergingThresh=0.3;softPower=9
oneStep_net = blockwiseModules(human_data,
                               corType="pearson",#相关性方法
                               maxBlockSize=10000,
                               networkType="signed",
                               power=softPower,#软阈值
                               minModuleSize=50,#最小module基因数
                               mergeCutHeight=mergingThresh,
                               numericLabels=TRUE,
                               saveTOMs=TRUE,pamRespectsDendro=FALSE,
                               nThreads=10)#线程数按照自己设备能力设置
table(oneStep_net$colors)
# 0    1    2    3    4    5    6    7    8    9   10   11   12   13   14   15   16   17 
# 185 2008 1429 1335 1255 1193 1031  798  754  653  576  553  430  383  324  278  217  202 
# 18   19   20   21   22   23   24   25 
# 201  194  191  147  129  120  113   67 

#可视化Module
oneStep_modulecolor <- labels2colors(oneStep_net$colors)
plotDendroAndColors(oneStep_net$dendrograms[[1]],
                    oneStep_modulecolor[oneStep_net$blockGenes[[1]]],
                    "Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)

#可以看到，效果还是挺好的，不用上面繁琐的步骤
#选择哪种方法都是可以的，没有优劣，自己习惯就好


#==============================================================================#
#                               4、样本与Module相关性可视化                              #
#==============================================================================#

unique(datTraits$group)
# [1] "oocyte"     "pronuclear" "zygote"     "2_cell"     "4_cell"     "8_cell"    "morula" 
rownames(pheno) <- rownames(datTraits)

oocyte=as.numeric(pheno$oocyte)
pronuclear=as.numeric(pheno$pronuclear)
zygote=as.numeric(pheno$zygote)
cell2=as.numeric(pheno$`2_cell`)
cell4=as.numeric(pheno$`4_cell`)
cell8=as.numeric(pheno$`8_cell`)
morula=as.numeric(pheno$morula)


geneCor=matrix(NA,nrow=7,ncol=ncol(human_data)) 

#计算相关性
for(i in 1:ncol(geneCor)) {
  expr=as.numeric(human_data[,i])
  
  oocyte_r=bicor(expr,oocyte,use="pairwise.complete.obs")
  pronuclear_r=bicor(expr, pronuclear,use="pairwise.complete.obs")
  zygote_r=bicor(expr, zygote,use="pairwise.complete.obs")
  cell2_r=bicor(expr,cell2,use="pairwise.complete.obs")
  cell4_r=bicor(expr,cell4,use="pairwise.complete.obs")
  cell8_r=bicor(expr, cell8,use="pairwise.complete.obs")
  morula_r=bicor(expr, morula,use="pairwise.complete.obs")
  
  geneCor[,i]=c(oocyte_r, pronuclear_r, zygote_r,
                cell2_r, cell4_r, cell8_r, morula_r)
  cat('Done for gene...',i,'\n')
}


#赋予颜色
for(i in 1:7){
  geneCor[i,] =numbers2colors(as.numeric(geneCor[i,]),
                              signed=TRUE,centered=TRUE,
                              colorRampPalette(c("#216FB1","white","#BE2834"))(50),
                              lim=c(-0.5,0.5))
}

rownames(geneCor)=unique(datTraits$group)
#作图
plotDendroAndColors(geneTree, cbind(mergedColors,
                                    geneCor[1,], 
                                    geneCor[2,], 
                                    geneCor[3,],
                                    geneCor[4,],
                                    geneCor[5,], 
                                    geneCor[6,], 
                                    geneCor[7,]),
                    groupLabels=c("colors","oocyte","pronuclear",
                                  "zygote","2_cell","4_cell",
                                  "8_cell","morula",'color1'),
                    dendroLabels = FALSE, hang = 0.01,
                    addGuide = TRUE, guideHang = 0.01)


#==============================================================================#
#                          5、Module与样本性状的相关性                         #
#==============================================================================#
#这里就是很常规的了，大多数文献常见的内容，看一下module与性状的相关性
#使用merge后的每个module的eigengene与表型数据进行相关分析
ME_merge <- merge$newMEs
moduleTraitCor <- cor(ME_merge, pheno, use = 'p')
#相关p值、看显著性
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nrow(ME_merge))

#添加每个module的基因数（如果你不需要要添加，跳过这一步即可）
ME_gene = rep(NA,length(names(ME_merge)))
for(i in 1:length(names(ME_merge))){
  modules <- names(ME_merge)[i]
  modules <- gsub("ME", "", modules)
  sites <- which(names(table(mergedColors))==modules)
  ME_gene[i] = paste0(names(ME_merge)[i],"(",table(mergedColors)[[sites]],")",sep="")
}

#替换moduleTraitCor和moduleTraitPvalue行名
rownames(moduleTraitCor) <- ME_gene
rownames(moduleTraitPvalue) <- ME_gene

#将显著性p值替换为*号
textMatrix <-  signif(moduleTraitPvalue,2)#保留小数点后两位
textM = ifelse(textMatrix>=0.05, "", 
           ifelse(textMatrix <0.05 & textMatrix >0.01,"*",
                  ifelse(textMatrix <=0.01 & textMatrix >0.001, "**",
                         ifelse(textMatrix <=0.001 & textMatrix >0.0001, "***", "****"))))


#相关系数-这里我选择展示正相关且>0.5的相关性关系
textCor <- signif(moduleTraitCor,2)#保留小数点后两位
textCor[textCor < 0.5] <- "" 

textMatrix1 = paste(textCor,"\n",'(',textM ,')', sep = '')
textMatrix1= matrix(textMatrix1,
                    ncol=ncol( moduleTraitPvalue),
                    nrow=nrow(moduleTraitPvalue))

textMatrix1[textMatrix1=="\n()"] <- "" 


#有了这个数据，我们就可以做热图，WGCNA自带的labeledHeatmap函数就可以完成
#这个函数出来的图也就是我们平时大多数文章中见到的图,这里我们稍微修饰了一下
par(mar = c(5, 10, 5, 2))
labeledHeatmap( Matrix = moduleTraitCor,
                xLabels = c('oocyte','pronuclear','zygote','2_cell','4_cell','8_cell','morula'),
                yLabels = names(ME_merge),
                ySymbols = rownames(moduleTraitPvalue),
                colorLabels = FALSE,
                colors = blueWhiteRed(50),
                textMatrix = textMatrix1,
                setStdMargins = FALSE,
                cex.text = 0.5,
                zlim = c(-1, 1),
                cex.lab.x = 0.8,
                cex.lab.y = 0.8,
                xLabelsAdj=1,
                xLabelsAngle=90,
                main = paste("Module-trait relationships"))


#有了矩阵，至于热图的修饰，你可以选择Complexheatmap或者ggplot2做各种个性化形式展现
#例如使用ggplot2做热图、这里首先把宽数据转化为长数据(这里的演示只是提供一种优化的思路)
library(tidyr)
datPlot = as.data.frame(moduleTraitCor)
datPlot$module <- rownames(datPlot)
datPlot <-gather(datPlot, sample, Cor, 1:7)

datPvalue = as.data.frame(textMatrix)
datPvalue$module <- rownames(datPvalue)
datPvalue <-gather(datPvalue, sample, p, 1:7)

datPlot$p <- datPvalue$p
datPlot$log10p = -log10(as.numeric(datPlot$p) + 1e-5)
datPlot$star = ifelse(datPlot$p >=0.05, "", 
       ifelse(datPlot$p <0.05 & datPlot$p >0.01,"*",
              ifelse(datPlot$p <=0.01 & datPlot$p >0.001, "**",
                     ifelse(datPlot$p <=0.001 & datPlot$p >0.0001, "***", "****"))))


datPlot$module = factor(datPlot$module,levels=rev(unique(datPlot$module)))
datPlot$sample = factor(datPlot$sample, levels = c('oocyte','pronuclear','zygote','2_cell','4_cell','8_cell','morula'))

anno_module  = unique(datPlot$module)
anno_color = c()
for (i in 1:length(anno_module)) {
  
  a = anno_module[i]
  a <- gsub("ME|(\\d+)", "", a)
  a <- gsub("\\()", "", a)
  
  anno_color <- append(anno_color, a)
}

anno_data <- data.frame(Module = anno_module,
                        color = anno_color,
                        x = rep(1, length(anno_module)))

colnames(anno_data) <- c("Module","color","x")
p1 = ggplot(anno_data, aes(x=1,y=Module, fill=Module))+
  geom_tile()+ 
  theme_minimal()+xlab(NULL) + ylab(NULL) +
  theme(axis.text.x = element_blank(),
        legend.position = 'none',
        axis.ticks = element_blank(),
        panel.grid = element_blank())+
  scale_fill_manual(values = rev(anno_data$color))



p2 = ggplot(datPlot, aes(sample, module,fill=log10p)) + 
  geom_tile(aes(fill = log10p),colour = "grey50") + 
  scale_fill_gradient2(low = "white",high = "firebrick") +
  geom_text(aes(label = star), color = "black", size = 5,vjust=0.75) +
  xlab("") +
  ylab("") +
  labs(fill="log10(FDR)") +
  theme_bw() +
  theme(legend.title = element_text(size = 8),
        legend.text = element_text(size = 8),
        axis.text.x = element_text(size = 8,angle=45,hjust=1),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.direction = "vertical",
        panel.grid = element_blank())


library(patchwork)
plot =p1+p2+plot_layout(ncol = 2, widths  = c(0.2,4),guides = 'collect')#左右组合，guides = 'collect'表示三个图的legend组合在一起，widths表示从左到右图的宽度
plot & theme(plot.margin = margin(0.5,0.5,0.5,0.5))#排列紧密



#==============================================================================#
#                          6、提取module基因                  
#==============================================================================#
# A = as.data.frame(moduleColors)
# A = A[geneTree$order,]
# 提取module基因
moduleColors = mergedColors
colorOrder = c("grey", unique(c(standardColors(50), unique(mergedColors))))
moduleLabels = match(moduleColors, colorOrder)-1

# Modules
module_dataframe <- data.frame(gene_id=colnames(human_data), 
                               module_name=paste0('module_', moduleLabels), 
                               module_color=moduleColors)

write.csv(module_dataframe, file = "module_dataframe_gene.csv")



#==============================================================================#
#     7、Module基因富集分析可视化/module  eigengene/FPKM表达可视化             #
#==============================================================================#
#==============================================================================
#选择相对表型cor最相关、显著的module进行分析
"ivory"  = "morula"
"darkred" = "8_cell"
"yellow" = "4_cell"
"paleturquoise" = "2_cell"
"plum2" = "zygote"
"lightcyan" = "pronuclear"
"salmon" = "oocyte"


#得到了每个module所包含的基因，那么就可以对每个module进行功能富集分析并可视化了
#首先查看每个module的基因数目,grey module表示没有聚类到任何module的基因，所以我们删除
table(module_dataframe$module_color)
module_gene <- subset(module_dataframe, module_color!='grey')

#我们挑选需要分析的module进行提取，富集分析
module_gene = module_gene[module_gene$module_color %in% c("salmon","lightcyan",
                                                           "plum2","paleturquoise",
                                                           "yellow","darkred","ivory"),]

#使用多组富集分析方法进行module基因富集分析，这里我们使用GO富集
library(clusterProfiler)
library(org.Hs.eg.db)
modules <-  c("salmon","lightcyan","plum2","paleturquoise","yellow","darkred","ivory")
Module_GO <- list()
for (i in 1:length(modules)){
  
  data = subset(module_gene, module_color==modules[i])
  entrezid_all = mapIds(x = org.Hs.eg.db,  #按照自己的物种修改
                        keys = data$gene_id, 
                        keytype = "SYMBOL", 
                        column = "ENTREZID")
  entrezid_all  = na.omit(entrezid_all) 
  entrezid_all = data.frame(entrezid_all) 
  
  GO_enrich = enrichGO(gene = entrezid_all[,1],
                       OrgDb = org.Hs.eg.db, #按照自己的物种修改
                       keyType = "ENTREZID", 
                       ont = "BP", #可以选择All、或者CC、MF
                       pAdjustMethod = "BH",
                       pvalueCutoff = 0.05,
                       qvalueCutoff = 0.05,
                       readable = T) 
  GO_enrich  = GO_enrich@result
  
  Module_GO[[i]] <- GO_enrich
  names(Module_GO)[i] <- modules[i]
  
}

#我们按照padjust将富集结果排序
for(i in seq_along(Module_GO)){
  
  Module_GO[[i]] <- Module_GO[[i]][order(Module_GO[[i]]$p.adjust),]
  
}

###富集结果可视化,我们展示每个module排名前5的terms，实际情况下，你可以挑选去呈现
library(ggplot2)
#挑选前5行，并计算-log10(padjust)
for(i in seq_along(Module_GO)){
  
  Module_GO[[i]] <- Module_GO[[i]][c(1:5),]
  Module_GO[[i]]$logp <- -log10(Module_GO[[i]]$pvalue)
  Module_GO[[i]]$color <-names(Module_GO)[i]
  
}

#plot
module_goPlot <- list()
for(i in seq_along(Module_GO)){

  df = Module_GO[[i]]
  df$labelx=rep(0,nrow(df))
  df$labely=seq(nrow(df),1)
  
  p = ggplot(data = df, aes(logp, reorder(Description,logp))) +
    geom_bar(stat="identity",alpha=0.5,fill=names(Module_GO)[i],width = 0.8, color="grey60") + 
    geom_text(aes(x=labelx,y=labely,label = Description),size=3, hjust =0)+
    theme_classic()+
    theme(axis.text.y = element_blank(),
          axis.title.y = element_blank(),
          axis.ticks.y = element_blank(),
          axis.text.x = element_text(colour = 'black', size = 8),
          axis.ticks.x = element_line(colour = 'black', linewidth = 1),
          axis.title.x = element_text(colour = 'black', size = 10),
          plot.title = element_text(hjust = 0.5, size = 10))+
    geom_vline(aes(xintercept = -log10(0.05)),linetype="dashed", linewidth=1.2, colour="white")+
    xlab("-log10(pvalue)")+
    ggtitle(paste0("Module_",names(Module_GO)[i]))
  
  module_goPlot[[i]] <- p
  names(module_goPlot)[i] <- names(Module_GO)[i]
}


library(Seurat)
Seurat::CombinePlots(module_goPlot, ncol = length(module_goPlot))


#==============================================================================
#module eigengenes表达量
mergedMEs = merge$newMEs
#我们只看需要的module
modules <-  c("salmon","lightcyan","plum2","paleturquoise","yellow","darkred","ivory")
ME_modules <- paste0("ME",modules)
# [1] "MEsalmon"        "MElightcyan"     "MEplum2"         "MEpaleturquoise"
# [5] "MEyellow"        "MEdarkred"       "MEivory"  

mergedMEs_sel <- mergedMEs[,ME_modules]
mergedMEs_sel$sample <- c(rep("oocyte",3),rep("pronuclear",3),
                          rep("zygote",2),rep("2_cell",3),
                          rep("4_cell",4),rep("8_cell",11),
                          rep("morula",3))
#宽数据转为长数据
library(tidyr)
mergedMEs_sel <-gather(mergedMEs_sel, ME, value, 1:7)
mergedMEs_sel$sample <- factor(mergedMEs_sel$sample, levels = c('oocyte','pronuclear','zygote','2_cell','4_cell','8_cell','morula'))
mergedMEs_sel$ME <- factor(mergedMEs_sel$ME, levels = ME_modules)

#plot
ggplot(data=mergedMEs_sel, aes(x = sample, y = value, fill=ME)) +
  geom_boxplot(alpha =0.5,size=0.5,outlier.shape = NA)+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)))+
  facet_wrap(~ME, scales = "free_y", ncol = 7)+
  theme_classic() + 
  theme(panel.grid =element_blank(),
        axis.text = element_text(size = 10,colour = "black", angle = 90, hjust = 1, vjust = 1),
        legend.position = "none",
        strip.background = element_rect(colour = NA, fill = NA))+
  labs(y='Module eigengenes', x="")+
  scale_fill_manual(values = modules)



#==============================================================================#
#                       8、Module基因expression热图绘制            
#==============================================================================#
#module_gene，按照我们样本的顺序进行排列
# modules <-  c("salmon","lightcyan","plum2","paleturquoise","yellow","darkred","ivory")
# sampe <- c('oocyte','pronuclear','zygote','2_cell','4_cell','8_cell','morula')
library(ComplexHeatmap)

module_gene$module_color <- factor(module_gene$module_color, levels = modules)
module_gene <- module_gene[order(module_gene$module_color), ]

heatplot_data <- human_data[,module_gene$gene_id]
#row annotation
align_to = split(seq_len(nrow(heatplot_data)), c(rep("oocyte",3),rep("pronuclear",3),rep("zygote",2),
                                                 rep("2_cell",3),rep("4_cell",4),rep("8_cell",11),
                                                 rep("morula",3)))
text3 = list("oocyte"=c("oocyte"),
             "pronuclear" =c("pronuclear"),
             "zygote"=c("zygote"),
             "2_cell"=c("2_cell"),
             "4_cell"=c("4_cell"),
             "8_cell"=c("8_cell"),
             "morula"=c("morula"))

# col = c("oocyte"="salmon",
#         "pronuclear" ="lightcyan",
#         "zygote"="plum2",
#         "2_cell"="paleturquoise",
#         "4_cell"="yellow",
#         "8_cell"="darkred",
#         "morula"="ivory")


annotation_row = data.frame(
  group = c(rep("oocyte",3),rep("pronuclear",3),rep("zygote",2),
            rep("2_cell",3),rep("4_cell",4),rep("8_cell",11),
            rep("morula",3)))

row.names(annotation_row) <- rownames(heatplot_data)
groupcolor <- c("salmon","lightcyan","plum2","paleturquoise","yellow","darkred","ivory")
names(groupcolor) <- c('oocyte','pronuclear','zygote','2_cell','4_cell','8_cell','morula')#分别对应每个组的颜色
ann_colors <- list(group=groupcolor) #颜色设置


pdf('11.Module_sample_heatmap_expression.pdf', width=12, height=3)
pheatmap(as.matrix(heatplot_data), #作图数据
         scale = "column",#按照行缩放
         show_rownames = F,#不显示行名
         show_colnames = F,#不显示列名
         col = colorRampPalette(c("green","grey20","red"))(5),#热图颜色设置
         column_title = NULL,#不要标题
         row_title = NULL,#不要标题
         cluster_rows = F,#行聚类
         cluster_cols = T,#列聚类
         show_column_dend=F,
         column_split = module_gene$module_color,
         heatmap_legend_param = list( #lehend设置
           title='Expression',#legend标题
           legend_direction ="vertical",#legend方向
           title_position = "lefttop-rot",#legend标题位置
           border = 'black',#legend边框
           grid_height = unit(4, "cm")),
         annotation_row = annotation_row,
         annotation_colors = ann_colors,
         annotation_legend = F,
         annotation_names_row = F)+
  rowAnnotation(textbox = anno_textbox(align_to = align_to,
                                       text3,
                                       background_gp = gpar(fill = NA,col = NA),
                                       just=0,
                                       by="anno_block",
                                       gp=gpar(fontsize = 10,col = "black",fontface="bold"),
                                       max_width = unit(2, "mm")))
  
  
dev.off()


#==============================================================================#
#                       9、提取每个module hub genes
#==============================================================================#
modNames = substring(names(mergedMEs), 3)
#首先获取modulememership
# Get module membership
Modulemembership_dataframe <- signedKME(human_data,  mergedMEs)

# Get pvalues of these correlations
MMPvalue = as.data.frame(corPvalueStudent(as.matrix(Modulemembership_dataframe), nrow(human_data)))
names(MMPvalue) = paste("p.MM", modNames, sep="")

#combine correlation and pvalue tables
geneModuleMembership <- cbind(Modulemembership_dataframe, MMPvalue)

#Get hub genes in each module
module_names = unique(moduleColors)
hubs = character()

for (i in 1:length(module_names)) {
  dt = geneModuleMembership[,i]
  kk = order(dt, decreasing = T)
  nm = rownames(geneModuleMembership)[kk]
  top10 = nm[1:10] #这里选择的是top10
  hubs = cbind(hubs,top10)
}

hubs = as.data.frame(hubs)
colnames(hubs) = module_names

write.csv(hubs, file = "Top10_hubs_each_module.csv")

#==============================================================================#
#                             10、network
#==============================================================================#

#-------------------------------10-1-------------------------------------------
#如果你需要导出结果在cytoscape中可视化，WGCNA提供了exportNetworkToCytoscape函数
module_names = unique(moduleColors)
probes = colnames(human_data)

#Select modules
for (modules in module_names) {
  
  #Select module probes
  inModule = is.finite(match(moduleColors, modules))
  modProbes = probes[inModule]
  
  #Select the corresponding Topological Overlap
  modadj = adjacency[inModule, inModule]
  dimnames(modadj) = list(modProbes, modProbes)
  modadj = as.table(modadj)
  
  #extract the adjacency submatrices of each module
  #write.table(modadj, file = paste("adjacency_", modules, ".txt", sep = ""))
  
  #Export the network into edge and node list files that Cytoscape can read
  cyt = exportNetworkToCytoscape(modadj,
                                 edgeFile = paste("./edges_", modules, ".txt", sep=""),
                                 nodeFile = paste("./nodes_", modules, ".txt", sep=""),
                                 weighted = TRUE,
                                 threshold = 0.1,
                                 nodeNames = modProbes,
                                 nodeAttr = moduleColors[inModule])
}

#以上导出的是每个module的基因网络
#可以直接在cytoscape中进行可视化修饰


#-------------------------------10-2-------------------------------------------
#所有Module大型网络图
library(network)

# adjacency = adjacency(human_data, power = softPower,type="signed")
# TOM = TOMsimilarity(adjacency, TOMType = "signed")
adj <- TOM
rownames(adj) <- rownames(adjacency)
colnames(adj) <- colnames(adjacency)

#adjacency-treshold, genes that are connected with with edge-weights lower than this threshold will be excluded from the Node- and Edge-lists
adj_threshold = 0.1

# Filter and binarize
adj[adj > as.numeric(adj_threshold)] = 1
adj[adj != 1] = 0

# Get genes with more than one edge
cols_to_keep <- rowSums(adj)>1

# Create network and simplify
network <- as.network(adj[cols_to_keep,cols_to_keep])
network <- delete.vertices(network, vid=which(!has.edges(network)))

#这里耗费的时间很长
library(ggnetwork)
layout_dataframe <- ggnetwork(network) %>% rename('gene_id'='vertex.names') %>% 
  left_join(module_dataframe, by='gene_id')



png('11.png', height=900, width=900,res=80)
gp <- ggplot(layout_dataframe, aes(x = x, y = y, xend = xend, yend = yend)) +
  geom_edges(color = "grey60", size=.05, alpha=0.01) +
  geom_nodes(aes(color=module_color), size=.5) +
  scale_color_manual(values=layout_dataframe %>% pull(module_color, module_color)) +
  guides(color=FALSE) +
  theme_blank()
print(gp)
dev.off()


#最后结果标注需要PS/AI
#可以标注关注的module，以及关注的基因








