#==============================5、降维、去批次、聚类======================================
#单细胞ATAC的降维使用LST
#一般使用默认参数，可能需要修改调整最多的参数是iterations, varFeatures和resolution
# 如果您看到下游有微妙的批次效应，另一种选择是添加更多的LSI迭代，
#并从较低的初始集群分辨率开始。此外，可变特征的数量可以减少，以增加对更多可变特征的关注。

#降维---dimension reduction 
proj.filter <- addIterativeLSI(ArchRProj = proj.filter,
                               useMatrix = "TileMatrix",
                               name = "IterativeLSI",
                               iterations = 4,#要执行的LSI迭代次数
                               clusterParams = list(resolution = 4,
                                                    sampleCells =10000,
                                                    n.start = 10),
                               varFeatures = 50000,
                               dimsToUse = 1:20,
                               force = TRUE,
                               seed=10)



#使用harmony去除批次效应
proj.filter <- addHarmony(ArchRProj = proj.filter,
                          reducedDims = "IterativeLSI",
                          name = "Harmony",#harmony去除批次
                          groupBy = "Sample",#因为是多样本，所以按照样本去除批次
                          force = T)





#聚类
#ArchR使用的聚类方法和seurat单细胞聚类一样
proj.filter <- addClusters(input = proj.filter, 
                           reducedDims = "Harmony", #因为之前用了harmony，所以后续这个都是harmony
                           method = "Seurat",#方法可以选择，一般默认使用seurat即可
                           name = "Clusters", #聚类的列名,相当于seurat聚类后meta出现的Seurat_cluster
                           resolution = 4, #和scRNA一样，需要自己适当调整
                           force=TRUE, 
                           seed = 11)


#为了更好地理解哪些样本位于哪些聚类中，可以使用confusionMatrix()函数在每个样本中创建
#一个集群混淆矩阵。这里也是仅仅看一下效果而已，更好的看看cluster在样本中的分布
#用热图的形式展示

cM <- confusionMatrix(paste0(proj.filter$Clusters), paste0(proj.filter$Sample))
cM <- cM / Matrix::rowSums(cM)
p <- pheatmap::pheatmap(mat = as.matrix(cM), 
                        color = paletteContinuous("whiteBlue"), border_color = "black")


#add UMAP(UMAP聚类)
proj.filter <- addUMAP(ArchRProj = proj.filter, 
                       reducedDims = "Harmony", 
                       name = "UMAP",
                       nNeighbors = 3,
                       minDist = 0.08, 
                       metric = "cosine",
                       force=TRUE,
                       seed=12)

saveArchRProject(proj.filter, outputDirectory="./")

table(proj.filter$Clusters)
# C1  C10  C11  C12  C13  C14  C15  C16  C17  C18  C19   C2  C20  C21  C22  C23 
# 350 2262 3408 1474  191 1263  184   60 1891 2383  144   77 2003 1153  561   30 
# C24  C25   C3   C4   C5   C6   C7   C8   C9 
# 1215   72   40  303  107  539  178  412  423 

table(proj.filter$Sample,proj.filter$Clusters)
# C1  C10  C11  C12  C13  C14  C15  C16  C17  C18  C19   C2  C20  C21  C22
# Y16    1  254 1925  404    5  365   96   52  777  809    6    0  569  307   28
# Y25  225 1790  964  814   53  759   67    7 1007 1408   72   46 1139  654  507
# Y6   124  218  519  256  133  139   21    1  107  166   66   31  295  192   26
# 
# C23  C24  C25   C3   C4   C5   C6   C7   C8   C9
# Y16    2  474    0    0    0    0  365    3   64  355
# Y25   24  551   38   33  222   44   41   89  291    4
# Y6     4  190   34    7   81   63  133   86   57   64

#==============================5.1、一般scATAC聚类可视化======================================

#聚类后一些基本聚类图的可视化---UMAP图
p7 <- plotEmbedding(ArchRProj = proj.filter, 
                    colorBy = "cellColData", 
                    name = "Clusters", 
                    embedding = "UMAP",
                    size = 0.2)

p8 <- plotEmbedding(ArchRProj = proj.filter, 
                    colorBy = "cellColData", 
                    name = "Sample", 
                    embedding = "UMAP",
                    size = 0.2)


plotPDF(p7,p8, name = "Plot-UMAP-Sample-Clusters.pdf", 
        ArchRProj = proj.filter, 
        addDOC = FALSE, width = 8, height = 8)

#==============================5.2、提取数据个性化展示scATAC聚类可视化======================================

#提取数据个性化可视化UMAP聚类图等
df <- proj.filter@embeddings@listData$UMAP$df#scATAC降维UMAP坐标
#可以使用以下的方式match任何你想要展示的信息
df$Sample <- proj.filter$Sample[match(rownames(df), proj.filter$cellNames)]
df$Cluster <- proj.filter$Clusters[match(rownames(df), proj.filter$cellNames)]
colnames(df)[1:2] <- c("UMAP1", "UMAP2")

#接下来用ggplot作图相信会很熟悉了
# g1 <- ggplot(df, aes(x=UMAP1, y=UMAP2, col=Sample)) + geom_point(size=0.2) +
#   theme_classic()
library(ggplot2)
library(ggrastr)
library(dplyr)
library(ggrepel)
library(dittoSeq)
#计算细胞label的位置，也就是每个cluster的中心
cell <- df %>%group_by(Cluster) %>%
  summarise(UMAP1 = median(UMAP1),
            UMAP2 = median(UMAP2))

rownames(cell) <- cell$Cluster


g2 <- ggplot(df,aes(x= UMAP1 , y = UMAP2 ,
                    col=Cluster)) + 
  geom_point_rast(size = 0.5, shape=16)+
  scale_color_manual("",values = dittoColors())+
  theme_bw()+
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        legend.title = element_blank(),
        legend.key=element_rect(fill='white'),
        legend.text = element_text(size=15), 
        legend.key.size=unit(0.8,'cm'),
        axis.title = element_text(colour = 'black', size = 15, hjust = 0),
        axis.text = element_blank(),
        axis.ticks = element_blank())+
  guides(color = guide_legend(override.aes = list(size=4)))+
  geom_text_repel(data=cell, 
                  aes(label=Cluster),
                  color="black", 
                  size=4,
                  repel=T)+
  ggtitle('scATAC Cluster UMAP')