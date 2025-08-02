#==============================7、使用scRNA进行细胞注释======================================
#在进行这一部分之前我必须提出一个问题，或者说注意事项，不然有些小伙伴容易掉进坑
#我们可以想象，scATAC与scRNA并不是一一对应的哦，所以不能奢求每个scATAC与scRNA细胞对应
#这是因为一个细胞并不一定都同时测到scRNA和ATAC。


#我们已经对ATAC对应的样本做了scRNA，也完成了seurat流程，并注释好了细胞
#那么我们对于ATAC的细胞注释就可以使用scRNA的结果了
#首先加载scRNA对象
scRNA <- readRDS("~/data_analysis/scATAC/scATAC/ATAC_analysis/scRNA.rds")
unique(scRNA$celltype)
#scRNA对象的cell annotation在celltype那一列
# scRNA与scATAC整合
#scRNA与scATAC的整合有两种方式，一种称之为“无约束整合”，另一种是“有约束整合”
#有些文献直接使用的无约束整合，具体如何选择，还是得看整合的效果而定
#理想情况下当然是细胞对应很好，但是实际情况并非如此

#----------------------------------------------------------------------------------
#无约束整合，听这名字就能够理解，我不设定条件，直接整合即可

set.seed(10)
proj.filter <- addGeneIntegrationMatrix(ArchRProj = proj.filter, #ATAC proj对象
                                        useMatrix = "GeneScoreMatrix",
                                        matrixName = "GeneIntegrationMatrix", 
                                        reducedDims = "Harmony",
                                        seRNA = scRNA, #单细胞scRNA对象
                                        addToArrow = TRUE, 
                                        groupRNA = "celltype",#scRNA seurat细胞类型列名
                                        nameCell = "predictedCell", 
                                        nameGroup = "predictedGroup",
                                        nameScore = "predictedScore", 
                                        force=TRUE)
#无约束整合的效果一般不是很好，所以可以在addToArrow参数一般选择F，先不将整合结果添加在arrow文件
#我这里是直接使用无约束整合，所以选择T
#plot
plotEmbedding(proj.filter, colorBy = "cellColData", name = "predictedGroup",size = 0.05)

#我们创建一个confusionMatrix,看看Cluster与celltype得对应
cM <- confusionMatrix(proj.filter$Clusters, proj.filter$predictedGroup)
cM <- cM / Matrix::rowSums(cM)
labelNew <- colnames(cM)[apply(cM, 1, which.max)]
mapLabs <- cbind(rownames(cM), labelNew)
# labelNew
# [1,] "C17" "PN_CUX"
# [2,] "C18" "PN_RO" 
# [3,] "C20" "IN_SST"
# [4,] "C14" "PN_CUX"
# [5,] "C16" "PN_RO" 
# [6,] "C21" "IN_VIP"
# [7,] "C24" "MC"    
# [8,] "C11" "ODC"   
# [9,] "C15" "PN_RO" 
# [10,] "C12" "OPC"   
# [11,] "C13" "OPC"   
# [12,] "C9"  "Astro" 
# [13,] "C8"  "Astro" 
# [14,] "C6"  "Astro" 
# [15,] "C10" "Astro" 
# [16,] "C22" "LAMA"  
# [17,] "C19" "ODC"   
# [18,] "C23" "LAMA"  
# [19,] "C7"  "Astro" 
# [20,] "C1"  "MC"    
# [21,] "C4"  "PN_RO" 
# [22,] "C25" "MC"    
# [23,] "C5"  "OPC"   
# [24,] "C2"  "LAMA"  
# [25,] "C3"  "MC"    
#用热图将这种对应结果展示出来，看起来会更加明显
pheatmap::pheatmap(mat = as.matrix(cM), color = paletteContinuous("whiteBlue"), border_color = "black")
#从热图上可以看到，有些scRNA得celltype，例如我们这个示例数据中的Vas和LAMPs
#在scATAC中基本没有整合到细胞。

#label scATC
proj.filter$Clusters_sub <- mapLabs[match(proj.filter$Clusters, mapLabs[,1]),2]
table(proj.filter$Clusters_sub, proj.filter$Sample)#最终整合9种celltype
# Y16  Y25   Y6
# Astro  1041 2215  558
# IN_SST  569 1139  295
# IN_VIP  307  654  192
# LAMA     30  577   61
# MC      475  847  355
# ODC    1931 1036  585
# OPC     409  911  452
# PN_CUX 1142 1766  246
# PN_RO   957 1704  269

p1 <- plotEmbedding(proj.filter, colorBy = "cellColData", name = "Clusters_sub",embedding = "UMAP")
plotPDF(p1, name = "Plot-UMAP-RNA-Clusters_sub.pdf", 
        ArchRProj = proj.filter, addDOC = FALSE, width = 5, height = 5)

#可以看到arrow文件里面多了一个GeneIntegrationMatrix整合matrix
#我们用整合的矩阵做一下marker基因得表达，发现表达更清晰特异
getAvailableMatrices(proj.filter)
# [1] "GeneIntegrationMatrix" "GeneScoreMatrix"       "TileMatrix"  

sc_marker <- c("CUX2", "RORB", "THEMIS", "TLE4",
               "VIP", "ID2", "SST","PVALB",
               "AQP4", "OLIG2","PDGFRA","PTPRC")

p1 <- plotEmbedding(ArchRProj = proj.filter, 
                    colorBy = "GeneIntegrationMatrix", 
                    name = sc_marker, 
                    embedding = "UMAP",
                    imputeWeights = getImputeWeights(proj.filter))


#循环排列修饰图，和seurat一样使用ggplot主题修饰即可
p2 <- lapply(p1, function(x){
  x + guides(color = FALSE, fill = FALSE) + 
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(
      axis.text.x=element_blank(), 
      axis.ticks.x=element_blank(), 
      axis.text.y=element_blank(), 
      axis.ticks.y=element_blank())+
    scale_fill_viridis_c()
})

do.call(cowplot::plot_grid, c(list(ncol = 4),p2))


###提取数据，修饰下scATAC UMAP cell annotation图
cell_types <- unique(proj.filter$predictedGroup)
df <- proj.filter@embeddings@listData$UMAP$df
df$Sample <- proj.filter$Sample[match(rownames(df), proj.filter$cellNames)]
df$Cluster <- proj.filter$Clusters[match(rownames(df), proj.filter$cellNames)]
df$Group <- proj.filter$predictedGroup[match(rownames(df), proj.filter$cellNames)]
colnames(df)[1:2] <- c("UMAP1", "UMAP2")
#作图
ggplot(df, aes(x=UMAP1, y=UMAP2, col=Group)) + geom_point(size=0.2) +
  theme_classic() + scale_color_manual(values=dittoColors())

#从这个示例可以看出，IN_PV/SST/VIP/ID在scATAC上有明显的4群映射
#但是在Cluster上只分为了两个cluster，说明我们之前分的分辨率还是太低了
#这里我们就不再返回修改，将其合并注释

#同时我们可以看出，有一群细胞（C1-5，C19,C16,C7)等，在各个群整合都有
#这部分细胞显然特征不是很明显，我们将其定义为low quality cell,并在后续分析中去除
unique(proj.filter$Clusters)
annotation_cluster <- data.frame(Cluster = paste0("C",seq(1,25)),
                                 Annotation=c(rep("low_q",5),
                                              rep("Astro",5),
                                              "ODC","OPC","OPC","PN_CUX",
                                              "PN_RO","low_q","PN_CUX","PN_RO",
                                              "ODC","IN_PV/SST","IN_ID/VIP","LAMA",
                                              "LAMA","MC","low_q"))

proj.filter$Anno <- annotation_cluster$Annotation[match(proj.filter$Clusters, 
                                                        annotation_cluster$Cluster)]

#去除low quality cell
proj.filter <- proj.filter[!proj.filter$Anno=="low_q",]
plotEmbedding(proj.filter, colorBy = "cellColData", name = "Anno",embedding = "UMAP")
#这样我们就得到了clean的注释数据了

saveArchRProject(ArchRProj = proj.filter, load = FALSE)




#----------------------------------------------------------------------------------
#有约束整合，是在约束整合的基础上进行的，我们对整合有大致的了解，接下来进行调整即可
#约束整合需要我们提供一个list。这是一个由多个SimpleList对象组成的SimpleList, 每一组对应一个约束情况
proj.sc <- proj.filter#(无约束整合前的数据)

cM <- as.matrix(confusionMatrix(proj.sc$Clusters, proj.sc$predictedGroup))
preClust <- colnames(cM)[apply(cM, 1 , which.max)]
cbind(preClust, rownames(cM)) #Assignments
# preClust      
# [1,] "PN_CUX" "C17"
# [2,] "PN_RO"  "C18"
# [3,] "IN_SST" "C20"
# [4,] "PN_CUX" "C14"
# [5,] "PN_RO"  "C16"
# [6,] "IN_VIP" "C21"
# [7,] "MC"     "C24"
# [8,] "ODC"    "C11"
# [9,] "PN_RO"  "C15"
# [10,] "OPC"    "C12"
# [11,] "OPC"    "C13"
# [12,] "Astro"  "C9" 
# [13,] "Astro"  "C8" 
# [14,] "Astro"  "C6" 
# [15,] "Astro"  "C10"
# [16,] "LAMA"   "C22"
# [17,] "ODC"    "C19"
# [18,] "LAMA"   "C23"
# [19,] "Astro"  "C7" 
# [20,] "MC"     "C1" 
# [21,] "PN_RO"  "C4" 
# [22,] "MC"     "C25"
# [23,] "OPC"    "C5" 
# [24,] "LAMA"   "C2" 
# [25,] "MC"     "C3" 

#其实从无约束整合结果可以看出C6-13，24具有很好得整合效果，我们就将其作为约束整合得条件
groupList <- SimpleList(
  Astro = SimpleList(
    ATAC = proj.sc$cellNames[proj.sc$Clusters %in% c("C6", "C7","C8","C9","C10")],
    RNA = rownames(scRNA@meta.data[scRNA@meta.data$celltype %in% c("Astro"),])
  ),
  
  ODC = SimpleList(
    ATAC = proj.sc$cellNames[proj.sc$Clusters %in% c("C11")],
    RNA = rownames(scRNA@meta.data[scRNA@meta.data$celltype %in% c("ODC"),])
  ),
  OPC = SimpleList(
    ATAC = proj.sc$cellNames[proj.sc$Clusters %in% c("C12", "C13")],
    RNA = rownames(scRNA@meta.data[scRNA@meta.data$celltype %in% c("OPC"),])
  ),
  IN_PV_SST = SimpleList(
    ATAC = proj.sc$cellNames[proj.sc$Clusters %in% c("C20")],
    RNA = rownames(scRNA@meta.data[scRNA@meta.data$celltype %in% c("IN_PV","IN_SST"),])
  ),
  IN_ID_VIP = SimpleList(
    ATAC = proj.sc$cellNames[proj.sc$Clusters %in% c("C21")],
    RNA = rownames(scRNA@meta.data[scRNA@meta.data$celltype %in% c("IN_ID","IN_VIP"),])
  ),
  Non_anno = SimpleList(
    ATAC = proj.sc$cellNames[proj.sc$Clusters %in% c("C17","C18","C14","C16","C24","C15","C22","C19","C23","C1","C4","C25","C5","C2", "C3")],
    RNA = rownames(scRNA@meta.data[!scRNA@meta.data$celltype %in% c("Astro","IN_PV","IN_SST","IN_ID","IN_VIP","ODC","OPC"),])
  )    
)


sc <- addGeneIntegrationMatrix(
  ArchRProj = proj.sc,
  useMatrix = "GeneScoreMatrix",
  matrixName = "GeneIntegrationMatrix",
  reducedDims = "Harmony",
  seRNA = scRNA,
  addToArrow = T,
  force= TRUE,
  groupList = groupList,
  groupRNA = "celltype",
  nameCell = "predictedCell_ArchR",
  nameGroup = "predictedGroup_ArchR",
  nameScore = "predictedScore_ArchR",
  transferParams = list(dims = 1:50)
)


plotEmbedding(
  sc, 
  colorBy = "cellColData", 
  name = "predictedGroup_ArchR")


#Labeling scATAC-seq clusters with scRNA-seq information
cM <- confusionMatrix(sc$Clusters, sc$predictedGroup_ArchR)
cM <- cM / Matrix::rowSums(cM)
labelNew <- colnames(cM)[apply(cM, 1, which.max)]
mapLabs <- cbind(rownames(cM), labelNew)


#label scATC
sc$Clusters_cell <- mapLabs[match(sc$Clusters, mapLabs[,1]),2]

p1 <- plotEmbedding(sc, colorBy = "cellColData", name = "Clusters_cell",embedding = "UMAP")
plotPDF(p1, name = "Plot-UMAP-RNA-Clusters_约束整合.pdf", 
        ArchRProj = proj.filter, addDOC = FALSE, width = 5, height = 5)


###作图修饰
#命名好的ATAC
atac.archr <- plotEmbedding(sc,colorBy = "cellColData",name = "Clusters_cell")
atac.archr.emb <- as.data.frame(atac.archr$data)
atac.archr.emb$cell.type.archr <- atac.archr.emb$color
atac.archr.emb$cell.type.archr <- sub("-", ":", atac.archr.emb$cell.type.archr)
atac.archr.emb$cell.type.archr <- gsub(".*:", "", atac.archr.emb$cell.type.archr)
head(atac.archr.emb)
atac.archr.emb$cell.type.archr <- factor(atac.archr.emb$cell.type.archr, levels = levels(as.factor(scRNA$celltype)))
head(atac.archr.emb)

#sample
atac <- plotEmbedding(sc,colorBy = "cellColData",name = "Sample")
atac.emb.sample <- as.data.frame(atac$data)
atac.emb.sample$sample <- atac.emb.sample$color
atac.emb.sample$sample <- sub("-", ":", atac.emb.sample$sample )
atac.emb.sample$sample  <- gsub(".*:", "", atac.emb.sample$sample )
head(atac.emb.sample)
head(atac.emb.sample)

#原先降维的cluster
atac <- plotEmbedding(sc,colorBy = "cellColData",name = "Clusters")
atac.emb.cluster <- as.data.frame(atac$data)
atac.emb.cluster$sample <- atac.emb.cluster$color
atac.emb.cluster$sample <- sub("-", ":", atac.emb.cluster$sample )
atac.emb.cluster$sample  <- gsub(".*:", "", atac.emb.cluster$sample )
head(atac.emb.cluster)

atac.emb.all <- cbind(atac.archr.emb[,c(1:2,4)],
                      atac.emb.sample[,4],
                      atac.emb.cluster[,4])

colnames(atac.emb.all) <- c("UMAP1","UMAP2","Predicted.Group.ArchR",
                            "Sample","ATAC_clusters")

ggplot(atac.emb.all,aes_string(x = "UMAP1",y="UMAP2",color = "Predicted.Group.ArchR"))+
  geom_point(size = .1)+
  theme_classic()+
  ggtitle("scATAC-seq: Predicted Group ArchR")+
  theme(plot.title = element_text(face = "bold"))+
  xlab("UMAP_1")+
  ylab("UMAP_2")+
  theme(legend.key.size = unit(0.2, "cm"))+
  guides(colour = guide_legend(override.aes = list(size=3)))



ggplot(atac.emb.all,aes_string(x = "UMAP1",y="UMAP2",color = "Sample"))+
  geom_point(size = .1)+
  theme_classic()+
  ggtitle(paste0("scATAC-seq: Sample"))+
  theme(plot.title = element_text(face = "bold"))+
  xlab("UMAP_1")+
  ylab("UMAP_2")+
  theme(legend.key.size = unit(0.2, "cm"))


ggplot(atac.emb.all,aes_string(x = "UMAP1",y="UMAP2",color = "ATAC_clusters"))+
  geom_point(size = .1)+
  theme_classic()+
  ggtitle(paste0("scATAC-seq: ATAC_clusters"))+
  theme(plot.title = element_text(face = "bold"))+
  xlab("UMAP_1")+
  ylab("UMAP_2")+
  theme(legend.key.size = unit(0.2, "cm"))
