
setwd('D:\\KS项目\\公众号文章\\单细胞提取celltype分亚群后聚类信息返回到原有的seurat')


library(Seurat)
library(dittoSeq)
DimPlot(uterus,label = T)+NoLegend()


#提取目标celltype跑标准流程即可
#（之前有人问的，提取亚群后的分析流程，将之前的重新跑一遍即可）
ECs <- subset(uterus, celltype=="Endothelial cells")
ECs.list<-SplitObject(ECs, split.by = "orig.ident")

for(x in seq_along(ECs.list))
  
  {
  
  ECs.list[[x]] <- NormalizeData(ECs.list[[x]])
  ECs.list[[x]] <- FindVariableFeatures(ECs.list[[x]], selection.method = "vst", nfeatures = 3000)
  
}


ECs<- FindIntegrationAnchors(object.list = ECs.list, dims = 1:20,normalization.method='LogNormalize',reduction='cca')
ECs <- IntegrateData(anchorset = ECs, dims = 1:20)
ECs <- ScaleData(ECs, vars.to.regress = c("S.Score", "G2M.Score","percent.mt"), verbose = T)
ECs <- RunPCA(ECs, npcs = 50, verbose = FALSE)
ECs <- FindNeighbors(ECs, reduction = "pca", dims = 1:10)
ECs <- FindClusters(ECs, resolution = 0.2)
ECs <- RunTSNE(ECs, reduction = "pca", dims = 1:10)


# 这里仅仅演示，就按照seurat cluster命名 （celltype注释）
current_cluster_ids <- c("0", "1", "2", "3", "4", "5")
new_cluster_ids <- c("E1","E2","E3","E4","E5","E6")

# Changing IDs to cell type
Idents(ECs)="seurat_clusters"
ECs@active.ident <- plyr::mapvalues(x = ECs@active.ident, 
                                       from = current_cluster_ids, 
                                       to = new_cluster_ids)

ECs$new_celltype <- ECs@active.ident

DimPlot(ECs, label = T)
#保存文件
saveRDS(ECs, file = "ECs.rds")#之前有人问的怎么保存rds文件


#将亚群信息返回原有的seurat

library(dplyr)
uterus@meta.data$cellid <- rownames(uterus@meta.data)#原来的seurat metadata中添加一列celllid
ECs@meta.data$cellid <- rownames(ECs@meta.data)#亚群的metadata中添加一列celllid
metadata<- left_join(x=uterus@meta.data,y= ECs@meta.data, by= "cellid")#原来的seurat和亚群的meta按照cellid合并
metadata$merge_celltype <- ifelse(is.na(metadata$celltype.y), 
                                metadata$celltype.x,as.factor(metadata$new_celltype))
#形成新的一列，分别是原来seurat的细胞注释和亚群的分类注释


uterus@meta.data$merge_celltype <- metadata$merge_celltype#将合并的注释添加到原来的seurat meta即可
Idents(uterus) <- "merge_celltype"

DimPlot(uterus,label = T, pt.size = 0.8, cols = dittoColors())+NoLegend()




