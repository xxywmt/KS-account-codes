#================================================================================

#                        Cellannotation & labels

#================================================================================
library(Seurat)
library(ggplot2)

Allmarkers <- FindAllMarkers(sce_cca, logfc.threshold = 0.3, min.pct = 0.3)
write.csv(Allmarkers, file = 'Allmarkers.csv')
#================================================================================
#Manual annotation, reference to published articles
markers <- c("Pparg", "Myh11", "Mrc1", "Flt1", "Col11a1", "Mymk", "Pax7", "Pdgfra","Ttn","Sox2")
DotPlot(sce_cca, features = markers, col.min = 0)+coord_flip()

#20 Adipocytes
#19 SMC
#13 Macrophages
#14 Endothelial
#7,10,21 Tenocytes
#9 Myoblasts
#11,12 MuSCs
#0,1,3,22 Mesenchymal
#2,4,5,6,8,15,16,18 Myonuclei
#17 NPCs

#================================================================================
#singleR,这里仅仅是演示一下操作，这个效果一般
library(SingleR)
# load("~/data_analysis/Zhou_2024/re-analysis/ref_Mouse_all.RData")
# SingleR_data <- GetAssayData(sce_cca, layer="data")
# SingleR_cluster <- sce_cca$seurat_clusters
# #annotation
# All_singleR <- SingleR::SingleR(test = SingleR_data, 
#                           ref = ref_Mouse, 
#                           labels = ref_Mouse$label.fine, 
#                           method = "cluster", 
#                           clusters = SingleR_cluster, 
#                           assay.type.test = "logcounts", 
#                           assay.type.ref = "logcounts")
# 
# All_celltype = data.frame(ClusterID=rownames(All_singleR),
#                            celltype=All_singleR$labels, stringsAsFactors = FALSE)
# write.csv(All_celltype,"All_celltype.csv",row.names = FALSE)


#================================================================================
#cell annotation

sce_cca$celltype <- "no"
sce_cca$celltype[which(sce_cca$seurat_clusters %in% c('20'))] <- "Adipocytes"
sce_cca$celltype[which(sce_cca$seurat_clusters %in% c('19'))] <- "SMC"
sce_cca$celltype[which(sce_cca$seurat_clusters %in% c('13'))] <- "Macrophages"
sce_cca$celltype[which(sce_cca$seurat_clusters %in% c('14'))] <- "Endothelial"
sce_cca$celltype[which(sce_cca$seurat_clusters %in% c('7','10','21'))] <- "Tenocytes"
sce_cca$celltype[which(sce_cca$seurat_clusters %in% c('9'))] <- "Myoblasts"
sce_cca$celltype[which(sce_cca$seurat_clusters %in% c('17'))] <- "NPCs"
sce_cca$celltype[which(sce_cca$seurat_clusters %in% c('11','12'))] <- "MuSCs"
sce_cca$celltype[which(sce_cca$seurat_clusters %in% c('0','1','3','22'))] <- "Mesenchymal"
sce_cca$celltype[which(sce_cca$seurat_clusters %in% c('2','4','5','6','8','15','16','18'))] <- "Myonuclei"

Idents(sce_cca) <- 'celltype'
DimPlot(sce_cca, reduction = "umap", label = T)

#save files 
save(sce_cca, file = 'sce_cca_cellltype.RData')


#================================================================================
#marker plot
markers <- c("Pparg", "Myh11", "Mrc1", "Flt1", "Col11a1", "Mymk", "Pax7", "Pdgfra","Ttn","Sox2")
DotPlot(sce_cca, features = markers, col.min = 0)+
  theme_bw()+theme(axis.title = element_blank(),
                   axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0),
                   panel.grid.major = element_blank(),
                   panel.grid.minor = element_blank())


VlnPlot(sce_cca, features = markers, stack=T)+
  theme(axis.title = element_blank())+NoLegend()







