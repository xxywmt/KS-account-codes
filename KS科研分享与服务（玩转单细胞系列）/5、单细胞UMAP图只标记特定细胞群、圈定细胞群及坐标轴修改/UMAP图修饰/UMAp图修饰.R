
#==================================================================
#标记颜色
library(Seurat)
DimPlot(scedata, label = T, cols = cluster_cols,repel = T)
length(unique(scedata$singler))
colors <- c("grey","#FB8072","grey","#7BAFDE","grey",
            "grey","grey","grey","grey","grey",
            "grey","grey","grey","grey","grey")
DimPlot(scedata, label = T, cols = colors,repel = T)+
  NoLegend()

#===================================================================

devtools::install_github("sajuukLyu/ggunchull", type = "source")
library(ggunchull)
library(ggplot2)
data <- as.data.frame(scedata[["umap"]]@cell.embeddings)
data$celltype <- scedata$singler
colnames(data)
ggplot(data, aes(x = UMAP_1, 
                 y = UMAP_2, 
                 fill = celltype,
                 color = celltype)) +
  stat_unchull(data=subset(data, celltype=="B_cell"),
               alpha = 0.2, 
               size = 0.5,
               show.legend = F,
               nbin = 300, 
               nsm = 20,
               qval = 0.8,
               sfac = 1.5) +
  geom_point(size = 1) +
  theme_classic()+
  theme(axis.text = element_text(colour = 'black', size = 12))+
  scale_fill_manual(values = cluster_cols) +
  scale_color_manual(values = cluster_cols)


###--------------------------------------------------------
install.packages("tidydr")
library(tidydr)
ggplot(data, aes(x = UMAP_1, 
                 y = UMAP_2, 
                 fill = celltype,
                 color = celltype)) +
  stat_unchull(data=subset(data, celltype=="B_cell"),
               alpha = 0.2, 
               size = 0.5,
               show.legend = F,
               nbin = 300, 
               nsm = 20,
               qval = 0.8,
               sfac = 1.5) +
  geom_point(size = 1) +
  theme_dr()+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())+
  scale_fill_manual(values = cluster_cols) +
  scale_color_manual(values = cluster_cols)
  

