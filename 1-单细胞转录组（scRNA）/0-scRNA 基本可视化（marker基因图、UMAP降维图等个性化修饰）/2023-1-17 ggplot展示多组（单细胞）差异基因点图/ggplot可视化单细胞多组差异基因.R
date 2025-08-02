library(Seurat)
library(dplyr)
library(ggplot2)
library(ggrastr)
library(ggrepel)
#计算所有细胞类型的差异基因
unique(mouse_data$celltype)
celltype <- unique(mouse_data$celltype)

DEGslist <- list()
for (i in 1:length(celltype)) {
  
  sce_data <- subset(mouse_data, idents = celltype[i])
  DEGs <- FindMarkers(sce_data,
                      ident.1 = "10X_ntph_F", 
                      ident.2 = "10X_ntph_M",
                      logfc.threshold = 0,
                      group.by="orig.ident",
                      verbose=T)
  DEGs$celltype <- celltype[i]
  DEGslist[[i]] <- DEGs
}

#得到差异基因列表
cell_type_DEGs <- do.call("rbind",DEGslist)
cell_type_DEGs$gene <- rownames(cell_type_DEGs)
#对数据进行设置，区分显著与非显著
cell_DEs <- mutate(cell_type_DEGs, sig = ifelse(p_val_adj < 0.05 & avg_log2FC > 0.2 | p_val_adj < 0.05 & avg_log2FC < -0.2, "Sig", "NS"))

#定义细胞颜色
cols <- data.frame(celltype=unique(mouse_data$celltype),
                   color = c('#FFFF00', '#33FFFF', '#FF33FF', '#FF3333',
                             '#006699', '#990066','#FFCCCC','#663300'))

cell_DEs <- full_join(cell_DEs, cols, by = "celltype")
cell_DEs <-group_by(cell_DEs, celltype)

#挑选top10基因展示
sigs<-dplyr::filter(cell_DEs, sig == "Sig")
top_5<-sigs %>% group_by(celltype) %>% slice_max(order_by = avg_log2FC, n = 5)
bot_5<-sigs %>% group_by(celltype) %>% slice_min(order_by = avg_log2FC, n = 5)
five<-dplyr::full_join(top_5, bot_5)

#设置细胞顺序
cell_DEs$celltype<-factor(cell_DEs$celltype, levels = c("PMN(0)","PMN(1)",
                                                          "PMN(2)","PMN(3)",
                                                          "PMN(4)","PMN(5)",
                                                          "PMN(6)","PMN(7)"))
cell_DEs_sig<-dplyr::filter(cell_DEs, sig!= "NS")
col_for_plot<-cell_DEs_sig$color

ggplot(cell_DEs, aes(x = celltype, y = avg_log2FC)) +
  geom_jitter_rast(data=cell_DEs[cell_DEs$sig == "NS",],
                   color="grey",
                   width = 0.2, 
                   height = 0.0, 
                   alpha = .25, 
                   shape = 16) +
  geom_jitter_rast(data=cell_DEs[cell_DEs$sig != "NS",],
                   color=col_for_plot,
                   width = 0.2, 
                   height = 0.0, 
                   shape = 16) + 
  theme_bw() +
  theme(axis.text.x = element_text(color = 'black',size = 10), 
        legend.position = "none", 
        axis.line = element_line(colour = "black"),
        panel.border = element_blank(),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        axis.title.x = element_blank(), 
        axis.title.y = element_blank(), 
        axis.text.y = element_text(color = 'black', size = 8))+ 
  geom_text_repel(data = five,label = five$gene, 
                  fontface = "italic", size = 2,
                  max.overlaps = Inf) +
  ggtitle("Test vs Control DEGs")

