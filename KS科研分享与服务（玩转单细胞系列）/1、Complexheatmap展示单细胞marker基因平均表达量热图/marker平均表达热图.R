#######################################################
library(Seurat)
human_data <- readRDS("D:/KS/human_data.rds")#加载单细胞数据
DefaultAssay(human_data) <- "RNA"
all.markers  <- FindAllMarkers(human_data, 
                               only.pos = TRUE, 
                               min.pct = 0.25, 
                               logfc.threshold = 0.75)


#这里的基因可以是marker，也可以是自己选定需要展示的基因
gene <- c("SPARCL1","GNG11","IFITM3","AQP1","IGFBP7",
          "CD3D","CD2","CD3G","CD3E","TRBC2","PTPRC",
          "AIF1","MS4A6A","MNDA","SPI1","LYZ",
          "S100A9","S100A8","CALML3","FXYD3","LY6D",
          "CPA3","MS4A2","HPGDS","TPSAB1")




#计算平均表达量
gene_cell_exp <- AverageExpression(human_data,
                                   features = gene,
                                   group.by = 'celltype',
                                   slot = 'data') 
gene_cell_exp <- as.data.frame(gene_cell_exp$RNA)

#complexheatmap作图
library(ComplexHeatmap)
#顶部细胞类型注释
df <- data.frame(colnames(gene_cell_exp))
colnames(df) <- 'class'
top_anno = HeatmapAnnotation(df = df,#细胞名/cluster
                             border = T,
                             show_annotation_name = F,
                             gp = gpar(col = 'black'),
                             col = list(class = c('Macrophage'="#9ECABE",
                                                     'T cell'="#F6F5B4",
                                                     'mDC'="#2F528F",
                                                     "Neutrophil"="#E3AD68",
                                                     "Mast"="#ACD45E")))#颜色设置
#数据标准化缩放一下
marker_exp <- t(scale(t(gene_cell_exp),scale = T,center = T))
Heatmap(marker_exp,
        cluster_rows = F,
        cluster_columns = F,
        show_column_names = F,
        show_row_names = T,
        column_title = NULL,
        heatmap_legend_param = list(
          title=' '),
        col = colorRampPalette(c("#0000EF","black","#FDFE00"))(100),
        border = 'black',
        rect_gp = gpar(col = "black", lwd = 1),
        row_names_gp = gpar(fontsize = 10),
        column_names_gp = gpar(fontsize = 10),
        top_annotation = top_anno)



###################################################
#添加行名的分屏注释
col_cluster <- setNames(c(rep("#9ECABE",5), rep("#F6F5B4",6),
                          rep("#2F528F",5), rep("#E3AD68",5),
                          rep("#ACD45E",4)),
                        rownames(marker_exp))#设置对应标签颜色

row_info = rowAnnotation(foo = anno_text(rownames(marker_exp), 
                              location = 0, 
                              just = "left",
                              gp = gpar(fill = col_cluster, #设置填充
                                        col = "black"),
                              width = max_text_width(rownames(marker_exp))*1.2))


Heatmap(marker_exp,
        cluster_rows = F,
        cluster_columns = F,
        show_column_names = F,
        show_row_names = T,
        column_title = NULL,
        heatmap_legend_param = list(
          title=' '),
        col = colorRampPalette(c("#0000EF","black","#FDFE00"))(100),
        border = 'black',
        rect_gp = gpar(col = "black", lwd = 1),
        row_names_gp = gpar(fontsize = 10),
        column_names_gp = gpar(fontsize = 10),
        top_annotation = top_anno)+row_info




