

#单个样本，NMF gene program基因表达热图绘制


anno.info <- data.frame(Type = rep(paste0("Program", 1:8), 
                                   sapply(HC_Program, function(x){length(x)})))
top.anno <- HeatmapAnnotation(cluster = sample_obj[[1]]$seurat_clusters,
                              annotation_legend_param = list(legend_direction = 'horizontal',
                                                          border ="black",
                                                          ncol =8,
                                                          show_annotation_name = F,
                                                          labels_gp = gpar(fontsize = 8,col='black',font = 3)))


#legend
heatmap_legend_param = list(color_bar = "continuous",
                            legend_width = unit(5, "cm"),
                            legend_height = unit(0.3, "cm"),
                            title = "Expression",
                            title_position="topcenter",
                            legend_direction = 'horizontal',
                            border ="black",
                            labels_gp = gpar(fontsize = 8,col='black',font = 3))

#label gene in each gene program

gene_labes <- data.frame(gene = c("DOCK5","PLEKHA5","CTNNA2","PCAT1","USP53","ADAMTS6",
                                  "CDHR3","TMEM232","ADGB","CFAP43","CEP126",
                                  "MORN2","SNTN","FAM92B","CAPS","AGR3" ,
                                  "LDB2","PRKG1","SPARC","ANO2","GNLY","SPARCL1",
                                  "NOCT","SNX9","NFKB1","LSMEM2",
                                  "AMPD3","FBXL18",
                                  "IGLC2","IGHA1","JCHAIN","CCNA1",
                                  "IGSF10","PPP1R1C"),
                         gp_color = c(rep("#8DD3C7",6), rep("#FFFFB3",5),rep("#BEBADA",5),rep("#FB8072",6),
                                      rep("#80B1D3",4),rep("#FDB462",2),rep("#B3DE69",4),rep("#FCCDE5",2)))

gene_indices <- match(gene_labes$gene, rownames(data_vm[[1]][unlist(HC_Program),]))

# 创建行注释
ha <- rowAnnotation(
  foo = anno_mark(
    at = gene_indices, # 特定基因的位置
    labels = gene_labes$gene, # 特定基因的名称
    side = "right",
    labels_gp = gpar(fontsize = 10, col = gene_labes$gp_color) # 调整字体大小和颜色
  )
)


pdf('./GP_heat.pdf', width = 10,height = 10)

#plot heatmap
ht_exp <- Heatmap(data_vm[[1]][unlist(HC_Program),], 
                  name = "Expression", cluster_rows = F, 
                  show_row_dend = F, show_column_dend = F, 
                  show_row_names = F, show_column_names = F,
                  row_split = anno.info$Type,
                  border = 'black',
                  row_gap = unit(0.1, "pt"),
                  row_title = NULL,
                  heatmap_legend_param = heatmap_legend_param,
                  right_annotation = ha,
                  top_annotation = top.anno,
                  column_title  = 'Patient 1',
                  col = colorRampPalette(c('#FFF7F3', '#FDE0DD', '#FCC5C0', '#FA9FB5', '#F768A1',
                                           '#DD3497', '#AE017E', '#7A0177', '#49006A'))(100))



draw(ht_exp, heatmap_legend_side = "bottom", annotation_legend_side = "bottom",merge_legend=T)

dev.off()

