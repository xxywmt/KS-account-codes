

#函数主体，请先运行
ks_single_gene_heatmap <- function(object, #单细胞seurat obj
                                     assay, #seurat assay
                                     genes, #需要plot的基因
                                     bar , #注释
                                     cluster_order=NULL,#是否自定义celltype顺序
                                     border = T,#热图是否添加边框
                                     column_gap=0.01,#热图列分割
                                     show_rownames = T, #是否显示行名
                                     cols_anno=NULL, #热图top注释颜色
                                     heat_cols=colorRampPalette(c("dodgerblue3","white","Tomato2"))(n=100),
                                     anno_enrich = F,#是否添加富集注释（当然这个注释可以不是富集的内容），
                                     #需要注意，添加这个注释，一定要设置cluster_order
                                     cluster_gene_length=NULL,#每种celltype plot的基因数量，向量，顺序与cluster_order一致
                                     enrich_terms=NULL,#展示的注释文字
                                     rownames_anno=NULL,#如果基因过多，不显示所有基因，可以展示部分
                                     min = -2.5, max = 2.5, fontsize = 12){
  
  #unique genes
  genes <- intersect(genes, rownames(object))
  
  #exp data
  if(is_empty(GetAssayData(object,assay, layer = 'scale.data'))){
    
    exp <- GetAssayData(object, assay, layer = "counts")[genes,]
    exp <- log10(exp + 1)
    exp <- scale(exp, center = TRUE, scale = TRUE)
    
  }else{
    
    exp <- GetAssayData(object, slot = "scale.data")[genes,]
    
  }
  
  
  pmed <- function(x) pmin(pmax(x, min), max)
  exp <- apply(exp, 2, pmed)
  
  
  # Order cells
  if(length(bar) == 1) {
    
    bar_col <- object@meta.data[,c(bar)] %>% as.data.frame()
    rownames(bar_col) <- rownames(object@meta.data)
    colnames(bar_col) <- bar
    
    
    
  }else {
    
    
    bar_col <- object@meta.data[, bar]
    
    
  }
  
  
  if(!is.null(cluster_order)){
    
    
    bar_col[,1] <- factor(bar_col[,1], levels = cluster_order)
    bar_col <- bar_col[order(bar_col[,1]), ,drop=F]
    # 
    # if(length(bar) == 1){
    #   
    #   bar_col$cellid <- rownames(bar_col)
    #   bar_col <- bar_col[order(bar_col[,1]), ]
    #   bar_col1 <- bar_col[,1] %>% as.data.frame()
    #   
    #   
    #   
    # }else{
    #   
    #   bar_col <- bar_col[order(bar_col[,1]), ]
    #   
    # }
    
  }
  
  
  exp <- exp[ , rownames(bar_col)]
  
  
  if(border == T){
    
    border1  = TRUE
    border2  ='black'
    
  }
  
  
  
  # Heatmap annotation
  anno_top <- HeatmapAnnotation(df = bar_col, 
                                col = cols_anno,
                                border = border1,
                                show_annotation_name = F,
                                annotation_name_gp = gpar(fontsize = (fontsize-2)),
                                simple_anno_size = unit(3, "mm"),
                                annotation_legend_param = list(title_gp = gpar(fontsize = (fontsize-2), fontface = "bold"),
                                                               labels_gp = gpar(fontsize = (fontsize-2)),
                                                               grid_height = unit(3.5, "mm"),
                                                               grid_width = unit(3.5, "mm")))
  
  
  #legend
  heatmap_legend_param = list(color_bar = "continuous",
                              legend_direction = "vertical",
                              legend_width = unit(0.5, "cm"),
                              legend_height = unit(2, "cm"),
                              title = "Z-Score",
                              title_position="leftcenter-rot",
                              border ="black",
                              labels_gp = gpar(fontsize = 8,col='black',font = 3))
  
  
  
  if(!is.null(rownames_anno)){
    
    gene_indices <- match(rownames_anno, rownames(exp))
    
    # 创建行注释
    ha <- rowAnnotation(
      foo = anno_mark(
        at = gene_indices, # 特定基因的位置
        labels = rownames_anno, # 特定基因的名称
        side = "left",
        labels_gp = gpar(fontsize = 10, col = "black") # 调整字体大小和颜色
      )
    )
    
  }
  
  
  
  if(anno_enrich == F){
    
    Heatmap(exp,
            cluster_rows = FALSE,
            cluster_columns = FALSE,
            show_column_names = FALSE,
            show_row_names	= show_rownames,
            column_split = bar_col[, 1],
            top_annotation = anno_top,
            row_names_side = "left",
            column_title = NULL,
            left_annotation  = ha,
            heatmap_legend_param = heatmap_legend_param,
            col = heat_cols,
            border = border2,
            row_names_gp = gpar(fontsize = 8),
            column_gap = unit(column_gap, "pt"))
    
  }else{
    
    
    align_to = split(seq_len(nrow(exp)), rep(cluster_order,cluster_gene_length))
    
    
    Heatmap(exp,
            cluster_rows = FALSE,
            cluster_columns = FALSE,
            show_column_names = FALSE,
            show_row_names	= show_rownames,
            column_split = bar_col[, 1],
            row_names_side = "left",
            top_annotation = anno_top,
            column_title = NULL,
            left_annotation = ha,
            heatmap_legend_param = heatmap_legend_param,
            col = heat_cols,
            border = border2,
            row_names_gp = gpar(fontsize = 8),
            column_gap = unit(column_gap, "pt"),
            right_annotation  = rowAnnotation(textbox = anno_textbox(align_to = align_to,
                                                                   enrich_terms,
                                                                   by="anno_block",
                                                                   just  = 'right',
                                                                   background_gp = gpar(fill = c("white","white"),
                                                                                        col = c("white")),
                                                                   gp=gpar(fontsize = 10,col = "black"),
                                                                   max_width = unit(5, "mm"))))

    
  }
  
  
}

