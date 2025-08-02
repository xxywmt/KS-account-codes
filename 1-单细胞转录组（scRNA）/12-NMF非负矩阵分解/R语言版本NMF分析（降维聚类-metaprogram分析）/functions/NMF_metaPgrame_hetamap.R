
NMF_metaPgrame_hetamap <- function(Mat_jac,#jac 相似矩阵
                           module_k,#模块划分，自定义
                           module_color=F,#模块颜色
                           Heatmap_col=NULL,#热图颜色
                           rect_color){#框选的颜色
  
  
  
  
  if(is.null(Heatmap_col)){
    
    col<-c(colorRampPalette(c("white", rev(magma(323, begin = 0.15))[1]))(10), rev(magma(323, begin = 0.18)))

    
  }else{
    
    col = Heatmap_col
    
  }
  
  
  x=pheatmap::pheatmap(Mat_jac,
                       color=col,
                       clustering_method = "ward.D2",
                       show_rownames=FALSE,
                       show_colnames = FALSE,
                       cutree_rows = module_k,
                       cutree_cols = module_k)
  
  
  annotation_row <- data.frame(Cluster=factor(cutree(x$tree_row, module_k)))
  annotation_row$sample <- sub("_.*", "", rownames(annotation_row))
  annotation_col <- data.frame(Cluster=factor(cutree(x$tree_col, module_k)))
  
  row_order <- annotation_row
  row_order$regulon <- rownames(row_order)
  row_order <- row_order[order(row_order$Cluster),]
  
  # write.csv(row_order, file = './module.csv')
  
  anno_col = annotation_col
  anno_col$TF <- rownames(anno_col)
  
  index <- x$tree_col$order
  TFs <- x$tree_col$labels
  ord_TF <- c()
  for (i in index) {
    
    ord_TF <- append(ord_TF, TFs[i])
    
  }
  
  anno_col <- anno_col[ord_TF,]
  anno_col$Modules <- paste0("MP",anno_col$Cluster)
  

  
  if(module_color==F){
    
    calm = c("#7DD06F", "#844081", "#688EC1", "#C17E73", "#484125", 
             "#6CD3A7", "#597873","#7B6FD0", "#CF4A31", "#D0CD47",
             "#722A2D", "#CBC594", "#D19EC4", "#5A7E36", "#D4477D",
             "#403552", "#76D73C", "#96CED5", "#CE54D1", "#C48736")
    
    module_num <- unique(anno_col$Cluster) 
    cluster_color = setNames(calm[1:module_k],module_num) 
    
    
    
  }else{
    
    
    module_num <- unique(anno_col$Cluster)
    cluster_color = setNames(module_color,module_num) 
    
    
  }
  
  
  cluster_color_m <- as.data.frame(cluster_color)
  cluster_color_m$Modules <- paste0("MP",rownames(cluster_color_m))
  rownames(cluster_color_m) <- cluster_color_m$Modules
  
  
  heatmap_legend_param = list(color_bar = "continuous",
                              legend_direction = "vertical",
                              legend_width = unit(1, "cm"),
                              legend_height = unit(5, "cm"),
                              title = "Jaccard index (similarity)",
                              title_position="leftcenter-rot",
                              border ="black",
                              labels_gp = gpar(fontsize = 8,col='black',font = 3))
  
  
  
  hm = ComplexHeatmap::pheatmap(Mat_jac, #ph$tree_row$order
                                annotation_col = annotation_row,
                                clustering_method = "ward.D2",
                                show_rownames=FALSE,
                                show_colnames = FALSE,
                                color=col,
                                border_color = NA,
                                show_row_dend =F,
                                show_column_dend  = F,
                                name = "ht",
                                annotation_names_col = F,
                                annotation_names_row = F,
                                annotation_legend=T,
                                annotation_colors= list(Cluster = cluster_color),
                                heatmap_legend_param = heatmap_legend_param)
  
  # 
  # if(!is.null(label_reg)){
  #   
  #   label_reg <- label_reg
  #   index <- which(rownames(Mat_jac)%in% label_reg)
  #   customRowLabel <- rownames(Mat_jac)[index]
  #   
  #   hm <- hm+rowAnnotation(anno = anno_mark(at = index,
  #                                           labels = customRowLabel,
  #                                           side = "right",
  #                                           padding = unit(2, "mm"),
  #                                           link_width = unit(3, "mm"),
  #                                           extend = unit(0.1, "mm"),
  #                                           labels_gp = gpar(fontsize = 8),
  #                                           link_gp = gpar(col='black',lwd=1)))
  #   
  # }
  # 
  
  draw(hm)
  
  ord = anno_col$Cluster
  dup = (which(!duplicated(ord)) - 1)
  fract = dup / nrow(anno_col)
  width =  c(fract[-1], 1) - fract
  
  decorate_heatmap_body("ht", {
    grid.rect(unit(fract, "native"), 
              unit(1-fract, "native"), 
              unit(width, "native"), 
              unit(width, "native"), 
              hjust = 0, 
              vjust = 1, 
              gp = gpar(col = rect_color, lty = 1, lwd = 2, fill=NA))
  })
  
  
  decorate_heatmap_body("ht", {
    grid.rect(unit(0, "native"), 
              unit(1, "native"), 
              unit(1, "native"), 
              unit(1, "native"), 
              hjust = 0, 
              vjust = 1, 
              gp = gpar(col = 'black', lty = 1, lwd = 2, fill=NA))
  })
  
  
  
  
  label_m <- unique(anno_col$Modules)
  cluster_color_m <- cluster_color_m[label_m, ]
  
  decorate_heatmap_body("ht", {
    
    
    grid.text(label_m, 
              unit(fract+0.25, "native"), 
              unit(1-fract-0.05, "native"), 
              gp=gpar(fontsize=15, col=cluster_color_m$cluster_color, fontface="bold"))
    
  })
  
  
  return(hm)
}
