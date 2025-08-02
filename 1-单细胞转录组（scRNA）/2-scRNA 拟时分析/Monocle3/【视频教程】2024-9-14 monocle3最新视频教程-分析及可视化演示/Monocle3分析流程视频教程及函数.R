#!/usr/bin/env R
### Pseudotim
library(monocle3)
library(Seurat)
library(ggplot2)
library(dplyr)


setwd('D:\\KS项目\\公众号文章\\视频教程---Monocle3拟时分析演示及拟时热图函数')
Idents(cytotrace2_sce) <- 'cluster'
DimPlot(cytotrace2_sce, label = T, pt.size = 3)
cytotrace2_sce$celltype <- cytotrace2_sce$cluster
#-----------------------------------------------------------------------------

#             section1： Monocle3流程

#-----------------------------------------------------------------------------
#构建cds对象
#三个文件：expression matrix， matedata， gene_metadata
expression_matrix <- GetAssayData(cytotrace2_sce, layer="counts", assay = "RNA")
cell_metadata <- cytotrace2_sce@meta.data
gene_annotation <- data.frame(gene_short_name = rownames(expression_matrix))
rownames(gene_annotation) <- rownames(expression_matrix)

cds <- new_cell_data_set(expression_matrix,
                         cell_metadata = cell_metadata,
                         gene_metadata = gene_annotation)


#Pre-process the data
#monocle3轨迹分析依然需要跑它的降维流程，但是有有一些其他的步骤
cds <- preprocess_cds(cds, method = "PCA",num_dim = 20)
plot_pc_variance_explained(cds)#展示PC数，和seurat降维一摸一样


#降维聚类，可选择UMAP、PCA或者TSNE
cds <- reduce_dimension(cds,reduction_method='UMAP',preprocess_method = 'PCA')
cds <- cluster_cells(cds)

#替换分群
sam<-FetchData(cytotrace2_sce,vars=c("orig.ident","celltype","UMAP_1","UMAP_2"))
reducedDims(cds)$UMAP<-sam[,c("UMAP_1","UMAP_2")]
colnames(reducedDims(cds)$UMAP)=c("V1","V2")
plot_cells(cds, color_cells_by="celltype",cell_size=2,group_label_size=4) 
cds@clusters$UMAP$clusters <- cytotrace2_sce@active.ident
# plot_cells(cds, color_cells_by="cluster",cell_size=2,group_label_size=4) 
#轨迹推断
mycds1 <- learn_graph(cds,
                   verbose=T,
                   use_partition=F,
                   learn_graph_control=list(minimal_branch_len=9.5,#在图修剪过程中要保留的分支直径路径的最小长度。默认值是10。
                                            euclidean_distance_ratio=1#生成树中两个末端节点的欧氏距离与生成树上允许连接的任何连接点之间的最大距离之比。默认值为1。
                   ))


plot_cells(mycds1, 
           color_cells_by = 'celltype',
           label_groups_by_cluster=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE,
           cell_size=2,group_label_size=4,
           trajectory_graph_color='#023858',
           trajectory_graph_segment_size = 1)

#定义root cell, 推断拟时方向
# mycds1 <- order_cells(mycds1)
mycds1 <-
  order_cells(mycds1,
              reduction_method = 'UMAP',
              root_cells = colnames(mycds1[, clusters(mycds1) == c("YSMP")]))



plot_cells(mycds1, label_cell_groups = F, 
           color_cells_by = "pseudotime", 
           label_branch_points = F, 
           label_roots =F,
           label_leaves =F,
           graph_label_size = 0, 
           cell_size=2, 
           trajectory_graph_color='black',
           trajectory_graph_segment_size = 2)





#-----------------------------------------------------------------------------

#   section2： Monocle3流程简洁办法-针对已经构建好seurat以及celltype注释

#-----------------------------------------------------------------------------
###
###因为我们已经跑了seurat的降维了，所以monocle3的降维完全是可以不跑的
###define a function

ks_run_monocle3 <- function(object,#seurat obj
                            idents,#cellanno
                            redu_Method = "UMAP", #c("UMAP","TSNE")
                            use_partition,
                            learn_graph_control,
                            define_root=F,
                            know_root=F,
                            root_state
                            ){
  
  require(Seurat)
  require(monocle3)
  require(SeuratWrappers)
  
  Idents(object) <- idents
  #creat cds obj
  cds <- as.cell_data_set(object)
  
  #add the cluster and cellannotation information to cds
  partition <- c(rep(1, length(cds@colData@rownames)))
  names(partition) <- cds@colData@rownames
  partition <- as.factor(partition)
  
  if(redu_Method=="UMAP"){
    
    cds@clusters$UMAP$partitions <- partition
    active_cellanno <- object@active.ident
    cds@clusters$UMAP$clusters <- active_cellanno
    
    #UMAP 坐标
    cds@int_colData@listData$reducedDims$UMAP <-
      object@reductions$umap@cell.embeddings
    
    
    get_earliest_principal_node <- function(cds){
      cell_ids <- dim(cds)[2]
      closest_vertex <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
      closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
      root_pr_nodes <- igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names(which.max(table(closest_vertex[cell_ids,]))))]
      root_pr_nodes
    }
    
    
    
  }else{
    
    cds@clusters$TSNE$partitions <- partition
    active_cellanno <- object@active.ident
    cds@clusters$TSNE$clusters <- active_cellanno
    
    #UMAP 坐标
    cds@int_colData@listData$reducedDims$TSNE <-
      object@reductions$tsne@cell.embeddings
    
    
    get_earliest_principal_node <- function(cds){
      cell_ids <- dim(cds)[2]
      closest_vertex <- cds@principal_graph_aux[["TSNE"]]$pr_graph_cell_proj_closest_vertex
      closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
      root_pr_nodes <- igraph::V(principal_graph(cds)[["TSNE"]])$name[as.numeric(names(which.max(table(closest_vertex[cell_ids,]))))]
      root_pr_nodes
    }
    
  }
  
  #Learn the trajectory graph
  cds <- learn_graph(cds, use_partition, learn_graph_control=learn_graph_control)

  #Order the cells in pseudotime
  if(define_root==F){
    
    cds <-  order_cells(cds)
    
  }else{
      
    if(know_root==F){
      
      cds <- order_cells(cds, root_pr_nodes=get_earliest_principal_node(cds))
      
      
    }else{
      
      if(redu_Method=="UMAP"){
        
        cds <-
          order_cells(cds,
                      reduction_method = 'UMAP',
                      root_cells = colnames(cds[, clusters(cds) == root_state]))
        
      }else{
        
        cds <-
          order_cells(cds,
                      reduction_method = 'TSNE',
                      root_cells = colnames(cds[, clusters(cds) == root_state]))
        
      }
      
      
    }
    

    }
  
  return(cds)
  
}



##run
cds_data <- ks_run_monocle3(object=cytotrace2_sce,
                     idents="cluster",
                     use_partition=F,
                     learn_graph_control=list(minimal_branch_len=9.5,euclidean_distance_ratio=1),
                     define_root=T,
                     know_root=T,
                     root_state="YSMP")

cds_data1 <- ks_run_monocle3(object=cytotrace2_sce,
                            idents="cluster",
                            use_partition=F,
                            learn_graph_control=list(minimal_branch_len=9.5,euclidean_distance_ratio=1),
                            define_root=F)


cds_data2 <- ks_run_monocle3(object=cytotrace2_sce,
                             idents="cluster",
                             use_partition=T,
                             learn_graph_control=list(minimal_branch_len=15,euclidean_distance_ratio=10),
                             define_root=T,
                             know_root=F)


#plot
plot_cells(cds_data, label_cell_groups = F, 
           color_cells_by = "pseudotime", 
           label_branch_points = F, 
           label_roots =F,
           label_leaves =F,
           graph_label_size = 0, 
           cell_size=2, 
           trajectory_graph_color='black',
           trajectory_graph_segment_size = 2)




#-----------------------------------------------------------------------------

#   section3： 拟时热图函数

#-----------------------------------------------------------------------------
#在monocle3分析中，我们使用graph_test函数分析过拟时差异基因，这个过程比较慢
modulated_genes <- graph_test(cds_data, neighbor_graph = "principal_graph", cores = 5)
plot_genes <- row.names(subset(modulated_genes, q_value < 0.01 & morans_I > 0.25))


#热图函数主体

ks_monocle3_heatmap <- function(cds,
                                graph_gene,#character vetor
                                celltype_color,
                                num_clusters,
                                cluster_color,
                                labels = F,
                                label_genes
                                ){
  
  #require packages
  require(pheatmap)
  require(RColorBrewer)
  require(dplyr)
  
  ##挑选我们前面确定需要展示的基因
  #数据拟合平滑处理smooth.spline。计算Z-score
  pt.matrix1 <- as.matrix(exprs(cds)[match(graph_gene, 
                                           rownames(rowData(cds))), 
                                     order(pseudotime(cds))])
  pt.matrix <-
    t(apply(pt.matrix1, 1, function(x) {
      smooth.spline(x, df = 3)$y
    }))
  pt.matrix <- t(apply(pt.matrix, 1, function(x) {
    (x - mean(x)) / sd(x)
  }))


  #pseudotime
  pseudotime <- pseudotime(cds) %>% as.data.frame()
  pseudotime$cell <- rownames(pseudotime)
  colnames(pseudotime)[1] <- "peu"

  celltype <- cds@clusters$UMAP %>% as.data.frame()
  celltype$cell <- rownames(celltype)


  merge <-merge(pseudotime, celltype, by = 'cell')
  merge <- merge[order(merge$peu), ]#数据按照拟时序从笑到大排列


  # colnames(pt.matrix) <- merge$clusters
  
  
  callback = function(hc, mat){
    sv = svd(t(mat))$v[,1]
    dend = reorder(as.dendrogram(hc), wts = sv)
    as.hclust(dend)
  }
  
  
  p1 <- pheatmap::pheatmap(pt.matrix, 
                           useRaster = T,
                           cluster_cols=FALSE, 
                           cluster_rows=T, 
                           show_rownames=F, 
                           show_colnames=F, 
                           clustering_method = "ward.D2",
                           num_clusters=num_clusters,
                           filename=NA,
                           border_color = NA,
                           fontsize_row = 8,
                           color=colorRampPalette(c('#1A5592','white',"#B83D3D"))(100),
                           clustering_callback = callback)
  
  
  #行注释
  annotation_row <- data.frame(Cluster=factor(cutree(p1$tree_row, num_clusters)))
  row.names(annotation_row) <- rownames(pt.matrix)

  
  #列注释
  merge <- merge[,c(2,4)]
  colnames(pt.matrix) <- seq(1,ncol(pt.matrix))
  row.names(merge) <- colnames(pt.matrix)
  
  #color
  rowcolor <- cluster_color
  names(rowcolor) <- seq(1,num_clusters)
  
  colcolor <- celltype_color
  names(colcolor) <- unique(merge$clusters)
  
  
  
  #注释颜色设置
  ann_colors <- list(Cluster=rowcolor,
                     peu=colorRampPalette(c('#1A5592','white',"#B83D3D"))(100),
                     clusters=colcolor) #颜色设置
  
  
  if(labels==F){
    
    p2 <- pheatmap::pheatmap(pt.matrix, 
                             cluster_cols=FALSE, 
                             cluster_rows=T, 
                             show_rownames=F, 
                             show_colnames=F, 
                             clustering_method = "ward.D2",
                             filename=NA,
                             num_clusters=num_clusters,
                             border_color = NA,
                             fontsize_row = 8,
                             color=colorRampPalette(c("#0D0887FF","#42049EFF","#6A00A8FF","#900DA4FF",
                                                                 "#E16462FF","#FCA636FF","#FCCE25FF","#F0F921FF"))(100),
                                                                 annotation_colors=ann_colors,
                             annotation_row = annotation_row,
                             clustering_callback = callback,
                             annotation_names_col = F,
                             annotation_names_row = F,
                             annotation_col = merge,
                             treeheight_row=10,
                             main="Pseudotime")
    return(p2)
    
  }else{
    
    add.flag <- function(pheatmap,
                         kept.labels,
                         repel.degree) {
      
      # repel.degree = number within [0, 1], which controls how much 
      #                space to allocate for repelling labels.
      ## repel.degree = 0: spread out labels over existing range of kept labels
      ## repel.degree = 1: spread out labels over the full y-axis
      
      heatmap <- pheatmap$gtable
      
      new.label <- heatmap$grobs[[which(heatmap$layout$name == "row_names")]] 
      
      # keep only labels in kept.labels, replace the rest with ""
      new.label$label <- ifelse(new.label$label %in% kept.labels, 
                                new.label$label, "")
      
      # calculate evenly spaced out y-axis positions
      repelled.y <- function(d, d.select, k = repel.degree){
        # d = vector of distances for labels
        # d.select = vector of T/F for which labels are significant
        
        # recursive function to get current label positions
        # (note the unit is "npc" for all components of each distance)
        strip.npc <- function(dd){
          if(!"unit.arithmetic" %in% class(dd)) {
            return(as.numeric(dd))
          }
          
          d1 <- strip.npc(dd$arg1)
          d2 <- strip.npc(dd$arg2)
          fn <- dd$fname
          return(lazyeval::lazy_eval(paste(d1, fn, d2)))
        }
        
        full.range <- sapply(seq_along(d), function(i) strip.npc(d[i]))
        selected.range <- sapply(seq_along(d[d.select]), function(i) strip.npc(d[d.select][i]))
        
        return(unit(seq(from = max(selected.range) + k*(max(full.range) - max(selected.range)),
                        to = min(selected.range) - k*(min(selected.range) - min(full.range)), 
                        length.out = sum(d.select)), 
                    "npc"))
      }
      new.y.positions <- repelled.y(new.label$y,
                                    d.select = new.label$label != "")
      new.flag <- segmentsGrob(x0 = new.label$x,
                               x1 = new.label$x + unit(0.15, "npc"),
                               y0 = new.label$y[new.label$label != ""],
                               y1 = new.y.positions)
      
      # shift position for selected labels
      new.label$x <- new.label$x + unit(0.2, "npc")
      new.label$y[new.label$label != ""] <- new.y.positions
      
      # add flag to heatmap
      heatmap <- gtable::gtable_add_grob(x = heatmap,
                                         grobs = new.flag,
                                         t = 4, 
                                         l = 4
      )
      
      # replace label positions in heatmap
      heatmap$grobs[[which(heatmap$layout$name == "row_names")]] <- new.label
      
      # plot result
      grid.newpage()
      grid.draw(heatmap)
      
      # return a copy of the heatmap invisibly
      invisible(heatmap)
    }
    
    
    
    p3 <- pheatmap::pheatmap(pt.matrix, 
                             cluster_cols=FALSE, 
                             cluster_rows=T, 
                             show_rownames=4, 
                             show_colnames=F, 
                             clustering_method = "ward.D2",
                             filename=NA,
                             num_clusters=num_clusters,
                             border_color = NA,
                             fontsize_row = 8,
                             color=colorRampPalette(c("#0D0887FF","#42049EFF","#6A00A8FF","#900DA4FF",
                                                                 "#E16462FF","#FCA636FF","#FCCE25FF","#F0F921FF"))(100),
                                                                 annotation_colors=ann_colors,
                             annotation_row = annotation_row,
                             clustering_callback = callback,
                             annotation_names_col = F,
                             annotation_names_row = F,
                             annotation_col = merge,
                             treeheight_row=10,
                             main="Pseudotime")
    
    
    p4 = add.flag(p3,kept.labels = label_genes,repel.degree = 0.2)
    return(p4)
    
  }
  
  
}


#plot

ht1 = ks_monocle3_heatmap(cds = cds_data,
                        graph_gene = plot_genes,
                        celltype_color = c("#E69253", "#EDB931", "#E4502E", "#4f372d"),
                        cluster_color =c("#8f657d", "#42819F", "#86AA7D", "#CBB396"),
                        num_clusters=4)


#label gene
genes <- c("C1QB","C1QC","C1QA","MRC1","LGMN","MS4A7","MAF","FOLR2",
           "HLA-DPA1","CLEC10A","IL10RA","CD163","KCTD12","CLEC7A","MS4A6A","CD14",
           "ITM2A","CYTL1","MDK","SELP","CD24",
           "S100A8","S100A9","S100A12")

ht2 = ks_monocle3_heatmap(cds = cds_data,
                        graph_gene = plot_genes,
                        celltype_color = c("#E69253", "#EDB931", "#E4502E", "#4f372d"),
                        cluster_color =c("#8f657d", "#42819F", "#86AA7D", "#CBB396"),
                        num_clusters=4,
                        labels = T,
                        label_genes = genes)






