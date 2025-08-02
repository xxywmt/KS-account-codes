setwd("D:/KS项目/公众号文章/slingshot拟时轨迹分析")
BiocManager::install("kstreet13/slingshot")
library(slingshot)
library(Seurat)
library(devtools)
library(Seurat)
library(cowplot)
library(ggplot2)
library(Matrix)
library(dplyr)
BiocManager::install("tradeSeq")
library(tradeSeq)
library(RColorBrewer)

#github：https://github.com/stellar/slingshot
#官网使用手册：https://bioconductor.org/packages/release/bioc/vignettes/slingshot/inst/doc/vignette.html

#slingshot轨迹分析需要准备两个文件
#1、具有降维信息的cell Matrix
#2、celltype cluster label

#============================================================================
#                            step1:准备分析文件run slingshot
#============================================================================
mouse_data <- readRDS("D:/KS项目/公众号文章/monocle3拟时分析/mouse_data.rds")

#我们大多使用Seurat单细胞对象，这里准备文件的后见一般有两种方式

###method1，最简单的办法，直接将Seurat对象转为SingleCellExperiment，因为slingshot的input支持：matrix, SingleCellExperiment, SlingshotDataSet, and PseudotimeOrdering.
sce <- as.SingleCellExperiment(mouse_data, assay = "RNA")#至于assay选啥按照自己实际数据，可能你的数据是integrated or SCT
#slingshot可以选择轨迹起点和终点，这里我们设置起点，起点的选择一般依据数据实际意义，生物学背景或者可以使用
#我们之前讲过的CytoTRACE去辅助推断轨迹root，不过还是要结合具体的生物学背景，不可盲目
sce_slingshot1 <- slingshot(sce, #这里是SingleCellExperiment单细胞对象
                     reducedDim = 'UMAP', #降维方式
                     clusterLabels = sce$celltype, #celltype
                     start.clus = 'PMN(0)', #轨迹起点,也可以不定义
                     approx_points = 150)


###method2，一步一步提取
#提取表达矩阵并构建SingleCellExperiment单细胞对象
expdata <- as.matrix(GetAssayData(object = mouse_data, slot = "data"))
sce <- SingleCellExperiment(assays = List(counts = expdata))
#添加降维信息到SingleCellExperiment对象
reduction_sce <- Embeddings(object = mouse_data, reduction = "umap")
reducedDims(sce) <- SimpleList(UMAP = reduction_sce)
colData(sce)$celltype <- mouse_data@meta.data$celltype
colData(sce)$orig.ident <- mouse_data@meta.data$orig.ident #这里的orig.ident在我这个数据里面相当于分组

#run slingshot
sce_slingshot2 <- slingshot(sce, 
                           clusterLabels = 'celltype', 
                           reducedDim = 'UMAP', 
                           start.clus = 'PMN(0)', 
                           approx_points = 150)


# SlingshotDataSet(sce_slingshot2) 查看轨迹信息

#可以看出，我们这个数据推断出3条轨迹
# class: SlingshotDataSet 
# 
# Samples Dimensions
# 6025          2
# 
# lineages: 3 
# Lineage1: PMN(0)  PMN(2)  PMN(5)  PMN(1)  PMN(4)  
# Lineage2: PMN(0)  PMN(2)  PMN(5)  PMN(3)  
# Lineage3: PMN(0)  PMN(2)  PMN(6)  PMN(7)  
# 
# curves: 3 
# Curve1: Length: 18.39	Samples: 3918.34
# Curve2: Length: 19.222	Samples: 3543.35
# Curve3: Length: 20.293	Samples: 2525.62


#============================================================================
#                            step2:可视化轨迹
#============================================================================
#定义颜色
cell_pal <- function(cell_vars, pal_fun,...) {
  if (is.numeric(cell_vars)) {
    pal <- pal_fun(100, ...)
    return(pal[cut(cell_vars, breaks = 100)])
  } else {
    categories <- sort(unique(cell_vars))
    pal <- setNames(pal_fun(length(categories), ...), categories)
    return(pal[cell_vars])
  }
}

#----------------------------------------------------------------------------

#设置颜色并可视化。这里分组是celltype。在cell type上可视化轨迹
cell_colors <- cell_pal(sce_slingshot2$celltype, brewer_pal("qual", "Set2"))
plot(reducedDims(sce_slingshot2)$UMAP, col = cell_colors, pch=16, asp = 1, cex = 0.8)
lines(SlingshotDataSet(sce_slingshot2), lwd=2, col='black')

#计算细胞celltype中心坐标，用于标记
celltype_label <- mouse_data@reductions$umap@cell.embeddings%>% 
  as.data.frame() %>%
  cbind(celltype = mouse_data@meta.data$celltype) %>%
  group_by(celltype) %>%
  summarise(UMAP1 = median(UMAP_1),
            UMAP2 = median(UMAP_2))

for (i in 1:8) {
  text(celltype_label$celltype[i], x=celltype_label$UMAP1[i]-1, y=celltype_label$UMAP2[i])
}



#还可以将分组设置为样本
group_colors <- cell_pal(sce_slingshot2$orig.ident, brewer_pal("qual", "Set2"))
plot(reducedDims(sce_slingshot2)$UMAP, col = group_colors, pch=16, asp = 1, cex = 0.8)
lines(SlingshotDataSet(sce_slingshot2), lwd=2, col='black')
#添加legend即可
legend("top",
       pch=15,#形状
       legend=unique(sce$orig.ident),#文字
       bty="n",
       col =unique(group_colors),#颜色
       border="black",
       horiz=T) 


#----------------------------------------------------------------------------

##从前面的图上可以看出，我们的数据有三条轨迹,分别可视化三条轨迹拟时顺序
plot(reducedDims(sce_slingshot2)$UMAP, asp = 1, pch = 16, xlab = "UMAP_1", ylab = "UMAP_2",
     col = hcl.colors(100, alpha = 0.5)[cut(sce_slingshot2$slingPseudotime_1, breaks = 100)])

lines(SlingshotDataSet(sce_slingshot2), linInd = 1, lwd = 2, col = 'black')



plot(reducedDims(sce_slingshot2)$UMAP, asp = 1, pch = 16, xlab = "UMAP_1", ylab = "UMAP_2",
     col = hcl.colors(100, alpha = 0.5)[cut(sce_slingshot2$slingPseudotime_2, breaks = 100)])
lines(SlingshotDataSet(sce_slingshot2), linInd = 2, lwd = 2, col = 'black')



plot(reducedDims(sce_slingshot2)$UMAP, asp = 1, pch = 16, xlab = "UMAP_1", ylab = "UMAP_2",
     col = hcl.colors(100, alpha = 0.5)[cut(sce_slingshot2$slingPseudotime_3, breaks = 100)])
lines(SlingshotDataSet(sce_slingshot2), linInd = 3, lwd = 2, col = 'black')

#----------------------------------------------------------------------------

##拟时密度图，类似于monocle2中的图形，绘制细胞或者样本分组在拟时轨迹的分布
#这里我们以第1条轨迹为示例
SlingshotDataSet(sce_slingshot2)#这里查看有哪些轨迹，轨迹中包含哪些细胞
density1 <- list(a_1 = density(slingPseudotime(sce_slingshot2)[colData(sce_slingshot2)$celltype == "PMN(0)", 1], na.rm = T), #这里的1表示取第一条轨迹
           a_2 = density(slingPseudotime(sce_slingshot2)[colData(sce_slingshot2)$celltype == "PMN(2)", 1], na.rm = T),
           a_3 = density(slingPseudotime(sce_slingshot2)[colData(sce_slingshot2)$celltype == "PMN(5)", 1], na.rm = T),
           a_4 = density(slingPseudotime(sce_slingshot2)[colData(sce_slingshot2)$celltype == "PMN(1)", 1], na.rm = T),
           a_5 = density(slingPseudotime(sce_slingshot2)[colData(sce_slingshot2)$celltype == "PMN(4)", 1], na.rm = T))

#作图范围
xlim <- range(c(density1$a_1$x, density1$a_2$x, density1$a_3$x, density1$a_4$x,density1$a_5$x))
ylim <- range(c(density1$a_1$y, density1$a_2$y, density1$a_3$y, density1$a_4$y, density1$a_5$y))

par(mar=c(6, 6, 6, 6), xpd = TRUE)
plot(xlim, ylim, col = "white", xlab = "Pseudotime", ylab = "")#基本作图
#添加密度图
for(i in 1:5) {
  
  polygon(c(min(density1[[i]]$x),density1[[i]]$x, max(density1[[i]]$x)), c(0, density1[[i]]$y, 0),
          col = alpha(brewer.pal(5, "Set1")[i], alpha = 0.5))#有几个样本颜色就填几
  
}


legend("right",
       inset= -0.2,#legend位于画框右侧正中
       pch=15,#形状
       legend=c("PMN(0)","PMN(2)","PMN(5)","PMN(1)","PMN(4)"),#文字
       bty="n",
       col = alpha(brewer.pal(5, "Set1"), alpha = 0.5),#颜色
       border="black",
       title = "celltype",
       cex = 0.8) 


###也可以看样本的密度图
density1_s <- list(a_1 = density(slingPseudotime(sce_slingshot2)[colData(sce_slingshot2)$orig.ident == "10X_ntph_F", 1], na.rm = T), #这里的1表示取第一条轨迹
                 a_2 = density(slingPseudotime(sce_slingshot2)[colData(sce_slingshot2)$orig.ident == "10X_ntph_M", 1], na.rm = T))

#作图范围
xlim <- range(c(density1_s$a_1$x, density1_s$a_2$x))
ylim <- range(c(density1_s$a_1$y, density1_s$a_2$y))

par(mar=c(6, 6, 6, 6), xpd = TRUE)
plot(xlim, ylim, col = "white", xlab = "", ylab = "")#基本作图
#添加密度图
polygon(c(min(density1_s[[1]]$x),density1_s[[1]]$x, max(density1_s[[1]]$x)), c(0, density1_s[[1]]$y, 0),
        col = alpha(brewer.pal(7, "Set1")[6], alpha = 0.5))#有几个样本颜色就填几
polygon(c(min(density1_s[[2]]$x),density1_s[[2]]$x, max(density1_s[[2]]$x)), c(0, density1_s[[2]]$y, 0),
        col = alpha(brewer.pal(7, "Set1")[7], alpha = 0.5))#有几个样本颜色就填几

legend("right",
       inset= -0.3,#legend位于画框右侧正中
       pch=15,#形状
       legend=c("10X_ntph_F","10X_ntph_M"),#文字
       bty="n",
       col = brewer.pal(8, "Set1")[7:8],#颜色
       border="black",
       title = "group",
       cex = 0.8) 
#做一下检验
ks.test(slingPseudotime(sce_slingshot2)[colData(sce_slingshot2)$orig.ident == "10X_ntph_F", 1], na.rm = T,
        slingPseudotime(sce_slingshot2)[colData(sce_slingshot2)$orig.ident == "10X_ntph_M", 1], na.rm = T)

# Asymptotic two-sample Kolmogorov-Smirnov test
# 
# data:  slingPseudotime(sce_slingshot2)[colData(sce_slingshot2)$orig.ident == "10X_ntph_F", 1] and slingPseudotime(sce_slingshot2)[colData(sce_slingshot2)$orig.ident == "10X_ntph_M", 1]
# D = 0.05001, p-value = 0.009179
# alternative hypothesis: two-sided

####其他轨迹的可视化参照上面的代码


#----------------------------------------------------------------------------
#当然了，slingshot结果可以与最先的单细胞seurat对象联动
#这里我们将三个轨迹的pseudotime添加到单细胞对象中（Metadata）
pseudotime = slingPseudotime(sce_slingshot2)%>% as.data.frame() 
Lineages = colnames(pseudotime)

for(i in 1:3){
  pseudotime_sub <- pseudotime[,i]
  mouse_data <- AddMetaData(object = mouse_data,
                   metadata = pseudotime_sub,
                   col.name = Lineages[i])
}

#这样我们就可以使用ggplot做密度图了，可调整性也就变宽了
#定义一个函数，作图更加方便
pseudotime_density <- function(seurat_obj,#已经添加了轨迹pseudotime
                               Lineage,#轨迹
                               cluster_label,#分群的列名，例如我注释的celltype列名是celltype，也可以是sample或者分组
                               color){
  df <- data.frame(seurat_obj[[cluster_label]], seurat_obj[[Lineage]]) 
  colnames(df) <- c("celltype", "Lineage")
  na.omit(df) -> df
  p <- ggplot(df, aes(x=Lineage, fill=celltype)) +
    geom_density(alpha=0.5) + 
    theme_bw()+
    scale_fill_manual(values = color)
  print(p)
  
}


library(dittoSeq)
p1 <- pseudotime_density(mouse_data, Lineage="Lineage1", cluster_label = "celltype", color = dittoColors())+
  theme(axis.title.x  = element_blank())
p2 <- pseudotime_density(mouse_data, Lineage="Lineage1", cluster_label = "orig.ident", color = c("#DC050C","#8DD3C7"))

#拼图
library(patchwork)
p1+p2+plot_layout(ncol = 1,heights=c(1,1),guides = 'collect')


#----------------------------------------------------------------------------
#基因在不同轨迹随拟时表达变化
slingsce<-SlingshotDataSet(sce_slingshot2)
pseudotimeED <- slingPseudotime(slingsce, na = FALSE)
cellWeightsED <- slingCurveWeights(slingsce)
counts<-sce_slingshot2@assays@data@listData$counts
#这里分析我纳入的是虽有的基因
sce_slinghot <- fitGAM(counts = counts, pseudotime = pseudotimeED, cellWeights = cellWeightsED, nknots = 5, verbose = T)
mean(rowData(sce_slinghot)$tradeSeq$converged)
rowData(sce_slinghot)$assocRes <- associationTest(sce_slinghot, lineages = TRUE, l2fc = log2(2))

assocRes <- rowData(sce_slinghot)$assocRes

#作图
gene_dynamic <- list()
genes_plot <- c("S100a8","Anxa1","Ly6g","S100a9")
for(i in 1:length(genes_plot)){
  p = plotSmoothers(sce_slinghot, assays(sce_slinghot)$counts,
                    gene =genes_plot[i], alpha = 0.6, border = T, lwd = 2)+
    ggtitle(genes_plot[i])
  gene_dynamic[[i]] <- p
}

Seurat::CombinePlots(gene_dynamic, ncol = 2)



#============================================================================
#                            step3:拟时基因热图分析
#============================================================================
#前面我们依据推断了轨迹，并进行了一些简单的可视化，那么后续其实最主要的就是关注
#随着拟时轨迹的基因变化。我们可以借助tradeSeq包进行分析。

#这里我们示例分析一下轨迹1,将轨迹1的拟时添加到Seurat对象
sce_slingshot2$sling_pseudotime = sce_slingshot2[[paste0("slingPseudotime_1")]]
mouse_data$sling_pseudotime = sce_slingshot2$sling_pseudotime

#仅分析在轨迹拟时中的细胞，去除NA
sce_slingshot2_l1 = sce_slingshot2[,!is.na(sce_slingshot2$sling_pseudotime)]
seur = mouse_data[,!is.na(mouse_data$sling_pseudotime)]

#这里分析比较慢，会花费数小时时间。
sce_slingshot2_l1 <- fitGAM(counts(sce_slingshot2_l1), 
                            cellWeights = rep(1, ncol(sce_slingshot2_l1)), 
                            pseudotime = sce_slingshot2_l1$sling_pseudotime)

ATres <- associationTest(sce_slingshot2_l1)
association_test_tab = as_tibble(cbind(gene = rownames(ATres), ATres))




#基因随拟时的分析完成后，我们需要利用Seurat对象和上面的分析结果
#构建拟时热图matrix，一步一步做很复杂，这里我们直接提供一个函数，用来获取matrix
#至于分散的步骤可自行查看函数

slingshot_for_plotMatrix <- function(seurat_obj,#添加了拟时并去除NA的seurat对象
                                     n_bins,#拟时您需要分割的区间，将相似的拟时区间合并，这类似于我们monocle3中的方式
                                     min_exp)#需要过滤的基因（这里是表达scale后的数值,选择>0的数值)
                                     {
  
  #提取metadata，并按照拟时先后排序
  seurat_meta = seurat_obj@meta.data
  seurat_meta = as_tibble(cbind(cell.id = as.character(rownames(seurat_meta)), seurat_meta))
  seurat_meta = seurat_meta[order(seurat_meta$sling_pseudotime),]
  
  #排序好的cell id
  pl_cells = as.character(seurat_meta$cell.id)
  
  #提取表达矩阵,并将cell id的exp排序与前面排序好的cell id一致
  exp = seurat_obj@assays$RNA@data
  exp = exp[,colnames(exp) %in% pl_cells]
  expr_mat = exp[,order(match(colnames(exp), pl_cells))]
  
  expr_mat = as.matrix(expr_mat[rownames(expr_mat) %in% association_test_tab$gene,])
  
  clust_expr_mat = matrix(nrow = nrow(expr_mat), 
                          ncol = n_bins, dimnames = list(rownames(expr_mat), 1:n_bins))
  
  max_pseudotime = max(seurat_meta$sling_pseudotime)
  pseudotime_bin_size = max_pseudotime/n_bins
  
  pseudotime_cluster_stat = NULL
  seurat_obj$pseudotime_bin = NA_integer_
  
  
  for (i in 1 : n_bins){
    
    bin_cells = seurat_meta$cell.id[(seurat_meta$sling_pseudotime > (i-1)*pseudotime_bin_size & 
                                       seurat_meta$sling_pseudotime <= i*pseudotime_bin_size)]

    
    seurat_obj$pseudotime_bin[colnames(seurat_obj) %in% bin_cells] = i

    #计算基因平均表达量
    if (length(bin_cells)>10){
      m2 = expr_mat[,colnames(expr_mat) %in% bin_cells]
      clust_expr_mat[,i] = apply(m2, 1, mean, na.rm = TRUE)
    }

  }
  
  #数据缩放一下，为了更好的展现热图，并删除低表达基因
  mm1 = clust_expr_mat - apply(clust_expr_mat, 1, mean, na.rm = TRUE)
  mm2 = mm1[apply(abs(mm1),1, max, na.rm = TRUE)>min_exp,]
  
  return(mm2)
  
 }


#一键获取拟时热图矩阵
mm = slingshot_for_plotMatrix(seurat_obj = seur, n_bins = 20, min_exp = 0.2)

#pheatmap作图

max_range = max(range(is.finite(mm)))
lim = c(-max_range, max_range)

library(pheatmap)
heatmap1 = pheatmap(mm, show_rownames=F, cluster_rows = TRUE,
                    cluster_cols = FALSE, show_colnames = FALSE, 
                    clustering_distance_rows = "euclidean",
                    clustering_method = "ward.D2",
                    treeheight_row = 50,
                    cutree_rows = 5, #这里聚类module数自行选择
                    color = colorRampPalette(c("blue", "white", "red"))(250),
                    breaks = seq(lim[1]/4, lim[2]/4, length.out = 251),
                    border_color = NA)

#提取上面的热图聚类信息，提取module基因，并重新作图
tree_module = cutree(heatmap1$tree_row, k=5)
tree_module = tibble(gene = names(tree_module), module = as.character(tree_module))
tree_module = tree_module[heatmap1$tree_row$order,]
#这里得到的tree_module后续可进行富集分析

#后续热图的修饰和GO富集添加等参考monocle2





