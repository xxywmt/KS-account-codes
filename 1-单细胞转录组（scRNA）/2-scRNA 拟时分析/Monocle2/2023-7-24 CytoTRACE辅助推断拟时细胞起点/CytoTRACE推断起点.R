
setwd('D:/KS项目/公众号文章/CytoTRACE包推断拟时起点辅助')
#CytoTRACE包
#官网：https://cytotrace.stanford.edu/
#包下载地址：https://cytotrace.stanford.edu/CytoTRACE_0.3.3.tar.gz

#安装包
#包的安装需下载安装包、本地安装即可


#安装error
# ERROR: dependencies 'HiClimR', 'ccaPP', 'nnls' are not available for package 'CytoTRACE'
# * removing 'C:/Users/tq199/AppData/Local/R/win-library/4.2/CytoTRACE'
# Warning in install.packages :

#install.packages() 安装这个几个包
library(CytoTRACE)

# No non-system installation of Python could be found.
# Would you like to download and install Miniconda?
#   Miniconda is an open source environment management system for Python.
# See https://docs.conda.io/en/latest/miniconda.html for more details.

#因为CytoTRACE依赖两个python包scanoramaCT和numpy，所以R安装，library的时候，会有上面的提醒。
#安装conda什么的。windsows下设置python环境什么的太复杂，为了一个包折腾不值得，所以选择no。
#那么结果是这个包 多数据集分析的功能不能使用，不过没关系，一般我们也都是但数据集。


install.packages("reticulate")
library(reticulate)
conda_create("cytoTRACE",python_version = '3.7')
use_condaenv("cytoTRACE")
conda_install("cytoTRACE", "numpy")
conda_install("cytoTRACE", "scanoramaCT")

#================================================================================
#1、CytoTRACE分析推断细胞分化起点
#================================================================================
#CytoTRACE分析很简单，输入用单细胞count矩阵，数据就用之前我们用过的mouse_data
mouse_data <- readRDS("D:/KS项目/公众号文章/monocle3拟时分析/mouse_data.rds")
exp1 <- as.matrix(mouse_data@assays$RNA@counts)
exp1 <- exp1[apply(exp1 > 0,1,sum) >= 5,]#筛选一下，表达量太低的也没什么意义，也是缩小数据
#分析很简单，CytoTRACE函数一句话,CytoTRACE函数可多线程
#如果你的数据比较大，那么分析很慢，建议开多线程
results <- CytoTRACE(exp1,ncores = 1)

#meta数据,用于可视化
phenot <- mouse_data$celltype
phenot <- as.character(phenot)
names(phenot) <- rownames(mouse_data@meta.data)
emb <- mouse_data@reductions[["umap"]]@cell.embeddings
#plotCytoTRACE函数可视化结果，outputDir设置为当然文件夹，可视化结果就会保存在相应文件夹
plotCytoTRACE(results, phenotype = phenot, emb = emb, outputDir = './')
plotCytoGenes(results, numOfGenes = 30, outputDir = './')#可视化基因

#它也会返回一个每个细胞评分的data，我们可以将这个数据读入作图
cyto <- read.table("CytoTRACE_plot_table.txt");head(cyto)
cutoff <- quantile(cyto$CytoTRACE, 0.75)
cyto$diff <- "low"
cyto[cyto$CytoTRACE > cutoff, ]$diff <- "high"
ggplot(cyto, aes(Component1, Component2, color = diff)) +
  geom_point(size = 1.5, alpha = 1.0)


#=================================================================================
#2、CytoTRACE分析结合monocle轨迹
#================================================================================

#很多时候，我们是已经做完了monocle2分析，然后想要判断起点，我们也可以直接在monocle对象是操作
#我们读入之后利用mouse-data构建的monocle对象
mouse_monocle <- readRDS("D:/KS项目/公众号文章/monocle2拟时结果个性化作图/mouse_monocle.rds")
p1=plot_cell_trajectory(mouse_monocle,color_by='Pseudotime')
p2=plot_cell_trajectory(mouse_monocle,color_by='celltype')
p1+p2

#本质和前面是一样的，只不过转移到monocle对象上了而已
#分析结果还是用上面的，应为一样，meta用monocle的
monocle_meta <- data.frame(t(mouse_monocle@reducedDimS), 
                         mouse_monocle$Pseudotime, 
                         mouse_monocle$State, 
                         mouse_monocle$celltype)
colnames(monocle_meta) <- c("C1", "C2", "Pseudotime", "State", "celltype")

phenot1 <- monocle_meta$celltype
phenot1 <- as.character(phenot1)
names(phenot1) <- rownames(monocle_meta)
emb_monocle <- monocle_meta[,1:2]

####作图，新建一个monocle文件夹
plotCytoTRACE(results, phenotype = phenot, emb = emb_monocle, outputDir = './monocle/')
#这样结果就显示在拟时轨迹上了


#=================================================================================
#3、验证效果、monocle分析整合函数
#================================================================================
#提取亚群
load("D:/KS项目/公众号文章/CytoTRACE包推断拟时起点辅助/sce.RData")
sce_sub <- sce1[,sce1$cluster %in% c("YSMP","GMP","Myeloblast","Monocyte")]
#直接用CytoTRACE分析看一下这几个细胞它推断的起点
sce_subExp <- as.matrix(sce_sub@assays$RNA@counts)
results <- CytoTRACE(sce_subExp,ncores = 1)
sce_subphenot <- sce_sub$cluster
sce_subphenot <- as.character(sce_subphenot)
names(sce_subphenot) <- rownames(sce_sub@meta.data)
sce_subemb <- sce_sub@reductions[["umap"]]@cell.embeddings
#plotCytoTRACE函数可视化结果，outputDir设置为当然文件夹，可视化结果就会保存在相应文件夹
plotCytoTRACE(results, phenotype = sce_subphenot, emb = sce_subemb, outputDir = './test/')


#可以看到，和原文是一样的轨迹，
#到这里如果结束，那么这个内容就没有得到升华，提取这几群细胞用monocle构建轨迹
#我们也跑一下monocle构建轨迹，这里我们使用一个包装函数
library(Seurat)
library(monocle)

run_monocle2 <- function(
    inputobj,
    assay,
    slot
){
  
  requireNamespace("Seurat")
  data <- GetAssayData(inputobj, assay = assay, slot = slot)
  data <- data[rowSums(as.matrix(data)) != 0,]
  pd <- new("AnnotatedDataFrame", data = inputobj@meta.data)
  fData <- data.frame(gene_short_name = row.names(data), row.names = row.names(data))
  fd <- new("AnnotatedDataFrame", data = fData)
  monocds <- newCellDataSet(data,
                            phenoData = pd, 
                            featureData = fd,
                            expressionFamily=negbinomial.size())
  
  monocds <- estimateSizeFactors(monocds)
  monocds <- estimateDispersions(monocds)
  
  
  monocds <- detectGenes(monocds, min_expr = 0.1)
  
  print(head(fData(monocds)))
  expressed_genes <- row.names(subset(fData(monocds), num_cells_expressed >= 50)) # nolint
  monocds <- monocds[expressed_genes, ]
  
  disp_table <- dispersionTable(monocds)
  unsup_clustering_genes <- subset(
    disp_table, mean_expression >= 0.05 &
      dispersion_empirical >= 2 * dispersion_fit
  ) #
  monocds <- setOrderingFilter(monocds, unsup_clustering_genes$gene_id)
  
  monocds <- reduceDimension(
    monocds,
    max_components = 2,
    method = "DDRTree"
  )
  monocds <- orderCells(monocds)
  return(monocds)
  
  
}


cds = run_monocle2(sce_sub, assay = 'RNA', slot = 'counts')
cds = orderCells(cds, reverse = T)
plot_cell_trajectory(cds, color_by = 'cluster')
plot_cell_trajectory(cds, color_by = 'Pseudotime')


#查看在分叉处的差异基因
BEAM_res <- BEAM(cds, branch_point = 1, cores = 2)
BEAM_res <- BEAM_res[order(BEAM_res$qval),]
BEAM_res <- BEAM_res[,c("gene_short_name", "pval", "qval")]
plot_genes_branched_heatmap(cds[row.names(subset(BEAM_res, qval < 1e-20)),],
                            branch_point = 1,
                            num_clusters = 4,
                            cores = 1,
                            use_gene_short_name = T,
                            show_rownames = T)








