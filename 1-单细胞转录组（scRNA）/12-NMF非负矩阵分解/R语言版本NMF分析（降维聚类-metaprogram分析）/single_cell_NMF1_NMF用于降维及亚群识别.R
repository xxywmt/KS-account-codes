

setwd('./data_analysis/Gene_NMF/')


#简介：NMF(Non-negative matrix factorization)
#非负矩阵分解（NMF）是一种无监督学习技术，已在信号处理、人脸识别和文本挖掘等多个领域成功应用。
#NMF 在生物信息学中的最新应用表明，它能够从诸如基因表达微阵列这样的高维数据中提取有意义的信息。
#NMF 方法的实现有很多包，这里我们先介绍NMF这个R包，python版的是cNMF



#NMF是一种无监督学习技术，能够在高维数据提取有意义的信息。我们单细胞测序数据就是高维数据。应用NMF对于解析单细胞数据很有作用
#NMF的方法并不是针对于单细胞开发的，请记住这个，他是一种数据分析技术，所以没有什么说法是NMF只适用于肿瘤，对于非肿瘤
#单细胞的数据，NMF同样适用。常见的应用有：
#1、鉴定细胞类型（大群的分类seurat默认方式和NMF相似，所以没必要费那么多时间），亚群鉴定还是很好的
#2、识别特有的基因表达模式（MEP），这也是大多数文章中所应用展示的。
#至于其他的，其实都是对结果的解析，基于NMF结果的拓展。


#NMF了解的都知道，它的原理是对矩阵的分解，即将一个原始的矩阵分解为两个矩阵的乘积，他们的关系是约等
#那么为了得到最佳的分解效果，就需要迭代分析，这也是nmf参数k值，需要确定最佳k值。对于单细胞数据矩阵，
#分解为：基因集：基因（基矩阵）*基因集：细胞（系数矩阵），从而能够将基因集与基因的表达模式或细胞类型对应起来。
#基矩阵中的值揭示了基因在不同生物学特征（基因集）中的角色，而系数矩阵中的值揭示了细胞在这些特征（基因集）上的活性。


#安装R包
install.packages('NMF')
library(NMF)
library(Seurat)
library(harmony)
library(tidydr)
library(ggplot2)


#-----------------------------------------------------------------------------------

#         NMF单细胞转录组应用1：降维聚类（亚群分析）

#-----------------------------------------------------------------------------------
#首先NMF运行比较慢，其次，经过有些人的比对，seurat默认的降维PCA与nmf的降维在分群上效果差不多
#其实我们之前在geneNMF包上也有验证，大群的分类基本上没有什么差别，效果都尚可。
#如果说仅仅是利用nmf降维，个人认为必要性不大。但是nmf分解出来的一些marker基因，一般是很有生物学意义的基因，
#对于亚群feature提取，亚群注释有很好的效果。
#我们这里演示以下亚群降维，对上皮细胞细分

#分析前先提取细胞
Epi_cells <- uterus[,Idents(uterus) %in% c("Unciliated epithelial cells","Ciliated epithelial cells")]
Epi_cells <- subset(Epi_cells, orig.ident=='EEC')
DefaultAssay(Epi_cells) <- 'RNA'

#对数据进行标准化和缩放，ScaleData的时候ScaleData
Epi_cells <- NormalizeData(Epi_cells, normalization.method = "LogNormalize", scale.factor = 1e4) 
Epi_cells <- FindVariableFeatures(Epi_cells, selection.method = 'vst', nfeatures = 6000)
Epi_cells <- ScaleData(Epi_cells,rownames(Epi_cells),do.center = F) 

#提取矩阵，适用scale.data，我们可以对矩阵进行过滤，过滤掉一些表达量为0的基因
vm <- Epi_cells@assays$RNA@scale.data
vm <- vm[rowSums(vm[, -1]) > 0, ]
vm <- vm[!rowSums(is.na(vm)), ]
vm <- vm[, !colSums(is.na(vm))]

#run NMF
#NMF分析适用nmf一个函数，这一步骤很费时间
nmfAlgorithm()
#关于参数的选择：
#method：算法的选择（个人理解及网上资料总结，有不对的地方请之处）
###brunet：这是NMF默认的算法，适用于聚类，例如基因表达模式聚类亚群识别，稳定性较好。
###Lee：这种算法适用于大部分数据和场景，但可能不适合非常稀疏的数据。
###nsNMF：适用于稀疏矩阵，且希望分解结果保留更多的稀疏性时可以考虑。
###snmf/r：速度快，适合处理大规模数据，适用于稀疏数据和需要考虑数据分布的场景；


#rank：比较关键的一个参数，分解的基数量，通常需要提供一个向量，也就是不同的rank值，用于迭代分解，寻找最优值
#seed：随机种子，确定seed从而保证结果的可重复性，一般推荐使用’nndsvd‘，为啥呢：它非常适合初始化具有稀疏因子的NMF算法。
#nrun：跑N次选最佳结果，若rank传入的是一个值，则默认只跑一次；若rank传入的是一个向量， 则向量中每个rank值对应的都要跑30次(默认)；若seed='nndsvd'默认次数就好，若seed=任意数值，则推荐使用100～200次运行选最优值。
res <- nmf(vm, rank = 4:12, method = "snmf/r", seed = 'nndsvd', nrun=30) 

# function: Determine the best rank
optimal.rank <- function(nmf){
  coph <- nmf$measures$cophenetic
  coph_diff <- NULL
  for (i in 2:length(coph)){
    coph_diff <- c(coph_diff, coph[i-1]-coph[i])
  }
  k.best <- which.max(coph_diff)+1
  return(k.best)
}

br <- optimal.rank(res)


#rank值得选择
plot(res)

#怎么选择最佳的rank，有很多说法，最简单，也是官方建议的办法是看cophenetic
#假设你设置了多个rank，那么在rank与cophenetic关系折线图中，cophenetic剧烈变化拐点
#之前的那个rankz值就是最佳的rank
#由于数据的问题，我们这里选择4用来演示

res_se <- nmf(vm, rank = 4,nrun = 30, method = "snmf/r", seed = 'nndsvd')

# coefmap(res_se)
# basismap(res_se)
# consensusmap(res_se)



# 提取W和H矩阵
# W <- basis(res_se)  # 基因
# H <- coef(res_se)   # 细胞


#Feature Selection in NMF Models
#提取每个因子所对应的特征基因，这些基因是有意义的
fs <- extractFeatures(res_se,50L)#选择top50
fs <- lapply(fs,function(x)rownames(res_se)[x])
fs <- do.call("rbind",fs)
rownames(fs) <- paste0("cluster",1:4)
# write.csv(t(fs), "Epi_nmf_topGene.csv")
#这里得到的每个因子其实就是分类cluster，既然提取到了top基因
#我认为可以做一些富集分析，有利于对亚群的定义，或者发现功能

library(tidyr)
library(clusterProfiler)
cluster_gene <-gather(as.data.frame(t(fs)), cluster, gene, 1:nrow(fs))

Gene_ID <- bitr(cluster_gene$gene, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")#构建文件并分析
data  <- merge(Gene_ID,cluster_gene,by.x='SYMBOL',by.y='gene')
data_GO <- compareCluster(
  ENTREZID~cluster, 
  data=data, 
  fun="enrichGO", 
  OrgDb="org.Hs.eg.db",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

#出去冗杂terms
cluster_GO <- simplify(data_GO, cutoff=0.7, by="p.adjust", select_fun=min)
dotplot(cluster_GO, showCategory=5,font.size = 8)
cluster_GO_res <- data_GO_sim@compareClusterResult
#我这里的演示数据没有意义

#--------------------------------------------------------------------------------
#取交集
cell1 <- colnames(Epi_cells)
cell2 <- colnames(coef(res_se))
cells <- intersect(cell1,cell2)
Epi_cells <- Epi_cells[,cells]

#降维聚类
#reductions添加一个降维信息nmf
Epi_cells <- RunPCA(Epi_cells,verbose = F)
Epi_cells@reductions$nmf <- Epi_cells@reductions$pca
Epi_cells@reductions$nmf@cell.embeddings <- t(coef(res_se)[,cells])
Epi_cells@reductions$nmf@feature.loadings <- basis(res_se)

Epi_cells <- RunUMAP(Epi_cells, reduction = 'nmf', dims = 1:4) %>% 
  FindNeighbors(reduction = 'nmf', dims = 1:4) %>% FindClusters()

#基于NMF的分类
Epi_cells$cluster <- apply(NMF::coefficients(res_se)[1:4,],2,which.max)
DimPlot(Epi_cells,group.by="cluster",label=T)+ggtitle("NMF cluster")


#--------------------------------------------------------------------------------
#这里我们可以做个对比，直接用PCA seurat默认的方式降维，看看效果
# Epi_test <- Epi_cells
# Epi_test <- RunPCA(Epi_test,verbose = F)
# Seurat::ElbowPlot(Epi_test)
# Epi_test <- RunUMAP(Epi_test, reduction = 'pca', dims = 1:5) %>% 
#   FindNeighbors(reduction = 'pca', dims = 1:5) %>% FindClusters()
# DimPlot(Epi_cells,label=T)+ggtitle("PCA cluster")
#以此数据为例，NMF在亚群分类中很有优势
#--------------------------------------------------------------------------------

#nmf因子
tmp <- data.frame(t(coef(res_se)), check.names = F)
colnames(tmp) <- paste0("factor", 1:4)
Epi_cells <- AddMetaData(Epi_cells,metadata = tmp)
FeaturePlot(Epi_cells, features = paste0("factor", 1:4), ncol = 2)


#Create a DimReduc object
Epi_cells[['nmf']] <- CreateDimReducObject(
  embeddings = Embeddings(Epi_cells[['nmf']]),
  loadings = Loadings(Epi_cells[['nmf']], projected = FALSE),
  projected = Loadings(Epi_cells[['nmf']], projected = TRUE),
  assay = DefaultAssay(Epi_cells[['nmf']]),
  stdev = Stdev(Epi_cells[['nmf']]),
  key = Key(Epi_cells[['nmf']]),
  global = TRUE,
  misc = Misc(object = Epi_cells[['nmf']]))

#接下来就是自行定义群及其他分析了，和普通scRNA一样，不再赘述
#这里需要提醒的一个问题是，NMF在大群分类上，相比于seurat默认方法优势并不明显
#此外，会耗费巨大的时间，所以没必要一开在大群分类上使用
#亚群分析可以


#--------------------------------------------------------------------------------
#我们还可以使用热图展示top50 因子基因的表达热图，这里使用我们自写的函数
#可以看出，基本上top50 因子基因就是每个cluster的marker基因
library(Seurat)
library(ComplexHeatmap)
library(dplyr)
library(circlize)
library(rlang)
library(grDevices)
source('./ks_single_gene_heatmap.R')
Epi_cells$cluster <- as.character(Epi_cells$cluster)

#heatmap
pdf('./nmf_heat1.pdf', height = 8,width = 8)
ks_single_gene_heatmap(object=Epi_cells,assay = 'RNA',
                       genes = cluster_gene$gene, 
                       bar = c("cluster"),
                       show_rownames = F,
                       heat_cols = colorRampPalette(c('#FFF7F3', '#FDE0DD', '#FCC5C0', '#FA9FB5', '#F768A1',
                                                      '#DD3497', '#AE017E', '#7A0177', '#49006A'))(100),
                       rownames_anno = c("NME2","GLIS3","DNAI1","PTPRC",
                                         "GABARAP","PARD3","CDHR3","SRGN",
                                         "PRDX2","MECOM","CFAP299","FYN",
                                         "HINT1","CFAP157","CCL5"))
dev.off()


#标注富集结果
text2 = list("1"=c("labyrinthine layer morphogenesis",
                   "neural tube closure",
                   "epithelial tube morphogenesis"),
             "2" =c("positive regulation of cell adhesion",
                    "Cell adhesion molecules",
                    "Inflammatory response pathway"),
             "3"=c("Signaling by MET",
                   "PI3K-Akt signaling pathway"),
             "4"=c("cellular response to abiotic stimulus",
                   "cellular response to environmental stimulus"))

pdf('./nmf_heat2.pdf', height = 8,width = 12)
ks_single_gene_heatmap(object=Epi_cells,assay = 'RNA',
                       genes = cluster_gene$gene, bar = c("cluster"),
                       show_rownames = F,
                       rownames_anno = c("NME2","GLIS3","DNAI1","PTPRC",
                                         "GABARAP","PARD3","CDHR3","SRGN",
                                         "PRDX2","MECOM","CFAP299","FYN",
                                         "HINT1","CFAP157","CCL5"),
                       heat_cols = colorRampPalette(c('#FFF7F3', '#FDE0DD', '#FCC5C0', '#FA9FB5', '#F768A1',
                                                      '#DD3497', '#AE017E', '#7A0177', '#49006A'))(100),
                       anno_enrich=T,cluster_gene_length=c(50,50,50,50),
                       enrich_terms = text2,cluster_order = c("1","2","3","4"))

dev.off()


