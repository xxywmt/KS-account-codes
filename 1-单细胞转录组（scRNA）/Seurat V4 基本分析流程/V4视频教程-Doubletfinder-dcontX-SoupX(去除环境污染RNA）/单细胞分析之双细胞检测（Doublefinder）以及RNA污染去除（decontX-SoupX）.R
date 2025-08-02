
#单细胞转录组双细胞预测方法
#基于R语言：  DoubletFinder、DoubletDecon
#基于Python： scrublet、DoubletDetection



#=================================================================================
#                  DoubletFinder：去除双细胞
#=================================================================================

#DoubletFinder github:
https://github.com/chris-mcginnis-ucsf/DoubletFinder


#DoubletFinder参数；
#seurat obj：一定是已经跑完整个标准流程的sce boj(i.e., after NormalizeData, FindVariableGenes, ScaleData, RunPCA, and RunTSNE have all been run)
#PCs:显著的主成分PC数量，是一个范围，类似于seurat降维，例如1：10
#pN：人为生成重复样本的数量，以合并的真实-人工数据的比例表示。默认设置为25%，根据观察，很大程度上DoubletFinder与pN无关。
#pK：定义了用于计算pANN的PC邻域大小，以合并的真实-人工数据的比例表示。没有设置默认值，因为pK应根据每个scRNA-seq数据集进行调整。
#nExp：定义了用于进行最终重复/单个细胞预测的pANN阈值。这个值可以通过对细胞在10X/Drop-Seq设备中的加载密度进行估计，并根据估计的同类型重复细胞比例进行调整得到最佳值。


#DoubletFinder使用注意事项
#1-不要在integrated的数据上使用，例如你有多个样本，包含了对照组、实验组等等，并且对这些样本进行了合并，跑完了流程
# 不能直接使用DoubletFinder，这样结果不准。那么完成了整合，可以将整合的数据按照样本split，单个跑DoubletFinder，是可以的！
#2-确保之前的质控有效，也就是常规哪些质控是合理的！比如对UMI、线粒体基因比例的质控
#3-DoubletFinder对于转录组状态不同的细胞（也可以说不同的celltype）形成的双体敏感。而对于相似的细胞形成的
#双体不敏感。所以这也造成了它的缺陷，很有可能高估双细胞比例。



setwd("D:\\KS项目\\公众号文章\\单细胞ATAC-signac分析教程")
library(Seurat)

dirs = list.files('./',pattern='[scRNA]$')
seurat_object = lapply(dirs,function(dirs){ CreateSeuratObject(counts = Read10X(dirs), 
                     project = dirs,min.cells = 3, min.features = 200)})

#qc
for (i in seq_along(seurat_object)) {
  
  seurat_object[[i]][["percent.mt"]] <- PercentageFeatureSet(seurat_object[[i]], pattern = "^MT-")
  seurat_object[[i]][["percent.rp"]] <- PercentageFeatureSet(seurat_object[[i]],pattern = "^RP[SL]")
  
  seurat_object[[i]] <- subset(seurat_object[[i]], 
                          subset = nCount_RNA > 1000 & 
                            nFeature_RNA < 6000 & 
                            percent.mt < 20 & percent.rp < 40)
  
}

names(seurat_object) <- c("AA","HC","SD")

# merge_obj <- merge(seurat_object[[1]], y = c(seurat_object[[2]],seurat_object[[3]]),add.cell.ids = c("AA","HC","SD"))
# VlnPlot(merge_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.rp"),ncol = 2, group.by = "orig.ident", pt.size=0.1)

#单个样本分析，一个一个跑降维-----------------------------------------------------------------------

for (i in seq_along(seurat_object)) {
  
  seurat_object[[i]] <- NormalizeData(seurat_object[[i]]) %>% FindVariableFeatures(., nfeatures = 4000)%>% 
    ScaleData(., vars.to.regress = c("percent.mt", "percent.rp"), verbose = FALSE)
}

#run PCA
for (i in seq_along(seurat_object)) {
  
  seurat_object[[i]] <- RunPCA(seurat_object[[i]], npcs = 50, verbose = FALSE)
}

# Seurat::ElbowPlot(seurat_object[[1]], ndims = 50)


#cluster
for (i in seq_along(seurat_object)) {
  
  seurat_object[[i]] <- RunUMAP(seurat_object[[i]], reduction = 'pca', dims = 1:20)%>% 
    FindNeighbors(., reduction = 'pca', dims = 1:20)%>% 
    FindClusters(., resolution = 0.4) 
}

# library(clustree)



# DimPlot(seurat_object[[1]], label = T)
# DimPlot(seurat_object[[2]], label = T)
# DimPlot(seurat_object[[3]], label = T)


#多样本整合分析，合并跑-----------------------------------------------------------------------

Merge_obj <- merge(seurat_object[[1]], y = c(seurat_object[[2]],seurat_object[[3]]), 
                   add.cell.ids =c("AA","HC","SD")) #合并一个组的数据

Merge_obj <- NormalizeData(Merge_obj, normalization.method = "LogNormalize") %>% 
  FindVariableFeatures(., selection.method = "vst", nfeatures = 3000)
Merge_obj <- ScaleData(Merge_obj, vars.to.regress = c("percent.mt", "percent.rp"), verbose = T)
Merge_obj <- RunPCA(Merge_obj, npcs = 50, verbose = FALSE)

Seurat::ElbowPlot(Merge_obj, ndims = 50)

#去批次
library(harmony)
Merge_obj <- RunHarmony(Merge_obj, "orig.ident")
Merge_obj <- RunUMAP(Merge_obj,  dims = 1:20, reduction = "harmony")
Merge_obj <- FindNeighbors(Merge_obj, reduction = "harmony",dims = 1:20) 
Merge_obj  <- FindClusters(object = Merge_obj , resolution = seq(from = 0.1, to = 1.0,  by = 0.1))


library(clustree)
clustree(Merge_obj)


Idents(Merge_obj) <- "RNA_snn_res.0.3"
Merge_obj$seurat_clusters <- Merge_obj@active.ident
DimPlot(Merge_obj,label = T, pt.size = 0.4)
# DimPlot(Merge_obj,label = T,split.by = "orig.ident",ncol = 2, pt.size = 0.4)
save(Merge_obj, file = 'Merge_obj.RData')


#单个分开，用来做DoubletFinder
sce_list <- SplitObject(Merge_obj, split.by = "orig.ident")



#run DoubletFinder-----------------------------------------------------------------------

#之前的卸载了，咱们用最新的测试
# remotes::install_github('chris-mcginnis-ucsf/DoubletFinder')
# library(DoubletFinder)
# remotes::install_github('lzmcboy/DoubletFinder_204_fix')
# library(DoubletFinder)


#https://kb.10xgenomics.com/hc/en-us/articles/360059124751-Why-is-the-multiplet-rate-different-for-the-Next-GEM-Single-Cell-3-LT-v3-1-assay-compared-to-other-single-cell-applications



#函数
ks_detectDoublet <- function(obj, #seurat obj
                             dims, #Pc数目
                             estDubRate, #期望双细胞率，该值最好通过细胞在10X/Drop-Seq装置上的负载密度来估计
                             ncores=1,#线程数
                             SCTransform,#True or False
                             Homotypic=F,#是否需要优化同源双细胞
                             annotation){ #听说最好是celltype
  #use DoubletFinder packages
  require(DoubletFinder)#2.0.4
  
  #select pK
  sweep.res.list <- paramSweep(obj, PCs=dims, sct=SCTransform, num.cores=ncores)
  sweep.stats <- summarizeSweep(sweep.res.list, GT=FALSE)
  bcmvn <- find.pK(sweep.stats)
  pK <- bcmvn$pK[which.max(bcmvn$BCmetric)] %>% as.character() %>% as.numeric()
  message(sprintf("Using pK = %s...", pK))
  
  
  #Doublet Proportion Estimate
  if(Homotypic==F){
    
    nExp_poi <- round(estDubRate * length(Cells(obj)))
    
  }else{
    
    homotypic.prop <- modelHomotypic(obj@meta.data[,annotation])
    nExp_poi <- round(estDubRate * length(Cells(obj)))
    nExp_poi  <- round(nExp_poi*(1-homotypic.prop))
  }
  
  # DoubletFinder:
  obj <- doubletFinder(obj, PCs = dims, pN = 0.25, pK = pK, nExp = nExp_poi, reuse.pANN = FALSE, sct = SCTransform)
  
  # Rename results into more useful annotations
  pann <- grep(pattern="^pANN", x=names(obj@meta.data), value=TRUE)
  message(sprintf("Using pANN = %s...", pann))
  classify <- grep(pattern="^DF.classifications", x=names(obj@meta.data), value=TRUE)
  obj$pANN <- obj[[pann]]
  obj$DF.classify <- obj[[classify]]
  obj[[pann]] <- NULL
  obj[[classify]] <- NULL
  
  return(obj)
}


#run ks_detectDoublet
table(seurat_object[[1]]$orig.ident)
# 8961

table(seurat_object[[2]]$orig.ident)
#3433

table(seurat_object[[3]]$orig.ident)
#7817 

seurat_object[[1]] <- ks_detectDoublet(seurat_object[[1]],dims = 1:30,estDubRate=0.065,
                                       ncores = 2, SCTransform=F, Homotypic=F, annotation="seurat_clusters")

seurat_object[[2]] <- ks_detectDoublet(seurat_object[[2]],dims = 1:30,estDubRate=0.025,
                                       ncores = 2, SCTransform=F, Homotypic=F, annotation="seurat_clusters")

seurat_object[[3]] <- ks_detectDoublet(seurat_object[[3]],dims = 1:30,estDubRate=0.060,
                                       ncores = 2, SCTransform=F, Homotypic=F, annotation="seurat_clusters")




#plot
duPlot <- list()
for (i in seq_along(seurat_object)) {
  
  p = DimPlot(seurat_object[[i]], group.by = "DF.classify")+ggtitle(unique(seurat_object[[i]]$orig.ident))
  
  duPlot[[i]] <- p
  
}

library(cowplot)
plot_grid(duPlot[[1]],duPlot[[2]],duPlot[[3]], ncol = 3)


###remove Doublet

for (i in seq_along(seurat_object)) {
  
  seurat_object[[i]] <- subset(seurat_object[[i]], subset = (DF.classify == "Singlet"))
  
}


# save(seurat_object, file = "seurat_object.RData")



###recluster
scRNA_ha <- merge(seurat_object[[1]], y=c(seurat_object[[2]],seurat_object[[3]]),
                  add.cell.ids =c("AA","HC","SD"))
scRNA_ha <- NormalizeData(scRNA_ha, normalization.method = "LogNormalize") %>% 
  FindVariableFeatures(., selection.method = "vst", nfeatures = 3000)
scRNA_ha <- ScaleData(scRNA_ha, vars.to.regress = c("percent.mt", "percent.rp"), verbose = T)
scRNA_ha <- RunPCA(scRNA_ha, npcs = 50, verbose = FALSE)

Seurat::ElbowPlot(scRNA_ha, ndims = 50)

#去批次
library(harmony)
scRNA_ha <- RunHarmony(scRNA_ha, "orig.ident")
scRNA_ha <- RunUMAP(scRNA_ha,  dims = 1:20, reduction = "harmony")
scRNA_ha <- FindNeighbors(scRNA_ha, reduction = "harmony",dims = 1:20) 
scRNA_ha  <- FindClusters(object = scRNA_ha , resolution = seq(from = 0.1, to = 1.0,  by = 0.1))


library(clustree)
clustree(scRNA_ha)


Idents(scRNA_ha) <- "RNA_snn_res.0.4"
scRNA_ha$seurat_clusters <- scRNA_ha@active.ident
DimPlot(scRNA_ha,label = T)


# table(scRNA_ha$orig.ident)
# AA_scRNA HC_scRNA SD_scRNA 
# 8379     3347     7348 



#celltype annotation
new.cluster.ids <- c("0"="Endo", 
                     "1"="Fib", 
                     "2"="Musc", 
                     "3"="Ker", 
                     "4"="Fib", 
                     "5"="APCs", 
                     "6"="Ker", 
                     "7"="Ker", 
                     "8"="Other", 
                     "9"="Tcell", 
                     "10"="Mast", 
                     "11"="LY", 
                     "12"="APCs", 
                     "13"="Ker", 
                     "14"="Mela", 
                     "15"="Ker", 
                     "16"="Fib")

scRNA_ha <- RenameIdents(scRNA_ha, new.cluster.ids)
scRNA_ha$celltype <- scRNA_ha@active.ident


DimPlot(scRNA_ha, label = T)
save(scRNA_ha, file = 'scRNA_ha.RData')


#=================================================================================
#                  decontX：去除环境污染RNA
#=================================================================================

#decontX官网教程：https://bioconductor.org/packages/release/bioc/html/decontX.html
#decontX github：https://github.com/campbio/decontX

#如果安装出错，我选择本地安装
#install packages
# devtools::install_github("campbio/decontX")
BiocManager::install("decontX")

#package 'decontX' requires R >= 4.3.0

#使用注意事项以及一些须知
#1：decontX的input文件可以是SingleCellExperiment object，也可以是单细胞count matrix
#2：decontX在分析前都会尝试将任何输入矩阵转化为dgCMatrix
#3: decontX净化后矩阵是小数，在将其添加到Seurat对象之前必须将其四舍五入为整数。
#4：我们只需要在有表达的cell中进行分析就可以了，比如有些基因所有cell中count都是0，没必要分析
#5：decontX的运行有两种方式，一种是直接跑，不提供背景。另外一种是使用包含空液滴的原始/液滴矩阵作为背景。一般情况没有这个


#run in seurat obj
ks_runDecontX <- function(seurat_obj, #seurat对象
                       idents,#细胞分组
                       seed=1){
  
  #Get count matrix 
  counts <- GetAssayData(object = seurat_obj, slot = "counts")
  Idents(seurat_obj) <- idents
  clusters <- Idents(seurat_obj)
  
  
  # Run DecontX on only expressed genes
  x <- counts[rowSums(counts)>0,]
  decon <- decontX(x, z=clusters, verbose=TRUE, seed=seed)
  
  # 将原始矩阵（未校正）重新保存在origCounts assay
  seurat_obj[["origCounts"]] <- CreateAssayObject(counts = counts)
  newCounts <- decon$decontXcounts#这就是校正后的矩阵
  
  # 将前面去除的基因和新的矫正矩阵结合，对矩阵取整数，储存在RNA assay
  newCounts <- rbind(newCounts, counts[rowSums(counts)==0,])[rownames(counts),]
  seurat_obj[["RNA"]]@counts <- as(round(newCounts), "sparseMatrix")
  
  # Estimated 'contamination proportion, 0 to 1'
  seurat_obj$estConp <- decon$contamination 
  
  return(seurat_obj)
}

#注意，运行这个函数之后，得到的seurat对象中
#assay[“origCounts”]是我们最初的矩阵，没有经过矫正
#assay[“RNA”]是decontX矫正过的矩阵
#最后，污染分数储存在metadata-  seurat_obj$estConp

adj_scRNA <- ks_runDecontX(seurat_obj = scRNA_ha,
                        idents = "celltype")

#根据contamination分数删除细胞，至于比例，没有明确的要求，可以按照实际数据处理来设定
adj_scRNA = adj_scRNA[,adj_scRNA$estConp < 0.15]
#对比下结果
DimPlot(adj_scRNA, label = T)+DimPlot(scRNA_ha, label = T)



#=================================================================================
#                  soupX：去除环境污染RNA
#=================================================================================
#估计和去除细胞游离mRNA污染(基于液滴捕获单细胞数据)
#github：https://github.com/constantAmateur/SoupX
#原文链接：https://www.biorxiv.org/content/10.1101/303727v1


#在基于液滴的单细胞RNA-seq实验中，稀释液中总会存在一定量的背景mrna，这些mrna随细胞一起分布到液滴中，并随细胞一起测序。这就是污染得来源。
#SoupX的目的就是识别这些环境RNA，并矫正表达矩阵
#SoupX分析可基本分为三步骤：1-Calculate the profile of the soup. 2-Estimate the cell specific contamination fraction. 3-Infer a corrected expression matrix.
#建议是cluster后的数据，或者注释好的，这样会得到较好得结果
#同样的，soupX矫正后的矩阵也是小数，如果需要用它进行下游分析，建议取整数

#install packages
install.packages('SoupX')
library(SoupX)
library(Seurat)

#需要准备两个矩阵，第一个是raw count（没有经过过滤或者原始得）
#第二个是过滤后的矩阵（经历过质控）
#原教程的tod（原始矩阵）用的是raw_gene_bc_matrices，toc（过滤矩阵）用的是filtered_gene_bc_matrices
# toc = Seurat::Read10X(file.path(tmpDir, "filtered_gene_bc_matrices", "GRCh38"))
# tod = Seurat::Read10X(file.path(tmpDir, "raw_gene_bc_matrices", "GRCh38"))

#其实我们跑过cellranger上游的小伙伴都知道，在out文件中有两个文件，一个是filter，一个是raw
#那么我们在构建单细胞seurat的时候用的是filter的，因为在cellranger的时候已经经历过一次过滤

#那么应用到SoupX要提供的两个矩阵，我们都已经跑完流程了
#那么过滤后的矩阵可以是质控完的，原始矩阵可以是构建seurat的原始矩阵

toc = GetAssayData(object = scRNA_ha, slot = "counts")

#原始的矩阵这里由于之前我数据没有保存，所以重新读入一下，然后不仅过滤

dirs = list.files('./',pattern='[scRNA]$')
seurat_object = lapply(dirs,function(dirs){ CreateSeuratObject(counts = Read10X(dirs), project = dirs)})
Merge_obj <- merge(seurat_object[[1]], y = c(seurat_object[[2]],seurat_object[[3]]), add.cell.ids =c("AA","HC","SD")) #合并一个组的数据

tod = GetAssayData(object = Merge_obj, slot = "counts")


#两个矩阵的基因要一致，否则在构建SoupChannel会报错
dim(tod) #[1] 33538 27304
dim(toc) #[1] 23046 19074
tod <- tod[rownames(toc),]


#估计soup表达谱
sc = SoupChannel(tod, toc, calcSoupProfile = FALSE)
soupProf = data.frame(row.names = rownames(toc), est = rowSums(toc)/sum(toc), counts = rowSums(toc))
sc = setSoupProfile(sc, soupProf)
#add celltype clusters
sc = setClusters(sc, setNames(scRNA_ha$celltype, rownames(scRNA_ha@meta.data)))

#Estimating the contamination fraction估计污染分数
sc = setContaminationFraction(sc, 0.2)#设置污染分数20%
sc = autoEstCont(sc)

#Correcting expression profile,roundToInt=TRUE表示矩阵取整
out = adjustCounts(sc, roundToInt=TRUE)

# seurat_obj[["RNA"]]@counts <- out

#=================================================================================
#                       sessionInfo()
#=================================================================================
# R version 4.3.3 (2024-02-29)
# 
# attached base packages:
# [1] stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
# [1] SeuratObject_4.1.3 Seurat_4.3.0       Matrix_1.5-3       decontX_1.0.0     
# 
# loaded via a namespace (and not attached):
# [1] RcppAnnoy_0.0.20            splines_4.3.3              
# [3] later_1.3.0                 bitops_1.0-7               
# [5] tibble_3.1.8                polyclip_1.10-4            
# [7] lifecycle_1.0.3             StanHeaders_2.21.0-7       
# [9] globals_0.16.1              processx_3.8.0             
# [11] lattice_0.20-45             MASS_7.3-58.1              
# [13] magrittr_2.0.3              plotly_4.10.1              
# [15] httpuv_1.6.6                sctransform_0.3.5          
# [17] sp_1.5-1                    pkgbuild_1.3.1             
# [19] spatstat.sparse_3.0-0       reticulate_1.26            
# [21] cowplot_1.1.1               pbapply_1.6-0              
# [23] DBI_1.1.3                   RColorBrewer_1.1-3         
# [25] abind_1.4-5                 zlibbioc_1.44.0            
# [27] Rtsne_0.16                  GenomicRanges_1.50.1       
# [29] purrr_0.3.5                 BiocGenerics_0.44.0        
# [31] RCurl_1.98-1.9              GenomeInfoDbData_1.2.9     
# [33] IRanges_2.32.0              S4Vectors_0.36.0           
# [35] ggrepel_0.9.2               inline_0.3.19              
# [37] irlba_2.3.5.1               listenv_0.8.0              
# [39] spatstat.utils_3.0-1        goftest_1.2-3              
# [41] spatstat.random_3.0-1       fitdistrplus_1.1-8         
# [43] parallelly_1.32.1           DelayedMatrixStats_1.20.0  
# [45] leiden_0.4.3                codetools_0.2-18           
# [47] DelayedArray_0.24.0         scuttle_1.8.0              
# [49] tidyselect_1.2.0            ScaledMatrix_1.6.0         
# [51] viridis_0.6.2               matrixStats_0.63.0         
# [53] stats4_4.3.3                spatstat.explore_3.0-5     
# [55] jsonlite_1.8.3              BiocNeighbors_1.16.0       
# [57] ellipsis_0.3.2              progressr_0.11.0           
# [59] ggridges_0.5.4              survival_3.4-0             
# [61] scater_1.26.1               tools_4.3.3                
# [63] ica_1.0-3                   Rcpp_1.0.9                 
# [65] glue_1.6.2                  gridExtra_2.3              
# [67] MatrixGenerics_1.10.0       GenomeInfoDb_1.34.3        
# [69] dplyr_1.0.10                loo_2.5.1                  
# [71] withr_2.5.0                 combinat_0.0-8             
# [73] fastmap_1.1.0               MCMCprecision_0.4.0        
# [75] fansi_1.0.3                 callr_3.7.3                
# [77] digest_0.6.30               rsvd_1.0.5                 
# [79] R6_2.5.1                    mime_0.12                  
# [81] colorspace_2.0-3            scattermore_0.8            
# [83] tensor_1.5                  spatstat.data_3.0-0        
# [85] utf8_1.2.2                  tidyr_1.2.1                
# [87] generics_0.1.3              data.table_1.14.6          
# [89] prettyunits_1.1.1           httr_1.4.4                 
# [91] htmlwidgets_1.5.4           uwot_0.1.14                
# [93] pkgconfig_2.0.3             gtable_0.3.1               
# [95] lmtest_0.9-40               SingleCellExperiment_1.20.0
# [97] XVector_0.38.0              htmltools_0.5.3            
# [99] scales_1.2.1                Biobase_2.58.0             
# [101] png_0.1-7                   rstudioapi_0.14            
# [103] reshape2_1.4.4              nlme_3.1-160               
# [105] zoo_1.8-11                  stringr_1.4.1              
# [107] KernSmooth_2.23-20          parallel_4.3.3             
# [109] miniUI_0.1.1.1              vipor_0.4.5                
# [111] pillar_1.8.1                grid_4.3.3                 
# [113] vctrs_0.5.1                 RANN_2.6.1                 
# [115] promises_1.2.0.1            BiocSingular_1.14.0        
# [117] beachmat_2.14.0             xtable_1.8-4               
# [119] cluster_2.1.4               beeswarm_0.4.0             
# [121] cli_3.4.1                   compiler_4.3.3             
# [123] rlang_1.0.6                 crayon_1.5.2               
# [125] rstantools_2.2.0            future.apply_1.10.0        
# [127] ps_1.7.2                    plyr_1.8.8                 
# [129] ggbeeswarm_0.6.0            stringi_1.7.8              
# [131] rstan_2.21.7                viridisLite_0.4.1          
# [133] deldir_1.0-6                BiocParallel_1.32.1        
# [135] assertthat_0.2.1            munsell_0.5.0              
# [137] lazyeval_0.2.2              spatstat.geom_3.0-3        
# [139] patchwork_1.1.2             sparseMatrixStats_1.10.0   
# [141] future_1.29.0               ggplot2_3.4.0              
# [143] shiny_1.7.3                 SummarizedExperiment_1.28.0
# [145] ROCR_1.0-11                 igraph_1.3.5               
# [147] RcppParallel_5.1.5       




