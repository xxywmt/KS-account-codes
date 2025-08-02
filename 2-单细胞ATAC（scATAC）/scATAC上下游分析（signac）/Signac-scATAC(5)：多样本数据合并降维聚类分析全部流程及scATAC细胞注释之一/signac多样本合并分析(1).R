#https://stuartlab.org/signac/articles/merging
setwd('/Users/ks_ts/Documents/KS_TS/signac_scATAC/scATAC_signac/')
#2024-12-11
#======================================================================================
#              Signac单细胞ATAC数据分析(多样本merge分析)
#======================================================================================
#加载相关R包
library(Signac)
library(Seurat)
library(ggplot2)
library(dplyr)
library(harmony)
library(hdf5r)
library(GenomeInfoDb)
library(GenomicRanges)
#简单说一下为什么scATAC的多样本要单独有一个介绍，而不是直接像scRNA那样merge，然后去批次。
#多样本分析可能是常态，毕竟很多时候我们测序不是一个，当然了数据挖掘，你想看某个样本按照正常流程分析就可以了
#多样本分析有两个方面：
#情况1:cellranger-atac count单独处理完每个样本之后，使用cellranger-atac aggr aggregate snAtacseq
#      合并之前自动均衡每个样本cell的平均read depth，合并的数据是多个样本形成单个的peaks-barcode matrix。
#情况2:多个样本单独处理，需要Creating a common peak set     

#======================================================================================
#load data 
### Creating a common peak set by merging:
HC.peaks <- read.table(file = "./SRR_HC/outs/peaks.bed",col.names = c("chr", "start", "end"))
AA.peaks <- read.table(file = "./SRR_AA/outs/peaks.bed",col.names = c("chr", "start", "end"))
SD.peaks <- read.table(file = "./SRR_SD/outs/peaks.bed",col.names = c("chr", "start", "end"))

# convert to genomic ranges
gr.HC <- makeGRangesFromDataFrame(HC.peaks)
gr.AA <- makeGRangesFromDataFrame(AA.peaks)
gr.SD <- makeGRangesFromDataFrame(SD.peaks)

# Create a unified set of peaks to quantify in each dataset
combined.peaks <- reduce(x = c(gr.HC, gr.AA, gr.SD))

# Filter out bad peaks based on length
peakwidths <- width(combined.peaks)
combined.peaks <- combined.peaks[peakwidths  < 10000 & peakwidths > 20] 


#load metadata
HC.meta <- read.table(file = "./SRR_HC/outs/singlecell.csv",
                      stringsAsFactors = FALSE,
                      sep = ",",
                      header = TRUE,
                      row.names = 1)[-1, ]
AA.meta <- read.table(file = "./SRR_AA/outs/singlecell.csv",
                      stringsAsFactors = FALSE,
                      sep = ",",
                      header = TRUE,
                      row.names = 1)[-1, ]

SD.meta <- read.table(file = "./SRR_SD/outs/singlecell.csv",
                      stringsAsFactors = FALSE,
                      sep = ",",
                      header = TRUE,
                      row.names = 1)[-1, ]


# perform an initial filtering of low count cells
HC.meta <- HC.meta[HC.meta$passed_filters > 500, ]
AA.meta <- AA.meta[AA.meta$passed_filters > 500, ]
SD.meta <- SD.meta[SD.meta$passed_filters > 500, ]

# create fragment objects
frags.HC <- CreateFragmentObject(path = "./SRR_HC/outs/fragments.tsv.gz",cells = rownames(HC.meta))
frags.AA <- CreateFragmentObject(path = "./SRR_AA/outs/fragments.tsv.gz",cells = rownames(AA.meta))
frags.SD <- CreateFragmentObject(path = "./SRR_SD/outs/fragments.tsv.gz",cells = rownames(SD.meta))


# Quantify peaks in each dataset
HC.counts <- FeatureMatrix(fragments = frags.HC,features = combined.peaks,cells = rownames(HC.meta))
AA.counts <- FeatureMatrix(fragments = frags.AA,features = combined.peaks,cells = rownames(AA.meta))
SD.counts <- FeatureMatrix(fragments = frags.SD,features = combined.peaks,cells = rownames(SD.meta))


# Create the objects
HC_assay <- CreateChromatinAssay(HC.counts, fragments = frags.HC,min.cells = 10,min.features = 200)
HC <- CreateSeuratObject(HC_assay, assay = "ATAC", meta.data = HC.meta, project = 'HC')

AA_assay <- CreateChromatinAssay(AA.counts, fragments = frags.AA,min.cells = 10,min.features = 200)
AA <- CreateSeuratObject(AA_assay, assay = "ATAC", meta.data = AA.meta, project = 'AA')

SD_assay <- CreateChromatinAssay(SD.counts, fragments = frags.SD,min.cells = 10,min.features = 200)
SD <- CreateSeuratObject(SD_assay, assay = "ATAC", meta.data = SD.meta, project = 'SD')

#======================================================================================
# add genome annotation & QC
combine_atac <- list(HC,AA,SD)
names(combine_atac) <- c("HC","AA","SD")

#添加基因组注释
# extract gene annotations from EnsDb
# 基因和基因组注释信息是后续计算TSS富集得分，核小体含量和基因活跃度得分所必需的。
# 同样，你得保证这里选择的基因组版本得和你上游数据处理时用到的基因组版本一致。
library(AnnotationHub)
ah <- AnnotationHub()
query(ah, "EnsDb.Hsapiens.v98")#Search for the Ensembl 98 EnsDb for Homo sapiens on AnnotationHub
ensdb_v98 <- ah[["AH75011"]]#这个版本的注释文件可以保存一下，如果后续其他数据分析还用得到的话
annotations <- GetGRangesFromEnsDb(ensdb = ensdb_v98)
seqlevels(annotations) <- paste0('chr', seqlevels(annotations))
genome(annotations) <- "hg38"

# add the gene information to the object
for(i in seq_along(combine_atac)){
  
  combine_atac[[i]] <- combine_atac[[i]][as.vector(seqnames(granges(combine_atac[[i]])) %in% standardChromosomes(granges(combine_atac[[i]]))), ]
  Annotation(combine_atac[[i]]) <- annotations

}


#计算nucleosome signal score，TSS enrichment score
#add fraction of reads in peaks,# add blacklist ratio
for(i in seq_along(combine_atac)){
  
  combine_atac[[i]] <- NucleosomeSignal(object = combine_atac[[i]])
  combine_atac[[i]] <- TSSEnrichment(object = combine_atac[[i]])
  combine_atac[[i]]$pct_reads_in_peaks <- combine_atac[[i]]$peak_region_fragments / combine_atac[[i]]$passed_filters * 100
  combine_atac[[i]]$blacklist_ratio <- FractionCountsInRegion(object = combine_atac[[i]], assay = 'ATAC',regions = blacklist_hg38_unified)
  
}


#QC
for(i in seq_along(combine_atac)){
  
  combine_atac[[i]] <- subset(x = combine_atac[[i]],
                      subset = peak_region_fragments > 1000 &
                        peak_region_fragments < 20000 &
                        pct_reads_in_peaks > 15 &
                        blacklist_ratio < 0.005 &
                        nucleosome_signal < 4 &
                        TSS.enrichment > 3)
  
}


#展示质控后结果数据，这里我们与ArchR梦幻联动，主要是我觉得ArchR质控图可视化看着还可以
# devtools::install_github("GreenleafLab/ArchR", ref="master", repos = BiocManager::repositories())

#TSS & nCount_peaks 密度图
library(ArchR)
library(cowplot)

densityplot_list <- list()
for (i in seq_along(combine_atac)) {
  
  df <- data.frame("nFrags"=log10(combine_atac[[i]]$nCount_ATAC),"TSSEnrichment" = combine_atac[[i]]$TSS.enrichment)
  p <- ggPoint(
    x = df[,1],
    y = df[,2],
    colorDensity = TRUE,
    continuousSet = "sambaNight",
    xlabel = "Log10(Unique Fragments)",
    ylabel = "TSS Enrichment")+ 
    geom_hline(yintercept = 3, lty = "dashed") + 
    geom_vline(xintercept = log10(min(combine_atac[[i]]$nCount_ATAC)), lty = "dashed")+
    ggtitle(paste0(names(combine_atac)[i],"\n","Cells Pass Filter =",ncol(combine_atac[[i]])))
  
  densityplot_list[[i]] <- p
}


plot_grid(densityplot_list[[1]], densityplot_list[[2]],densityplot_list[[3]],ncol = 3)


#fragment频率分布图
fix(FragmentHistogram)
FragmentHistogram(object = combine_atac[["HC"]], mycols = "#2488F0")+ggtitle("HC")+
FragmentHistogram(object = combine_atac[["AA"]], mycols = "#51127CFF")+ggtitle("AA")+
FragmentHistogram(object = combine_atac[["SD"]], mycols = "#B51F29")+ggtitle("SD")

#======================================================================================
#merge data
atac_obj <- merge(x=combine_atac[[1]], y=combine_atac[2:length(combine_atac)], add.cell.ids=names(combine_atac))

#小提琴图展示质控后结果
VlnPlot(object = atac_obj,features = c('TSS.enrichment'),pt.size = 0)+
  geom_boxplot(outliers=F)+
  scale_fill_manual(values = alpha(c("#2488F0","#51127CFF","#B51F29"),0.3))+
  theme_bw()+
  theme(panel.grid = element_blank(),
        legend.position = 'none')

atac_obj$logFrag <- log10(atac_obj$nCount_ATAC)
VlnPlot(object = atac_obj,features = c('logFrag'),pt.size = 0)+
  geom_boxplot(outliers=F)+
  scale_fill_manual(values = alpha(c("#2488F0","#51127CFF","#B51F29"),0.3))+
  theme_bw()+
  theme(panel.grid = element_blank(),
        legend.position = 'none')


#山脊图
RidgePlot(object = atac_obj,features = c('TSS.enrichment'))+
  scale_fill_manual(values = alpha(c("#2488F0","#51127CFF","#B51F29"),0.8))+
  theme_bw()+
  theme(panel.grid = element_blank(),
        legend.position = 'none')


RidgePlot(object = atac_obj,features = c('logFrag'))+
  scale_fill_manual(values = alpha(c("#2488F0","#51127CFF","#B51F29"),0.8))+
  theme_bw()+
  theme(panel.grid = element_blank(),
        legend.position = 'none')

save(atac_obj, file = 'atac_obj_merge_nocluster_20241213.RData')

#======================================================================================
#降维聚类
#归一化
atac_obj <- RunTFIDF(atac_obj)#归一化处理
atac_obj <- FindTopFeatures(atac_obj, min.cutoff = 'q5')#特征值选择，对应scRNA就是高变基因
atac_obj <- RunSVD(atac_obj)
#将维
atac_obj <- RunUMAP(atac_obj, dims = 2:30, reduction = 'lsi')
ElbowPlot(object = atac_obj, ndims = 50, reduction = "lsi")
DimPlot(atac_obj, group.by = 'orig.ident', pt.size = 0.1, reduction = 'umap')

#使用harmony去批次
# atac_obj <- RunSVD(atac_obj)
atac_obj <- RunHarmony(object = atac_obj, group.by.vars = 'orig.ident', reduction.use = "lsi", assay.use = 'ATAC',project.dim = FALSE, verbose = FALSE)
atac_obj <- RunUMAP(atac_obj, reduction = "harmony", dims = 2:20, verbose = FALSE)
atac_obj <- FindNeighbors(object = atac_obj, reduction = 'harmony', dims = 2:20)
atac_obj <- FindClusters(object = atac_obj, resolution = 1, verbose = FALSE, algorithm = 3)

#plot
DimPlot(atac_obj, group.by = 'orig.ident', pt.size = 0.1, reduction = 'umap')
DimPlot(atac_obj,label = T)+NoLegend()


#======================================================================================
#gene activity
gene.activities <- GeneActivity(atac_obj)
# add the gene activity matrix to the Seurat object as a new assay and normalize it
atac_obj[['RNA']] <- CreateAssayObject(counts = gene.activities)
atac_obj <- NormalizeData(object = atac_obj,
                          assay = 'RNA',
                          normalization.method = 'LogNormalize',
                          scale.factor = median(atac_obj$nCount_RNA))

# DefaultAssay(atac_obj) <- 'RNA'
# # 
# FeaturePlot(
#   object = atac_obj,
#   features = c("KIT", "TPSB2", "HPGD"),
#   pt.size = 0.5,
#   ncol = 2
# )

save(atac_obj, file = "atac_obj_merge_umap_cluster_20241213.RData")

#======================================================================================
#Integrating with scRNA-seq data
#利用scRNA数据对scATAC注释，scRNA可以是对应样本的数据，也可以是其他同类型来源组织的单细胞转录组数据
#load scRNA
load("/Users/aaa/Documents/KS_TS/signac_scATAC/scRNA_for_inter/obj.RData")
DefaultAssay(obj) <- 'RNA'
obj <- FindVariableFeatures(object = obj,nfeatures = 6000)
#scATAC-seq data
DefaultAssay(atac_obj) <- 'RNA'
#Identify anchors
transfer.anchors <- FindTransferAnchors(reference = obj, 
                                        query = atac_obj, 
                                        reduction = "cca")

#The default dims = NULL, it is consistent with FindTransferAnchors
celltype.predictions <- TransferData(anchorset = transfer.anchors, 
                                     refdata = obj$celltype, 
                                     weight.reduction = atac_obj[["lsi"]], 
                                     dims = 2:30)    

#addmeta 将celltype预测结果添加到atac obj meta
atac_obj <- AddMetaData(atac_obj, metadata = celltype.predictions)
gghistogram(atac_obj@meta.data, x = "prediction.score.max", y = "..density..", main = "Prediction Score for scATAC", add_density = TRUE)
VlnPlot(atac_obj, 'prediction.score.max', group.by = 'predicted.id')
#plot predicted celltype
DimPlot(
  object = atac_obj,
  group.by = 'predicted.id',
  label = TRUE,
  repel = TRUE) + NoLegend() 

DimPlot(
  object = atac_obj,
  group.by = 'seurat_clusters',
  label = TRUE,
  repel = TRUE) + NoLegend() 

#按照score高低分组，自行设定阈值
atac_obj$score_cut <- ifelse(atac_obj$prediction.score.max > 0.35, 'preScore > 0.35', 'preScore < 0.35')
DimPlot(
  object = atac_obj,
  group.by = 'predicted.id',
  split.by = 'score_cut',
  label = TRUE,
  repel = TRUE) + NoLegend() 

#======================================================================================
#scATAC cellannotation
# Annotate the nuclei based on the prediction score and lineage specific gene activity. 
atac_obj_assign <- atac_obj[,!atac_obj@meta.data$seurat_clusters %in% c("8","18",'19','22')]
DimPlot(
  object = atac_obj_assign,
  group.by = 'predicted.id',
  label = TRUE,
  repel = TRUE) + NoLegend() 

DimPlot(
  object = atac_obj_assign,
  group.by = 'predicted.id',
  split.by = 'score_cut',
  label = TRUE,
  repel = TRUE) + NoLegend() 

atac_obj_assign <- subset(atac_obj_assign, score_cut=='preScore > 0.35')

DimPlot(
  object = atac_obj_assign,
  group.by = 'seurat_clusters',
  label = TRUE,
  repel = TRUE) + NoLegend() 


#cwllannotaion by clusters
atac_obj_assign$celltype <- "no"
atac_obj_assign$celltype[which(atac_obj_assign$seurat_clusters=="2")] <- "Muscle"
atac_obj_assign$celltype[which(atac_obj_assign$seurat_clusters%in%c("0","1"))] <- "T cells"
atac_obj_assign$celltype[which(atac_obj_assign$seurat_clusters%in%c("9","11","14"))] <- "Endothlial"
atac_obj_assign$celltype[which(atac_obj_assign$seurat_clusters%in%c("3","10",'15'))] <- "Fibroblasts"
atac_obj_assign$celltype[which(atac_obj_assign$seurat_clusters%in%c("6","7","20"))] <- "Myeloid"
atac_obj_assign$celltype[which(atac_obj_assign$seurat_clusters%in%c("21"))] <- "Lymphatic"
atac_obj_assign$celltype[which(atac_obj_assign$seurat_clusters%in%c("17"))] <- "Melanocytes"
atac_obj_assign$celltype[which(atac_obj_assign$seurat_clusters%in%c("4","5","12","13","16"))] <- "Keratinocytes"

#plot scRNA-scATAC UMAP

cols = c("#edc951","#eb6841","#86AA7D","#00a0b0","#CF9546", "#69B7CE","#A4B7E1","#C67052", "#B8B87A")
names(cols) <- unique(obj$celltype)

plot1 <- DimPlot(
  object = obj,
  group.by = 'celltype',pt.size = 0.5,
  label = TRUE,
  repel = TRUE,
  cols = cols) + theme(axis.ticks = element_blank(),
                       axis.text = element_blank(),
                       axis.title = element_text(colour = 'black', size=10),
                       plot.title = element_text(colour = 'black', size=12))+
  NoLegend() + ggtitle(paste0('scRNA-seq','\n',ncol(obj),'cells'))

plot2 <- DimPlot(
  object = atac_obj_assign,
  group.by = 'celltype',pt.size = 0.5,
  label = TRUE,
  repel = TRUE,
  cols = cols) + theme(axis.ticks = element_blank(),
                       axis.text = element_blank(),
                       axis.title = element_text(colour = 'black', size=10),
                       plot.title = element_text(colour = 'black', size=12))+
  NoLegend() + ggtitle(paste0('scATAC-seq','\n',ncol(atac_obj_assign),'cells'))


plot1 + plot2
save(atac_obj_assign, file = 'atac_obj_assign_celltype.RData')

#======================================================================================
#截止此处，signac分析scATAC基本内容就结束了，我们成功得到了降为数据，并且对
#cluster进行了注释，接下来就可以做一些分析了

#首先我们可以看看不同celltype之间differentially accessible peaks
#当然了，实际情况中，比如我们是有三组数据，我们可能更感兴趣的是同一种celltype在不同条件下accessible peaks
#比如这里我们演示AA组与HC组Fib
DefaultAssay(atac_obj_assign) <- 'ATAC'
Idents(atac_obj_assign) <- 'celltype'
# FindMarkers分析
Fib <- subset(atac_obj_assign, celltype=='Fibroblasts')
de_peaks <- FindMarkers(
  object = Fib,
  ident.1 = "AA",
  ident.2 = "HC",
  test.use = 'wilcox',
  min.pct = 0.1,
  group.by='orig.ident'
)


#Plotting genomic regions
atac_obj_assign <- SortIdents(atac_obj_assign)
CoveragePlot(object = atac_obj_assign,region = c("RUNX3"),extend.upstream =2000)

regions_highlight <- subsetByOverlaps(StringToGRanges(rownames(atac_obj_assign)), LookupGeneCoords(atac_obj_assign, "RUNX3"))
CoveragePlot(object = atac_obj_assign,region = c("RUNX3"),
             extend.upstream =2000,
             region.highlight = regions_highlight)

#======================================================================================
#CoveragePlot基本可视化

#Plot Tn5 insertion frequency over a region
#color set
cols = c("#edc951","#eb6841","#86AA7D","#00a0b0","#CF9546", "#69B7CE","#A4B7E1","#C67052")
names(cols) <- unique(atac_obj_assign$celltype_atac)

Stack_CoveragePlot(object = atac_obj_assign,
                   regions =c("CD3D","THY1","CD74","MITF","PECAM1","TPM1","FLT4","KRT5"),
                   cols = cols)

#stacked plot function
Stack_CoveragePlot <- function(object,
                               regions,
                               cols,
                               border=T){
  
  p = CoveragePlot(
    object = object,
    region = regions,
    extend.upstream = 1000,
    extend.downstream = 1000
  )
  
  
  df_list <- list()
  for(i in 1:length(regions)){
    
    data = p[[i]][[1]]$data
    data$feature <- regions[i]
    df_list[[i]] <- data
  }
  
  df <- do.call(rbind,df_list)
  
  
  plot <- ggplot(df, aes(x = position, y = coverage+0.5, fill = group))+
    geom_area(show.legend = F)+
    facet_grid2(group~feature,switch = "y",scales = "free_x",independent = 'x')+
    theme_bw()+
    theme(panel.spacing.x = unit(0, "cm"),
          panel.spacing.y = unit(-0.1, "cm"),
          axis.ticks = element_blank(),
          axis.text = element_blank(),
          axis.title = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          strip.background = element_blank(),
          strip.text.y.left = element_text(angle = 0,hjust = 1))+
    scale_fill_manual(values = cols)
  
  return(plot)
}

#======================================================================================
#cellratio
#scRNA和scATAC cellratio堆叠柱状图
#采用我们的函数，需要先加载
source('./ks_scFraction')
#plot scRNA
cellratio1 <- ks_scFraction(group = obj$orig.ident,
              celltype = obj$celltype,
              pal = cols,
              colorLab = c("#2488F0","#51127CFF","#B51F29"), Total = T)


cellratio2 <- ks_scFraction(group = atac_obj_assign$orig.ident,
              celltype = atac_obj_assign$celltype,
              pal = cols,
              colorLab = c("#2488F0","#51127CFF","#B51F29"), Total = T)


#marker dotplot
#气泡图函数亦是改编函数，先加载函数
source('./ks_scAverExp.R')
source('./ks_scDotplot.R')

featureSets <- list(
  "Keratinocytes" = c("KRT5", "KRT10", "KRT14", "KRT15"), 
  "Fibroblasts" = c("THY1", "COL1A1", "COL11A1"), 
  "T cells" = c("CD3D", "CD8A", "CD4","IKZF2", "CCL5"), # PTPRC = CD45 
  "Myeloid" = c("CD14", "CD86", "CD74", "CD163"), # Monocyte lineage (FCGR3A = CD16, FCGR1A = CD64, CD74 = HLA-DR antigens-associated invariant chain)
  "Melanocytes" = c("MITF", "SOX10", "MLANA"), # Melanocyte markers
  "Endothlial" = c("VWF", "PECAM1", "SELE"), # Endothlial cells (PECAM1 = CD31), SELE = selectin E (found in cytokine stimulated endothelial cells)
  "Lymphatic" = c("FLT4", "LYVE1"),  # Lymphatic endothelial (FLT4 = VEGFR-3))
  "Muscle" = c("TPM1", "TAGLN", "MYL9"), # TPM = tropomyosin, TAGLN = transgelin (involved crosslinking actin in smooth muscle), MYL = Myosin light chain
  "Mast cells" = c("KIT", "TPSB2", "HPGD") # KIT = CD117, ENPP3 = CD203c, FCER1A = IgE receptor alpha, TPSB2 is a beta tryptase, which are supposed to be common in mast cells
)


#scRNA plot
Exp_scRNA <- ks_scAverExp(obj = obj,#构建好的seurat object
                          features = featureSets, #上面的marker基因list
                          CellTypes = unique(obj$celltype))#celltype名称，也可以是自行输入向量

scRNA_dotplot = ks_scDotplot(obj = obj,#构建好的seurat object
                             features = featureSets,#上面的marker基因list
                             CellTypes = unique(obj$celltype),#celltype名称，也可以是自行输入向量
                             avgPctMat= Exp_scRNA,#上一步的矩阵
                             pal = cols)#celltype注释颜色


#scATAC plot
DefaultAssay(atac_obj_assign) <- 'RNA'
Exp_scATAC <- ks_scAverExp(obj = atac_obj_assign,#构建好的seurat object
                          features = featureSets, #上面的marker基因list
                          CellTypes = unique(atac_obj_assign$celltype))#celltype名称，也可以是自行输入向量

scATAC_dotplot = ks_scDotplot(obj = atac_obj_assign,#构建好的seurat object
                             features = featureSets,#上面的marker基因list
                             CellTypes = unique(atac_obj_assign$celltype),#celltype名称，也可以是自行输入向量
                             avgPctMat= Exp_scATAC,#上一步的矩阵
                             pal = cols)#celltype注释颜色

scRNA_dotplot+scATAC_dotplot



