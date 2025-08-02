
setwd('/Users/ks_ts/Documents/KS_TS/signac_scATAC/agg_scATAC/')

#加载相关R包
library(Signac)
library(Seurat)
library(ggplot2)
library(dplyr)
library(harmony)
library(hdf5r)
library(GenomeInfoDb)
library(GenomicRanges)
library(tidyr)
library(EnsDb.Hsapiens.v86)

#load aggregated snATACseq data obtained from cellrangerAtacAggr
counts <- Read10X_h5("./filtered_peak_bc_matrix.h5")
metadata <- read.csv('./singlecell.csv', header = TRUE, row.names = 1)
chrom_assay <- CreateChromatinAssay(
  counts = counts,
  sep = c(":", "-"),
  fragments = "./fragments.tsv.gz",
  min.cells = 10,
  min.features = 200)
atacAggr <- CreateSeuratObject(counts = chrom_assay, assay = 'peaks',meta.data = metadata)

#split sample & add to seurat obj
aggcsv <- read.csv('./aggregation_csv.csv')
gemgroup <- sapply(strsplit(rownames(atacAggr@meta.data), split="-"), "[[", 2) 
atacAggr <- AddMetaData(object=atacAggr, metadata=data.frame(orig.ident=gemgroup, row.names=rownames(atacAggr@meta.data)))
atacAggr$sample <- ''
atacAggr$sample <- ifelse(atacAggr$orig.ident=='1',aggcsv$library_id[1],
                          ifelse(atacAggr$orig.ident=='2',aggcsv$library_id[2],aggcsv$library_id[3]))


# add genome annotation & QC
# Extract gene annotations from EnsDb
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevels(annotations) <- paste0('chr', seqlevels(annotations))
genome(annotations) <- "hg38"

#add anntations
atacAggr <- atacAggr[as.vector(seqnames(granges(atacAggr)) %in% standardChromosomes(granges(atacAggr))), ]
Annotation(atacAggr) <- annotations

#QC
atacAggr <- NucleosomeSignal(object = atacAggr)
atacAggr <- TSSEnrichment(object = atacAggr)
atacAggr$pct_reads_in_peaks <- atacAggr$peak_region_fragments / atacAggr$passed_filters * 100
atacAggr$blacklist_ratio <- FractionCountsInRegion(object = atacAggr, assay = 'peaks',regions = blacklist_hg38_unified)

Idents(atacAggr) <- 'sample'
VlnPlot(
  object = atacAggr,
  features = c('pct_reads_in_peaks', 'peak_region_fragments','TSS.enrichment', 'blacklist_ratio', 'nucleosome_signal'),
  pt.size = 0.1,
  ncol = 5)

atacAggr <- subset(x = atacAggr,
                            subset = peak_region_fragments > 1000 &
                              peak_region_fragments < 20000 &
                              pct_reads_in_peaks > 15 &
                              blacklist_ratio < 0.003 &
                              nucleosome_signal < 3 &
                              TSS.enrichment > 3)

#cluster
#归一化
atacAggr <- RunTFIDF(atacAggr)#归一化处理
atacAggr <- FindTopFeatures(atacAggr, min.cutoff = 'q5')#特征值选择，对应scRNA就是高变基因
atacAggr <- RunSVD(atacAggr)
#将维
atacAggr <- RunUMAP(atacAggr, dims = 2:30, reduction = 'lsi')
ElbowPlot(object = atacAggr, ndims = 50, reduction = "lsi")
DimPlot(atacAggr, group.by = 'sample', pt.size = 0.1, reduction = 'umap')


# atacAggr <- RunSVD(atacAggr)
atacAggr <- RunHarmony(object = atacAggr, group.by.vars = 'sample', reduction.use = "lsi", assay.use = 'peaks',project.dim = FALSE, verbose = FALSE)
atacAggr <- RunUMAP(atacAggr, reduction = "harmony", dims = 2:20, verbose = FALSE)
atacAggr <- FindNeighbors(object = atacAggr, reduction = 'harmony', dims = 2:20)
atacAggr <- FindClusters(object = atacAggr, resolution = 1, verbose = FALSE, algorithm = 3)

#plot
DimPlot(atacAggr, group.by = 'orig.ident', pt.size = 0.1, reduction = 'umap')
DimPlot(atacAggr,label = T)+NoLegend()

#gene activity
gene.activities <- GeneActivity(atacAggr)
# add the gene activity matrix to the Seurat object as a new assay and normalize it
atacAggr[['RNA']] <- CreateAssayObject(counts = gene.activities)
atacAggr <- NormalizeData(object = atacAggr,
                          assay = 'RNA',
                          normalization.method = 'LogNormalize',
                          scale.factor = median(atacAggr$nCount_RNA))


load("/Users/aaa/Documents/KS_TS/signac_scATAC/scRNA_for_inter/obj.RData")
DefaultAssay(obj) <- 'RNA'
obj <- FindVariableFeatures(object = obj,nfeatures = 6000)
#scATAC-seq data
DefaultAssay(atacAggr) <- 'RNA'
#Identify anchors
transfer.anchors <- FindTransferAnchors(reference = obj, 
                                        query = atacAggr, 
                                        reduction = "cca")

#The default dims = NULL, it is consistent with FindTransferAnchors
celltype.predictions <- TransferData(anchorset = transfer.anchors, 
                                     refdata = obj$celltype, 
                                     weight.reduction = atacAggr[["lsi"]], 
                                     dims = 2:30)    


atacAggr <- AddMetaData(atacAggr, metadata = celltype.predictions)
gghistogram(atacAggr@meta.data, x = "prediction.score.max", y = "..density..", main = "Prediction Score for scATAC", add_density = TRUE)
VlnPlot(atacAggr, 'prediction.score.max', group.by = 'predicted.id')


#按照score高低分组，自行设定阈值
atacAggr$score_cut <- ifelse(atacAggr$prediction.score.max > 0.35, 'preScore > 0.35', 'preScore < 0.35')
DimPlot(
  object = atacAggr,
  group.by = 'predicted.id',
  split.by = 'score_cut',
  label = TRUE,
  repel = TRUE) + NoLegend() 

atacAggr <- atacAggr[,!atacAggr@meta.data$seurat_clusters %in% c("12","18")]
atacAggr <- subset(atacAggr, score_cut=='preScore > 0.35')


DimPlot(
  object = atacAggr,
  group.by = 'predicted.id',
  label = TRUE,
  repel = TRUE) + NoLegend() 







