library(Signac)
library(Seurat)
library(GenomeInfoDb)
library(EnsDb.Hsapiens.v86)
library(ggplot2)
library(patchwork)
library(GenomicRanges)
library(ggpubr)
library(dplyr)
library(ComplexHeatmap)

#======================================================================================
#              peaks calling
#======================================================================================
#理解callpeaks，它是一种计算方法，用于识别基因组中由测序得到的比对reads富集的区域，
#通俗的来说Call peak就是把我们有蛋白富集到核酸时的区域给找出来。
#在这里，对于ATAC-seq来说这个就是特定条件下的开放染色质的区域。
#callpeaks方式也有很多，这里我们演示MACS2

DefaultAssay(atac_obj_assign) <- 'ATAC'
Idents(atac_obj_assign) <- 'celltype'

#使用signac的CallPeaks函数，需要注意，如果没有安装MACS2，请先安装
#对于linux，终端pip安装MACS2即可
#对于Mac，打开终端，首次使用，先安装python，brew install python3，然后pip3安装MACS2
#对于Windows，尚未测试！

peaks <- CallPeaks(
  object = atac_obj_assign,
  group.by = "celltype",
  macs2.path = "/Users/ks_ts/Library/Python/3.9/bin/macs2")


# remove peaks on nonstandard chromosomes and in genomic blacklist regions
peaks <- keepStandardChromosomes(peaks, pruning.mode = "coarse")
peaks <- subsetByOverlaps(x = peaks, ranges = blacklist_hg38_unified, invert = TRUE)


# quantify counts in each peak
macs2_counts <- FeatureMatrix(fragments = Fragments(atac_obj_assign), 
                              features = peaks,
                              cells = colnames(atac_obj_assign))

#add genomic annotaton
library(AnnotationHub)
ah <- AnnotationHub()
ensdb_v98 <- ah[["AH75011"]]#这个版本的注释文件可以保存一下，如果后续其他数据分析还用得到的话
annotations <- GetGRangesFromEnsDb(ensdb = ensdb_v98)
seqlevels(annotations) <- paste0('chr', seqlevels(annotations))
genome(annotations) <- "hg38"


# create a new assay using the MACS2 peak set and add it to the Seurat object
atac_obj_assign[["Peaks"]] <- CreateChromatinAssay(
  counts = macs2_counts,
  fragments = Fragments(atac_obj_assign),
  annotation = annotations,
  genome = "hg38")


#添加基因活性矩阵
DefaultAssay(atac_obj_assign) <- "Peaks"
atac_obj_assign <- RunTFIDF(atac_obj_assign)
gene.activities <- GeneActivity(atac_obj_assign)
# add the gene activity matrix to the Seurat object as a new assay and normalize it
atac_obj_assign[['Macs2ACTIVITY']] <- CreateAssayObject(counts = gene.activities)
atac_obj_assign <- NormalizeData(
  object = atac_obj_assign,
  assay = 'Macs2ACTIVITY',
  normalization.method = 'LogNormalize',
  scale.factor = median(atac_obj_assign$nCount_Macs2ACTIVITY))


#===========================================================================================
#plot1-heatmap show the celltype specific accessible chromatin regions

#identify differentially accessible chromatin regions between celltypes
#鉴定celltype特异的peaks，和scRNA一样，用FindAllMarkers或者FindMarkers函数
#也可以分析不同样本的差异peaks，也就是染色质开放区域的差异
DefaultAssay(atac_obj_assign) <- "Peaks"
Idents(atac_obj_assign) <- atac_obj_assign$celltype
idents <- as.character(levels(atac_obj_assign))
cellType.DARs <- FindAllMarkers(atac_obj_assign, 
                                test.use = 'LR',
                                logfc.threshold=0.25, 
                                min.pct = 0.25, 
                                latent.vars = "peak_region_fragments")
#这里我选择部分显著的进行展示
cellType.DARs <- cellType.DARs[which(cellType.DARs$p_val_adj <= 0.05 & cellType.DARs$avg_log2FC >1),]
cellType.DARs <- cellType.DARs %>% group_by(cluster) %>%top_n(20, wt = avg_log2FC) %>%ungroup()
rownames(cellType.DARs) <- cellType.DARs$gene
#ClosestFeature可以鉴定离每个峰值最近的基因，便于解释结果
cf<- ClosestFeature(atac_obj_assign, regions = rownames(cellType.DARs)) # Find the closest feature to a given set of genomic regions
cellType.DARs <- cbind(cellType.DARs, gene=cf$gene_name, gene_biotype = cf$gene_biotype, type = cf$type, distance=cf$distance)


#heatmap 展示
library(ComplexHeatmap)
aver_peaks <- AverageExpression(atac_obj_assign, features = cellType.DARs$gene, assays = "Peaks")
aver_peaks <- as.data.frame(scale(aver_peaks$Peaks))


#color set
cols = c("#edc951","#eb6841","#86AA7D","#00a0b0","#CF9546", "#69B7CE","#A4B7E1","#C67052")
names(cols) <- unique(atac_obj_assign$celltype)

source('./ks_Heatmap')#ks_Heatmap是KS改写函数，原创函数合集，请先加载
ks_Heatmap(mat = aver_peaks,
           data_scale =F,
           Order_col = colnames(aver_peaks),
           legendTitle = "Z-score",
           point_size = 5,
           heat_col = c('#e0f3db','#a8ddb5','#4eb3d3','#0868ac','#084081'),
           TitlePosition = "leftcenter-rot",
           legend_at = c(-1,0,1,2,3),
           legend_Lab = c(-1,0,1,2,3),
           column_names_gp = gpar(fontsize = 6),
           row_names_gp = gpar(fontsize = 6),
           # customRowLabel=genes,
           colanno_color = cols,
           rowAnn = F)

#这里我们展示了region，其实region和gene可以结合展示
anno_region = c("chr5-180639691-180640604","chr2-231370918-231371353","chr10-96447897-96448446",
                "chr17-40542123-40543350","chr4-1200864-1202521","chr14-101721781-101722629",
                "chr6-72787305-72788486","chr3-194639877-194640796","chr18-7370379-7371260")

ks_Heatmap(mat = aver_peaks,
           data_scale =F,
           Order_col = colnames(aver_peaks),
           legendTitle = "Z-score",
           point_size = 5,
           heat_col = c('#e0f3db','#a8ddb5','#4eb3d3','#0868ac','#084081'),
           TitlePosition = "leftcenter-rot",
           legend_at = c(-1,0,1,2,3),
           legend_Lab = c(-1,0,1,2,3),
           column_names_gp = gpar(fontsize = 6),
           row_names_gp = gpar(fontsize = 6),
           customRowLabel=anno_region,
           colanno_color = cols,
           rowAnn = F)


#======================================================================================
#CoveragePlot基本可视化

#Plot Tn5 insertion frequency over a region
#color set
cols = c("#edc951","#eb6841","#86AA7D","#00a0b0","#CF9546", "#69B7CE","#A4B7E1","#C67052")
names(cols) <- unique(atac_obj_assign$celltype)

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


#===========================================================================================
#peak annotation
## loading packages
library(ChIPseeker)#ChIPseeker for ChIP peak Annotation, Comparison, and Visualization
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
library(clusterProfiler)
library(org.Hs.eg.db)


#annotated all peaks
celltype.dar.gr <- StringToGRanges(unique(rownames(atac))) 
dar.Anno <- annotatePeak(celltype.dar.gr, tssRegion=c(-3000, 3000), TxDb = txdb, annoDb="org.Hs.eg.db")

plotAnnoPie(dar.Anno)
plotAnnoBar(dar.Anno)
vennpie(dar.Anno) #some annotation overlap
upsetplot(dar.Anno, vennpie=TRUE)


#annotated the cell-type specific peaks
#提取每种celltype特异的peaks and StringToGRanges
idents <- unique(cellType.DARs$cluster)
cellType.gr.list <- lapply(idents, function(x){
  idx <- which(cellType.DARs$cluster == x)
  gr <- StringToGRanges(cellType.DARs$gene[idx])})
names(cellType.gr.list) <- idents

DAR.anno.list <- lapply(cellType.gr.list, function(x){
  DAR.cell <- annotatePeak(x, tssRegion=c(-3000, 3000), TxDb = txdb, annoDb="org.Hs.eg.db")
  return(DAR.cell)
})


#Visualize distribution of TF-binding loci relative to TSS
plotAnnoBar(DAR.anno.list)
plotDistToTSS(DAR.anno.list)

