
setwd('/Users/ks_ts/Documents/KS_TS/signac_scATAC/scATAC_signac/')
#2024-12-11
#======================================================================================
#                    Signac单细胞ATAC数据分析
#======================================================================================
#加载相关R包
library(Signac)
library(Seurat)
library(ggplot2)
library(dplyr)
library(harmony)
library(hdf5r)
library(GenomeInfoDb)
#scATAC分析分析有很多工具，最常见的有Signac、ArchR和snapATAC，参照高分文章使用频率
#这里我们介绍Siganc，这个包是由seurat团队开发的，如果我们上手过seurat，那么signac也会很顺手，
#这也是为什么我们要详细介绍signac的原因。ArchR也很好，但是有很多人反应不熟悉格式，初次使用很吃力。

#======================================================================================
#==================1、加载数据 & creat object==========================================
#======================================================================================
#既然signac和seurat分析类似，那么在数据读取方面也是相似的
#目前比较好的scATAC测序平台是10X，而且可以scRNA和scATAC一起测序
#以下是10x cellranger-atac上游分析得到的结果，与后续下游分析相关
#看格式就知道和seurat一样
#signac输入的数据需要3个：
#第一是：表达矩阵，也有三个标准文件，只不过对于scATAC就是peak矩阵，矩阵也可以读取filtered_peak_bc_matrix.h5.h5文件
#第二是：fragments.tsv.gz | fragments.tsv.gz.tbi，这是ATAC分析的一个关键文件，是所有cell中片段信息文件，是最大的，一般G起步。
#第三个是singlecell.csv或者per_barcode_metrics.csv（前者可能是大部分遇到的），是细胞metadata，用于质控

# drwxr-xr-x  5 ks_ts  staff   160B Dec  4 19:57 filtered_peak_bc_matrix
# -rw-r--r--  1 ks_ts  staff    38M Dec  4 19:58 filtered_peak_bc_matrix.h5
# drwxr-xr-x  5 ks_ts  staff   160B Dec  4 19:57 filtered_tf_bc_matrix
# -rw-r--r--  1 ks_ts  staff   4.5M Dec  4 19:58 filtered_tf_bc_matrix.h5
# -rw-r--r--  1 ks_ts  staff   1.5G Dec  4 21:00 fragments.tsv.gz
# -rw-r--r--  1 ks_ts  staff   995K Dec  4 19:58 fragments.tsv.gz.tbi
# -rw-r--r--  1 ks_ts  staff   9.0M Dec  4 19:57 peak_annotation.tsv
# -rw-r--r--  1 ks_ts  staff    33M Dec  4 19:58 peak_motif_mapping.bed
# -rw-r--r--  1 ks_ts  staff   3.9M Dec  4 19:57 peaks.bed
# -rw-r--r--  1 ks_ts  staff   7.3M Dec  4 19:59 possorted_bam.bam.bai
# drwxr-xr-x  5 ks_ts  staff   160B Dec  4 19:58 raw_peak_bc_matrix
# -rw-r--r--  1 ks_ts  staff    51M Dec  4 19:59 raw_peak_bc_matrix.h5
# -rw-r--r--  1 ks_ts  staff    27M Dec  4 19:58 singlecell.csv
# -rw-r--r--  1 ks_ts  staff   1.1K Dec  4 19:58 summary.csv
# -rw-r--r--  1 ks_ts  staff    29K Dec  4 19:57 summary.json
# -rw-r--r--  1 ks_ts  staff   2.7M Dec  4 19:57 web_summary.html

#为了方便，这里我们读取矩阵的时候读那个.h5文件
HC.counts <- Read10X_h5('./SRR_HC/outs/filtered_peak_bc_matrix.h5')
HC.meta <- read.table(file = "./SRR_HC/outs/singlecell.csv",
                      stringsAsFactors = FALSE,
                      sep = ",",
                      header = TRUE,
                      row.names = 1)[-1, ]
HC.meta <- HC.meta[HC.meta$passed_filters > 500, ]#对于低计数的cell进行过滤
HC.frag <- CreateChromatinAssay(counts = HC.counts,sep = c(":", "-"),
                                fragments = "./SRR_HC/outs/fragments.tsv.gz",
                                min.cells = 10,min.features = 200)#create fragment objects
HC <- CreateSeuratObject(counts = HC.frag,assay = "peaks",meta.data = HC.meta, project = 'HC')#to seurat obj

#以上我们就完成了一个样本的数据读入并进行了当初指控，创建了seurat obj
#那么在数据读取方面，可能还存在其他情况，比如数据不是自己测序的，需要从公共数据库得到
#一般公共数据库会提供cellranger-atct分析后的fragments.tsv.gz | fragments.tsv.gz.tbi文件
#如果没有提供filtered_peak_bc_matrix.h5，那么我们就从三个文件入手

#来源于signac官网
# counts <- Matrix::readMM("filtered_peak_bc_matrix/matrix.mtx")
# barcodes <- readLines("filtered_peak_bc_matrix/barcodes.tsv")
# peaks <- read.table("filtered_peak_bc_matrix/peaks.bed", sep="\t")
# peaknames <- paste(peaks$V1, peaks$V2, peaks$V3, sep="-")
# 
# colnames(counts) <- barcodes
# rownames(counts) <- peaknames

#如果既没有filtered_peak_bc_matrix.h5，也没有三个文件，只有fragments.tsv.gz也可以创建矩阵
# total_counts <- CountFragments('./SRR_HC/outs/fragments.tsv.gz')
# barcodes <- total_counts[total_counts$frequency_count > 500, ]$CB
# frags <- CreateFragmentObject(path = './SRR_HC/outs/fragments.tsv.gz', cells = barcodes)
# peaks <- CallPeaks(frags, macs2.path = "/Users/aaa/Library/Python/3.9/bin/macs2")
# counts <- FeatureMatrix(fragments = frags, features = peaks, cells = barcodes)# Quantify fragments in each peak

#读入其余两个样本文件
#load AA group
AA.counts <- Read10X_h5('./SRR_AA/outs/filtered_peak_bc_matrix.h5')
AA.meta <- read.table(file = "./SRR_AA/outs/singlecell.csv",
                      stringsAsFactors = FALSE,
                      sep = ",",
                      header = TRUE,
                      row.names = 1)[-1, ]
AA.meta <- AA.meta[AA.meta$passed_filters > 500, ]#对于低计数的cell进行过滤
AA.frag <- CreateChromatinAssay(counts = AA.counts,sep = c(":", "-"),
                                fragments = "./SRR_AA/outs/fragments.tsv.gz",
                                min.cells = 10,min.features = 200)#create fragment objects
AA <- CreateSeuratObject(counts = AA.frag,assay = "peaks",meta.data = AA.meta, project = 'AA')#to seurat obj


#load SD group
SD.counts <- Read10X_h5('./SRR_SD/outs/filtered_peak_bc_matrix.h5')
SD.meta <- read.table(file = "./SRR_SD/outs/singlecell.csv",
                      stringsAsFactors = FALSE,
                      sep = ",",
                      header = TRUE,
                      row.names = 1)[-1, ]
SD.meta <- SD.meta[SD.meta$passed_filters > 500, ]#对于低计数的cell进行过滤
SD.frag <- CreateChromatinAssay(counts = SD.counts,sep = c(":", "-"),
                                fragments = "./SRR_SD/outs/fragments.tsv.gz",
                                min.cells = 10,min.features = 200)#create fragment objects
SD <- CreateSeuratObject(counts = SD.frag,assay = "peaks",meta.data = SD.meta, project = 'SD')#to seurat obj

#======================================================================================
#=====================2、添加基因组注释================================================
#======================================================================================
granges(HC)
# GRanges object with 170827 ranges and 0 metadata columns:
#   seqnames        ranges strand
# <Rle>     <IRanges>  <Rle>
#   [1]       chr1 629474-630381      *
#   [2]       chr1 633581-634476      *
#   [3]       chr1 778268-779188      *
#   [4]       chr1 816903-817798      *
#   [5]       chr1 819473-820427      *
#   ...        ...           ...    ...
# [170823] GL000219.1   50733-51595      *
#   [170824] GL000219.1  99273-100155      *
#   [170825] GL000219.1 165071-165956      *
#   [170826] GL000219.1 168659-169301      *
#   [170827] KI270713.1   21470-22359      *
#   -------
#   seqinfo: 28 sequences from an unspecified genome; no seqlengths

#可以看到，features的基因组范围，前面表示染色体的部分，有些不是标准的chr，也就是EnsDb.Hsapiens.v86种没有
#而是，chromosome scaffolds，e.g. (KI270713.1)，所以去除一下
HC <- HC[as.vector(seqnames(granges(HC)) %in% standardChromosomes(granges(HC))), ]
AA <- AA[as.vector(seqnames(granges(AA)) %in% standardChromosomes(granges(AA))), ]
SD <- SD[as.vector(seqnames(granges(SD)) %in% standardChromosomes(granges(SD))), ]

#添加基因组注释
# extract gene annotations from EnsDb
# 基因和基因组注释信息是后续计算TSS富集得分，核小体含量和基因活跃度得分所必需的。
# 同样，你得保证这里选择的基因组版本得和你上游数据处理时用到的基因组版本一致。
library(AnnotationHub)
ah <- AnnotationHub()
query(ah, "EnsDb.Hsapiens.v98")#Search for the Ensembl 98 EnsDb for Homo sapiens on AnnotationHub
ensdb_v98 <- ah[["AH75011"]]#这个版本的注释文件可以保存一下，如果后续其他数据分析还用得到的话
# save(ensdb_v98, file = 'ensdb_v98.RData')
annotations <- GetGRangesFromEnsDb(ensdb = ensdb_v98)
# annotation1 <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevels(annotations) <- paste0('chr', seqlevels(annotations))
genome(annotations) <- "hg38"

# add the gene information to the object
Annotation(HC) <- annotations
Annotation(AA) <- annotations
Annotation(SD) <- annotations

save(AA,HC,SD, file = 'sig_atac.RData')
#======================================================================================
#=====================3、数据指控======================================================
#======================================================================================
#与scRNA一样，scATAC数据也需要进行类似的质控，只不过指控指标不一样
#需要注意的是，质控的标准不是唯一的，是需要根据自己实际的生物学数据进行设定调整
#一般来说，我们需要关注的质控指标有以下几点：

#@1:Nucleosome banding pattern：这个对应于ArchR里面的fragment size distribution，检测到的DNA
#片段分布，理想情况下，片段分布是在200bp以下有一个明显的峰值，每隔约10.5bp就有一个小齿，对应
#DNA螺旋一周的间距。如果没有明显的峰值，可能细胞不是很好或者染色体结构差导致的。
#这个指标signac对每个细胞进行计算，并量化单核小体和无核小体片段的比例（以nucleosome_signal表示）。

#@2:TSS富集分数：TSS指的是转录起始位点，ENCODE项目提供富集分数的定义是TSS为中心的片段与TSS翼区域的片段的比率。
#具体的意义可以参照官网，这里我们需要知道的是较差的ATAC实验，例如实验富集较差，么有得到较多的
#片段覆盖，或者一些低质量/死细胞，TSS分数会较低。

#@3:Total number of fragments in peaks: 一个细胞中所有的fragment总数，细胞测序深度/复杂度的衡量标准。
#由于测序深度较低，细胞中可能只有很少的读数，因此可能需要将其排除在外。细胞中读数极高的情况可能代表着双细胞或者其他。

#@4:Fraction of fragments in peaks:它代表细胞中所有片段中落在ATAC-seq峰值区域（染色质开放区域）的比例
#值较低的细胞通常代表低质量细胞或技术性噪音，应该被移除。请注意，此值可能会因使用的峰值集而敏感。

#@5:基因组黑名单区域reads比率: ENCODE项目提供了一个黑名单区域列表，代表与伪信号经常相关的reads。
#与峰值区域的reads相比，将大量reads映射到这些区域的细胞通常代表技术性问题导致的伪信号，应予以删除。
#Signac包包含了人类（hg19和hg38）、小鼠（mm9和mm10）、果蝇（dm3和dm6）和线虫（ce10和ce11）的ENCODE黑名单区域。
#我们前面读入的cellrang-atac结果中样本的singlecell.csv中，就提供了每个barcode基因组黑名单区域的fragment


###note note note
#最后三个指标可以从CellRanger的输出中获得（就是那个singlecell.csv metadata中计算好了）
#如果没有这个metadata，也是可以计算得到的，这也对应的如果你需要分析的公共数据库只有fragment文件，也是可以进signac分析

#接下来计算质控指标
atac = list(HC,AA,SD)
names(atac) <- c("HC","AA","SD")

#计算nucleosome signal score，TSS enrichment score
#add fraction of reads in peaks,# add blacklist ratio
for(i in seq_along(atac)){
  
  atac[[i]] <- NucleosomeSignal(object = atac[[i]])
  atac[[i]] <- TSSEnrichment(object = atac[[i]])
  atac[[i]]$pct_reads_in_peaks <- atac[[i]]$peak_region_fragments / atac[[i]]$passed_filters * 100
  atac[[i]]$blacklist_ratio <- FractionCountsInRegion(object = atac[[i]], assay = 'peaks',regions = blacklist_hg38_unified)
  
}

#plot一下nCount_peaks和TSS.enrichment密度图，并且展示5%，10%，90%，95%百分位上的数值，可以作为质控参考
DensityScatter(atac[["HC"]], x = 'nCount_peaks', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)
DensityScatter(atac[["AA"]], x = 'nCount_peaks', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)
DensityScatter(atac[["SD"]], x = 'nCount_peaks', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)


#按照nucleosome_signal高低对细胞进行分组，并plot不同fragment频率分布图，也可以作为质控参考
for(i in seq_along(atac)){
  atac[[i]]$nucleosome_group <- ifelse(atac[[i]]$nucleosome_signal > 5, 'NS > 5', 'NS <5')
}

FragmentHistogram(object = atac[["HC"]], group.by = 'nucleosome_group')
FragmentHistogram(object = atac[["AA"]], group.by = 'nucleosome_group')
FragmentHistogram(object = atac[["SD"]], group.by = 'nucleosome_group')


#plot Vlnplot
VlnPlot(object = atac[["SD"]],
        features = c('peak_region_fragments', 'TSS.enrichment', 'blacklist_ratio', 'nucleosome_signal', 'pct_reads_in_peaks'),
        pt.size = 0.1,
        ncol = 5)



#QC
for(i in seq_along(atac)){
  
  atac[[i]] <- subset(x = atac[[i]],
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
for (i in seq_along(atac)) {
  
  df <- data.frame("nFrags"=log10(atac[[i]]$nCount_peaks),"TSSEnrichment" = atac[[i]]$TSS.enrichment)
  p <- ggPoint(
    x = df[,1],
    y = df[,2],
    colorDensity = TRUE,
    continuousSet = "sambaNight",
    xlabel = "Log10(Unique Fragments)",
    ylabel = "TSS Enrichment")+ 
    geom_hline(yintercept = 3, lty = "dashed") + 
    geom_vline(xintercept = log10(min(atac[[i]]$nCount_peaks)), lty = "dashed")+
    ggtitle(paste0(names(atac)[i],"\n","Cells Pass Filter =",ncol(atac[[i]])))
  
  densityplot_list[[i]] <- p
}


plot_grid(densityplot_list[[1]], densityplot_list[[2]],densityplot_list[[3]],ncol = 3)


#fragment频率分布图
fix(FragmentHistogram)
FragmentHistogram(object = atac[["HC"]], mycols = "#2488F0")+ggtitle("HC")+
FragmentHistogram(object = atac[["AA"]], mycols = "#51127CFF")+ggtitle("AA")+
FragmentHistogram(object = atac[["SD"]], mycols = "#B51F29")+ggtitle("SD")


#======================================================================================
#=====================4、降维聚类======================================================
#======================================================================================
#作为与scRNA类似的操作流程，需要先对scATAC数据进行归一化处理，单细胞ATAC采取的是log(TF-IDF) 标准化，简称文档频率法。
#与scRNA一样，需要对数据进行降为处理，与scRNA相比，scATAC数据更加稀疏，所以降维采用LSI方法。
#LSI：潜在语义索引(Latent Semantic Indexing,简称LSI)，是一种简单实用的主题模型。LSI是基于奇异值分解（SVD）的方法来得到文本的主题的。

#Normalization（RunTFIDF函数执行）：Signac执行术语频率逆文档频率（TF-IDF）归一化。这是一个两步的归一化过程，既可以对细胞间进行归一化，以纠正细胞测序深度的差异，也可以对峰间进行归一化，从而为更罕见的峰提供更高的值。
#Feature selection（FindTopFeatures函数执行）: 类似于scRNA的高变基因选择，但却不能按照那种方式选择，可以选择仅使用前n%的特征（峰值）进行降维，或者使用FindTopFeatures()函数删除在少于n个细胞中出现的特征。
#FindTopFeatures函数有个参数min.cutoff，例如设置为“q75”则表示使用前25%的所有峰值，官网演示用的是q0，也就是使用所有的峰值，但是他也提到，结果与q75相似，而且q75更快！
#min.cutoff也可以设置为整数，例如，设置为10表示包括在VariableFeatures集合中总计数为>10的特性。

#Dimension reduction:降维用上面选择的特征（峰值）对TD-IDF矩阵进行奇异值分解（SVD）。这类似于scRNA步骤的PCA
for(i in seq_along(atac)){
  
  atac[[i]] <- RunTFIDF(atac[[i]])#归一化处理
  atac[[i]] <- FindTopFeatures(atac[[i]], min.cutoff = 'q5')#特征值选择，对应scRNA就是高变基因
  atac[[i]] <- RunSVD(atac[[i]])
  
}


#DepthCor(atac[["SD"]],n=50)
#DepthCor可以可视化LSI（理解为主成分吧）与测序深度的相关性，用来衡量两者之间相互影响的程度。
#一般情况下，可以看到，第一LSI与测序深度相关性极强，也就说它主要体现的是测序深度的差异，而不是细胞本身的差异
#而我们将维聚类、区分celltype需要根据细胞类型特异性峰可及性，而不需要根据它们的总测序深度将细胞分组在一起
#所以下游分析的时候dims一般从2开始选择

#Non-linear dimension reduction and clustering
for(i in seq_along(atac)){
  
  atac[[i]] <- RunUMAP(object = atac[[i]], reduction = 'lsi', dims = 2:30)
  atac[[i]] <- FindNeighbors(object = atac[[i]], reduction = 'lsi', dims = 2:30)
  atac[[i]] <- FindClusters(object = atac[[i]], verbose = FALSE, algorithm = 3, resolution = 0.8)#resolution也可以多设置，自行调整
  
}


DimPlot(atac[['HC']], label = T)+ggtitle('HC')+
DimPlot(atac[['AA']], label = T)+ggtitle('AA')+
DimPlot(atac[['SD']], label = T)+ggtitle('SD')


#add gene activity matrix
#如果是scRNA，接下来我们就可以找marker基因，注释celltype了，而atac的数据很难识别，atac测序得到的是染色体开放区域，因为对非编码基因组区域的功能作用的了解远远少于对蛋白质编码区域（基因）的了解。
#因此可以尝试通过评估与基因相关的染色质可及性来量化基因组中每个基因的活性，并从scATAC-seq数据中创建新的基因活性测定方法。
#步骤很多，大概就是提取基因坐标并将其扩展到包括2kb上游区域（因为启动子可及性通常与基因表达相关）。然后，使用FeatureMatrix（）函数计算映射到每个区域的每个单元的片段数量。
#这些分析步骤由GeneActivity函数完成。得到的就是一个矩阵.行是基因，列是细胞。

gene.activities <- list()
for(i in seq_along(atac)){
  gene.activities[[i]] <- GeneActivity(atac[[i]])
}

#将ene activity matrix添加到seurat，添加一个新的assay RNA。
for(i in seq_along(atac)){

  atac[[i]][['RNA']] <- CreateAssayObject(counts = gene.activities[[i]])
  atac[[i]] <- NormalizeData(object = atac[[i]],assay = 'RNA',normalization.method = 'LogNormalize',scale.factor = median(atac[[i]]$nCount_RNA))
  
  
}


# DefaultAssay(atac[['AA']]) <- 'RNA'
# 
# FeaturePlot(
#   object = atac[['AA']],
#   features = c("TPM1", "TAGLN", "MYL9"),
#   pt.size = 0.5,
#   ncol = 2
# )











