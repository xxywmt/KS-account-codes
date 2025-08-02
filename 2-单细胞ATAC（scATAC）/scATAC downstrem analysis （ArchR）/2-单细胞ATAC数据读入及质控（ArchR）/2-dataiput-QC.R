#=====================================================================================
#      ___      .______        ______  __    __  .______      
#     /   \     |   _  \      /      ||  |  |  | |   _  \     
#    /  ^  \    |  |_)  |    |  ,----'|  |__|  | |  |_)  |    
#   /  /_\  \   |      /     |  |     |   __   | |      /     
#  /  _____  \  |  |\  \\___ |  `----.|  |  |  | |  |\  \\___.
# /__/     \__\ | _| `._____| \______||__|  |__| | _| `._____|
#====================================================================================
#-----------------------单细胞ATAC分析---ArchR
#=====================================================================================
#为啥用ArchR包进行分析？
#其实用于单细胞ATAC分析的包和方法有很多，但是没必要每一个都去试一下，掌握一个就可以了
#我这里之所以选择ArchR，是因为2022、2023很多SCI文章里面用这个包分析的，所以就用这个了，这个
#包的优点也有很多，感兴趣的可以去好好阅读以下他的文章(发表在nature genetic）：
#文章链接：https://www.nature.com/articles/s41588-021-00790-6
#github：https://github.com/GreenleafLab/ArchR

#===================================1、安装加载相关包========================================
devtools::install_github("GreenleafLab/ArchR", ref="master", repos = BiocManager::repositories())
library(ArchR)
ArchR::installExtraPackages()#安装一些默认情况下没有安装的依赖包
#加载相关R包
library(pheatmap)
library(Rsamtools)
library(scran)
library(scater)
library(dplyr)
library(Seurat)
library(patchwork)
library(SingleCellExperiment)
library(ComplexHeatmap)
library(ggplot2)
library(stringr)
BiocManager::install('EnsDb.Hsapiens.v86')
library(EnsDb.Hsapiens.v86)
library(viridis)

addArchRGenome("hg19")#设置基因组（人hg19）
# 基因和基因组注释信息是后续计算TSS富集得分，核小体含量和基因活跃度得分所必需的。
# 同样，你得保证这里选择的基因组版本得和你上游数据处理时用到的基因组版本一致。

# addArchRGenome("hg38")#设置基因组（人hg38）
# addArchRGenome("mm10")#小鼠
addArchRThreads(threads = 10)#设置线程、根据自己电脑实际情况


#=============================2、创建Arrow文件======================================
setwd('/home/tq_ziv/data_analysis/scATAC/scATAC/ATAC_analysis/')#设置文件路径
#input文件路径,只需要样本的atac_fragments.tsv.gz文件
input.file.list = c('/home/tq_ziv/data_analysis/scATAC/scATAC/Y6/Y6_fragments.tsv.gz',
                    '/home/tq_ziv/data_analysis/scATAC/scATAC/Y16/Y16_fragments.tsv.gz',
                    '/home/tq_ziv/data_analysis/scATAC/scATAC/Y25/Y25_fragments.tsv.gz')
#设置样本名，相当于seurat中orig.ident。
sampleNames = c("Y6","Y16","Y25")

#创建Arrow文件
ArrowFiles <- createArrowFiles(inputFiles = input.file.list,
                               sampleNames = sampleNames,
                               minTSS = 4, #默认值这里有过滤，自行设置，不宜太高
                               minFrags = 1000,
                               addTileMat = TRUE,
                               addGeneScoreMat = TRUE,
                               excludeChr = c("chrM", "chrY", "chrX"))

#运行完之后，在你设置的工作路径下，会出现几个文件
#第1个是QualityControl，里面存储了每个样本的QC情况
#第2个是ArrowFiles，就是你创建的ArrowFiles
#第3个是ArchRlogs，ArchR运行日志


#=============================3、双细胞评分计算======================================
#双细胞评分计算
doubScores <- addDoubletScores(input = ArrowFiles,
                               k = 20, #Refers to how many cells near a "pseudo-doublet" to count.
                               knnMethod = "UMAP",
                               useMatrix = "TileMatrix",
                               nTrials=5,
                               LSIMethod = 1,
                               scaleDims = F,
                               corCutOff = 0.75,
                               UMAPParams = list(n_neighbors =30, 
                                                 min_dist = 0.3, 
                                                 metric = "cosine", 
                                                 verbose =T))
#大多数用的默认值，k、UMAPParams等自行调整

#=============================4、构建ArchRProject======================================

#构建ArchRProject
projncov <- ArchRProject(ArrowFiles = ArrowFiles,
                         outputDirectory = "ATAC_out", #结果存储文件夹
                         copyArrows = TRUE) #建议使用T，保存arrows副本

table(projncov@cellColData$Sample)#查看每个样本细胞数
# Y16   Y25    Y6 
# 7683 12382  3109 

#一些质控作图，这里只是演示一下。
#这些都是最基本的
#山脊图
p1 <- plotGroups(ArchRProj = projncov, groupBy = "Sample", 
                 colorBy = "cellColData", name = "TSSEnrichment",plotAs = "ridges")
#小提琴图
p2 <- plotGroups(ArchRProj = projncov, groupBy = "Sample", 
                 colorBy = "cellColData", name = "TSSEnrichment",
                 plotAs = "violin", alpha = 0.4, addBoxPlot = TRUE)
#log10的山脊图
p3 <- plotGroups( ArchRProj = projncov, groupBy = "Sample", 
                  colorBy = "cellColData", name = "log10(nFrags)",
                  plotAs = "ridges")
#log10的山脊图
p4 <- plotGroups(ArchRProj = projncov, groupBy = "Sample", 
                 colorBy = "cellColData", name = "log10(nFrags)",
                 plotAs = "violin", alpha = 0.4, addBoxPlot = TRUE)

#多个图保存在一个pdf文件，文件保存在我们创建ArchRProject是设置的outputDirectory
plotPDF(p1, p2, p3, p4, name = "QC-Sample-Statistics.pdf", 
        ArchRProj = projncov, addDOC = FALSE, width = 4, height = 4)



#=============================4.1、数据操作======================================

#ArchR对象一些操作学习
#ArchR对象可以理解为seurat object，对象中存储了很多信息，查看使用$符号

#第一操作学习：提取细胞
#根据细胞名称提取,例如提取某个分组的数据,只需要知道cell id就可以提取了
idxSample <- BiocGenerics::which(projncov$Sample %in% "Y6")
cellsSample <- projncov$cellNames[idxSample]
Y6_atac <- projncov[cellsSample, ]
table(Y6_atac$Sample)
# Y6 
# 3109

# 根据一些阈值，例如TSS>10的细胞提取
idxPass <- which(projncov$TSSEnrichment >= 10)
cellsPass <- projncov$cellNames[idxPass]
Pass_projncov <-  projncov[cellsPass, ]


#第二个操作学习：增加数据，类似于seurat中增加meta信息
#使用getCellColData获得的矩阵就类似于metadata
head(getCellColData(projncov))
head(getCellColData(Y6_atac))
#直接添加，其他的添加可以按照samplenames设置
Y6_atac$stage <- "year6"


#第三操作学习---做QC图，但在构建ArchR对象的时候默认作图了
#如果要自己做密度图或者后续质控后展示效果，我们可以自行作图，修改一些信息，ggplot添加
#分别提取样本做QC图，这里演示密度图
sampleNames = c("Y6","Y16","Y25")
QC_plot <- list()
for(i in 1:3){
  
  sc <- projncov[projncov$Sample == sampleNames[i]]#例如提取了Y6这个样本的ArchRproject
  df <- getCellColData(sc, select = c("nFrags", "TSSEnrichment"))
  df <- data.frame("nFrags"=log10(df$nFrags),"TSSEnrichment" = df$TSSEnrichment)
  
  p <- ggPoint(
    x = df[,1],
    y = df[,2],
    colorDensity = TRUE,
    continuousSet = "sambaNight",
    xlabel = "Log10 Unique Fragments",
    ylabel = "TSS Enrichment",
    xlim = c(log10(500), quantile(df[,1], probs = 0.99)),
    ylim = c(0, quantile(df[,2], probs = 0.99))
  ) + geom_hline(yintercept = 4, lty = "dashed") + 
    geom_vline(xintercept = 3, lty = "dashed")+
    ggtitle(sampleNames[i])
  
  QC_plot[[i]] <- p 
  
}


p = CombinePlots(QC_plot, ncol = 3)
#保存
plotPDF(p, name = "QC-Sample-density.pdf", 
        ArchRProj = projncov, addDOC = FALSE, width = 12, height = 6)



#第四个操作学习---绘制样本基本信息，类似于seurat中的小提琴图展示count/feature/mito
#山脊图
p1 <- plotGroups(ArchRProj = projncov,
                 groupBy = "Sample",
                 colorBy = "cellColData",
                 name = "TSSEnrichment",
                 plotAs = "ridges") 
p1

#小提琴图
p2 <- plotGroups(ArchRProj = projncov,
                 groupBy = "Sample",
                 colorBy = "cellColData",
                 name = "TSSEnrichment",
                 plotAs = "violin",
                 alpha = 0.4,
                 addBoxPlot = TRUE)
p2


#第五个操作学习---绘制样本的TSS富集谱和Fragment大小分布
#ArchR作图函数可结合ggplot修饰修改，和seurat感觉类似
p3 <- plotFragmentSizes(ArchRProj = projncov)+
  ggtitle("Fragment Size Histogram")

p4 <- plotTSSEnrichment(ArchRProj = projncov)+
  ggtitle("TSS Enrichment")

plotPDF(p3,p4, name = "QC-Sample-FragSizes-TSSProfile.pdf", 
        ArchRProj = projncov, addDOC = FALSE, width = 5, height = 5)


#第六个操作学习---添加meta信息
#因为我这里演示样本很少，只有三个，所以我们构建一个dataframe用来添加meta
#如果是多样本，可以在excel中整理好信息读入，然后添加meta
atac_samples <- data.frame(Sample= c("Y6","Y16","Y25"),
                           Age = c("6","16","25"),
                           Sex = c("F", "F", "M"))
#age是数值
projncov$Age <- as.numeric(atac_samples$Age[match(projncov$Sample, atac_samples$Sample)])
projncov$Sex <- atac_samples$Sex[match(projncov$Sample, atac_samples$Sample)]


#第七个操作学习---projncov数据保存和load
#保存对象
saveArchRProject(ArchRProj = projncov, outputDirectory = "./", load = FALSE)
projncov <- loadArchRProject("projncov")


#================================5、remove doublets and low quality====================================
#开始质控：我们这里分为两步，一步是remove双细胞，一步是过滤离群的TSS
#一般文献中只进行了双细胞的去除，至于过滤我们可以看后续效果认定

#过滤双细胞------------------------------------------------------------
proj.filter <- filterDoublets(projncov)
# Filtering 2219 cells from ArchRProject!
# Y16 : 590 of 7683 (7.7%)
# Y25 : 1533 of 12382 (12.4%)
# Y6 : 96 of 3109 (3.1%)
table(proj.filter@cellColData$Sample)#查看每个样本细胞数
# Y16   Y25    Y6 
# 7093 10849  3013 


#filter TSS ---------------------------------------------------------
#这里使用scuttle包
library(scuttle)
tss_outliers <- list()
tss_outliers_names <- list()
for(i in 1:length(sampleNames)){
  
  sample_i <- sampleNames[i]
  tss_enrich <- proj.filter$TSSEnrichment[proj.filter$Sample==sample_i]
  tss_outliers[[sample_i]] <- isOutlier(tss_enrich, nmads=1,  type="lower")
  tss_outliers_names[[sample_i]] <- 
    proj.filter$cellNames[proj.filter$Sample==sample_i][tss_outliers[[sample_i]]]
}

lower_threshold <- sapply(tss_outliers, function(x) attr(x, "thresholds")[1])
filter_tss <- sapply(tss_outliers, function(x) sum(x))

tss_outliers_names <- unlist(tss_outliers_names)
proj.filter <- proj.filter[!proj.filter$cellNames %in% tss_outliers_names,]

table(proj.filter$Sample)
# Y16   Y25    Y6 
# 6861 10849  3013


#QC filter后作图----------------------------------------------------------
#这些图就可以放在文章的附图里面了
p5 <- plotFragmentSizes(ArchRProj = proj.filter)+
  ggtitle("Fragment Size Histogram")


p6 <- plotTSSEnrichment(ArchRProj = proj.filter)+
  ggtitle("TSS Enrichment")

plotPDF(p5,p6, name = "QC-Sample-FragSizes-TSSProfile_filter.pdf", ArchRProj = proj.filter, addDOC = FALSE, width = 5, height = 5)

###密度图
filterSample_cellNum <- table(proj.filter$Sample)#过滤后样本数
sampleplot_list <- list()
for (i in 1:length(sampleNames)) {
  proj.i <- proj.filter[proj.filter$Sample == sampleNames[i]]#提取每个样本ArchRproject做密度图
  
  p <- ggPoint(
    x = log10(proj.i$nFrags),
    y = proj.i$TSSEnrichment,
    colorDensity = TRUE,
    continuousSet = "sambaNight",
    xlabel = "Log10(Unique Fragments)",
    ylabel = "TSS Enrichment")+ 
    geom_hline(yintercept = 4, lty = "dashed") + 
    geom_vline(xintercept = 3, lty = "dashed")+
    ggtitle(paste0(sampleNames[i],"\n","Cells Pass Filter =",filterSample_cellNum[[i]]))
  
  sampleplot_list[[i]] <- p
}


plotPDF(sampleplot_list[[1]], sampleplot_list[[2]],
        sampleplot_list[[3]], 
        name = "QC-Sample-TSSenrich-Frag_filter.pdf", 
        ArchRProj = proj.filter, addDOC = FALSE, width = 5, height = 5)