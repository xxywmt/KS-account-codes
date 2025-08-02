
#=================================================================================
## Cis-coaccessibility networks generation with cicero
#=================================================================================


#先·安装包，我没有monocle3/cicero，现装
BiocManager::install(c('BiocGenerics', 'DelayedArray', 'DelayedMatrixStats',
                       'limma', 'lme4', 'S4Vectors', 'SingleCellExperiment',
                       'SummarizedExperiment', 'batchelor', 'HDF5Array',
                       'terra', 'ggrastr'))
devtools::install_github('cole-trapnell-lab/monocle3')
devtools::install_github("cole-trapnell-lab/cicero-release", ref = "monocle3")
remotes::install_github('satijalab/seurat-wrappers')

library(Signac)
library(Seurat)
library(SeuratWrappers)
library(ggplot2)
library(patchwork)
library(dplyr)
library(cicero)

load("./scATAC_signac/atac_obj_assign_motif_chrom.RData")

#=================================================================================
#创建CellDataSet format and make the cicero object

DefaultAssay(atac_obj_assign) <- 'ATAC'
Idents(atac_obj_assign) <- 'celltype'

#构建obj也是很简单，一个函数搞定，将seurat转化为monocle3 cds obj
atac.cds <- as.cell_data_set(x = atac_obj_assign)
atac.cicero <- make_cicero_cds(atac.cds, reduced_coordinates = reducedDims(atac.cds)$UMAP)

#=================================================================================
#Find Cicero connections
#这里需要注意，需要使用seqlengths从Seurat obj获取染色体size，如果在前面构建CreateChromatinAssay
#的时候，没有添加参数genome，那么这里seqlengths得到的结果就是NULL。不用担心，可以通过其他路径获取。
#可以再返回去构建一个seurat obj，只需要CreateChromatinAssay的时候添加genome，然后就可以seqlengths获取
#也可以去UCSC网站下载需要物种的：https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes

# get the chromosome sizes from the Seurat object,我们这里为了演示，速度快，只选择部分染色体分析
genome <- seqlengths(atac_obj_assign)
genome.df <- data.frame("chr" = names(genome), "length" = genome)
genome.df <- genome.df[1:22,]

#Run cicero,这个运行会费点时间，得到的是一个dataframe，是每个peaks coaccess 分数
#针对人和小鼠的数据，run_cicero一般使用默认参数即可，其他物种可能需要考虑修改默认参数

conns <- run_cicero(atac.cicero, genomic_coords = genome.df, sample_num = 100)
head(conns)
# Peak1                  Peak2      coaccess
# 1 chr1-100028366-100029455 chr1-99749640-99750564  0.0000000000
# 2 chr1-100028366-100029455 chr1-99756328-99757297 -0.0025710982
# 3 chr1-100028366-100029455 chr1-99757761-99758766 -0.0004815274
# 4 chr1-100028366-100029455 chr1-99761950-99762834 -0.0010783584
# 5 chr1-100028366-100029455 chr1-99766047-99767110 -0.0047217767
# 6 chr1-100028366-100029455 chr1-99788312-99789204  0.0000000000
#=================================================================================
#Find cis-co-accessible networks (CCANs)
ccans <- generate_ccans(conns)
head(ccans)
# Peak CCAN
# chr1-100037656-100038467 chr1-100037656-100038467    1
# chr1-10032424-10033330     chr1-10032424-10033330    2
# chr1-100351096-100351985 chr1-100351096-100351985    1
# chr1-100396438-100397316 chr1-100396438-100397316    1
# chr1-100400126-100401033 chr1-100400126-100401033    1
# chr1-100405602-100406344 chr1-100405602-100406344    1

#=================================================================================
#Add links to a Seurat object
#Cicero发现的co-accessible links添加到Seurat中的chroinassay对象中
links <- ConnectionsToLinks(conns = conns, ccans = ccans)
Links(atac_obj_assign) <- links
save(atac_obj_assign,file = "atac_obj_assign_motif_links.RData")

#=================================================================================
#现在，我们可以通过运行一个区域的CoveragePlot（）来可视化这些links以及DNA可访问性信息
# p = CoveragePlot(atac_obj_assign, region = "chr1-24729974-25211925")
# p = CoveragePlot(atac_obj_assign, features = 'RUNX3', region = "chr1-24729974-25211925")

#color set
cols = c("#edc951","#eb6841","#86AA7D","#00a0b0","#CF9546", "#69B7CE","#A4B7E1","#C67052")
names(cols) <- unique(atac_obj_assign$celltype)

p1 = CoveragePlot(object = atac_obj_assign,region = "chr1-24729974-25211925",
                  annotation = FALSE,peaks = FALSE,links = FALSE)+
  scale_fill_manual(values = cols)+
  ggtitle("chr1-24729974-25211925")+
  theme(axis.title.x = element_blank())

p2 = ExpressionPlot(object = atac_obj_assign,features = c("RUNX3"),assay = "RNA")+
  scale_fill_manual(values = cols)

p3 = PeakPlot(object = atac_obj_assign,region = "chr1-24729974-25211925",color = 'red')+theme_ArchR()+
  theme(axis.ticks = element_blank(),
        axis.text = element_blank(),
        legend.position = 'none',
        axis.title.y = element_text(angle = 0, vjust=0.5),
        plot.margin = margin(-0.5,-0.5,-0.5,-0.5))
  

p4 = LinkPlot(object = atac_obj_assign,region = "chr1-24729974-25211925",min.cutoff = 0.6)+theme_ArchR()+
  theme(axis.ticks = element_blank(),
        axis.text = element_blank(),
        axis.title.y = element_text(angle = 0, vjust=0.5),
        axis.title.x = element_blank(),
        legend.position = 'right',
        plot.margin = margin(-0.5,-0.5,-0.5,-0.5))+
  scale_color_gradientn(colours = c("#E6E7E8","#3A97FF","#8816A7","black"))
  

p5 = AnnotationPlot(object = atac_obj_assign,region = "chr1-24729974-25211925")+theme_ArchR()+
  theme(axis.ticks = element_blank(),
        axis.text = element_blank(),
        axis.title.x = element_blank(),
        legend.position = 'none',
        axis.title.y = element_text(angle = 0, vjust=0.5),
        plot.margin = margin(-0.5,-0.5,-0.5,-0.5))

#combine plot

CombineTracks(plotlist = list(p1,p3,p4,p5),
                   expression.plot = p2,heights = c(10,1,2,2),widths = c(10, 1))




