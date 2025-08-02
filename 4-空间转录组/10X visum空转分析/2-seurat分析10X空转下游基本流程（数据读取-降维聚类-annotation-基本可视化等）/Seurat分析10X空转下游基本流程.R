#================================================================================
#              10X空间转录组
#================================================================================
#注意：此次分析用的是seurat V4

setwd("/home/tq_ziv/data_analysis/10X空间转录组/")
library(Seurat)
library(ggplot2)
library(hdf5r)
library(tidydr)
#其实不要看他是空间转录组就好像有什么了不起，10X的还是采用seurat分析
#如果你已经熟悉scRNA的分析，那么很多都是类似的，很好上手

#================================================================================
#1---load data
#================================================================================
#加载数据用的是Load10X_Spatial，?Load10X_Spatial可以查看它的帮助函数
#这里加载的其实是标准的10X空转下级数据，Load10X_Spatial示例也是最标准的读取方式
#但是需要注意，如果你的数据是10X spaceranger得到的，那么很自然
#但是天不随人愿，很多时候需要利用其他数据，可能就需要各种形式处理了

# Load10X_Spatial(
#   data.dir, #h5文件也就是表达矩阵文件夹，image文件在其下级文件夹spatial
#   filename = "filtered_feature_bc_matrix.h5",#feature barcode matrix文件名
#   assay = "Spatial",
#   slice = "slice1",
#   filter.matrix = TRUE,只保留确定在组织上的spots
#   to.upper = FALSE,
#   image = NULL,
#   ...
# )


###为了演示正常情况的读入，我们专门跑了一下上游


# sp <- Load10X_Spatial(data.dir = './sta_files/',
#                       filename = "filtered_feature_bc_matrix.h5",
#                       assay = "Spatial")


#现实中可能并非这样，所以我们需要采取一些措施
#这里分享一个函数（https://github.com/ostunilab/PDAC_Nature_2023/blob/main/Visium/Nature2023_Mouse_PDAC_Visium_pre_processing.r）！
#如果是tissue_lowres_image.png，直接用Read10X_Image函数load image是没有什么问题的，
#如果是tissue_hires_image.png，就会报错，那么使用如下的修改函数,就是对原函数的很小的修改

Read10X_Image <- function(image.dir, image.name = "tissue_hires_image.png", filter.matrix = TRUE, ...) {
  
  library(png)
  library(jsonlite)
  
  image <- readPNG(source = file.path(image.dir, image.name))
  scale.factors <- fromJSON(txt = file.path(image.dir, 'scalefactors_json.json'))
  tissue.positions.path <- Sys.glob(paths = file.path(image.dir, 'tissue_positions*'))
  tissue.positions <- read.csv(
    file = tissue.positions.path[1],
    col.names = c('barcodes', 'tissue', 'row', 'col', 'imagerow', 'imagecol'),
    header = ifelse(
      test = basename(tissue.positions.path[1]) == "tissue_positions.csv",
      yes = TRUE,
      no = FALSE
    ),
    as.is = TRUE,
    row.names = 1
  )
  if (filter.matrix) {
    tissue.positions <- tissue.positions[which(x = tissue.positions$tissue == 1), , drop = FALSE]
  }
  unnormalized.radius <- scale.factors$fiducial_diameter_fullres * scale.factors$tissue_hires_scalef
  spot.radius <-  unnormalized.radius / max(dim(x = image))
  return(new(
    Class = 'VisiumV1',
    image = image,
    scale.factors = scalefactors(
      spot = scale.factors$tissue_hires_scalef,
      fiducial = scale.factors$fiducial_diameter_fullres,
      hires = scale.factors$tissue_hires_scalef,
      scale.factors$tissue_hires_scalef
    ),
    coordinates = tissue.positions,
    spot.radius = spot.radius
  ))
}

#万变不离其宗，Load10X_Spatial原函数 https://github.com/satijalab/seurat/blob/master/R/preprocessing.R

###现实情况数据的读取，image文件和10X的3个标准文件（expression count）
#分别load data
#Early1
Early1 <- CreateSeuratObject(counts = Read10X("./raw/Early_R1/"), assay = "Spatial")#读取exp matrix，并创建seurat obj
Early1_img <- Read10X_Image(image.dir = file.path("./sptial/Early_R01_S1_spatial/"), filter.matrix = TRUE)#Load a 10X Genomics Visium Image
Early1_img <- Early1_img[Cells(x = Early1)]
DefaultAssay(Early1 = Early1_img) <- "Spatial"
Early1[["slice1"]] <- Early1_img

#Early2
Early2 <- CreateSeuratObject(counts = Read10X("./raw/Early_R2/"), assay = "Spatial")#读取exp matrix，并创建seurat obj
Early2_img <- Read10X_Image(image.dir = file.path("./sptial/Early_R02_S1_spatial/"), filter.matrix = TRUE)#Load a 10X Genomics Visium Image
Early2_img <- Early2_img[Cells(x = Early2)]
DefaultAssay(Early2 = Early2_img) <- "Spatial"
Early2[["slice1"]] <- Early2_img

#Mid1
Mid1 <- CreateSeuratObject(counts = Read10X("./raw/Mid_R1/"), assay = "Spatial")#读取exp matrix，并创建seurat obj
Mid1_img <- Read10X_Image(image.dir = file.path("./sptial/Mid_R01_S1_spatial/"), filter.matrix = TRUE)#Load a 10X Genomics Visium Image
Mid1_img <- Mid1_img[Cells(x = Mid1)]
DefaultAssay(Mid1 = Mid1_img) <- "Spatial"
Mid1[["slice1"]] <- Mid1_img

#Mid2
Mid2 <- CreateSeuratObject(counts = Read10X("./raw/Mid_R2/"), assay = "Spatial")#读取exp matrix，并创建seurat obj
Mid2_img <- Read10X_Image(image.dir = file.path("./sptial/Mid_R02_S2_spatial/"), filter.matrix = TRUE)#Load a 10X Genomics Visium Image
Mid2_img <- Mid2_img[Cells(x = Mid2)]
DefaultAssay(Mid2 = Mid2_img) <- "Spatial"
Mid2[["slice1"]] <- Mid2_img

#Old1
Old1 <- CreateSeuratObject(counts = Read10X("./raw/Old_R1/"), assay = "Spatial")#读取exp matrix，并创建seurat obj
Old1_img <- Read10X_Image(image.dir = file.path("./sptial/Old_R01_S1_spatial/"), filter.matrix = TRUE)#Load a 10X Genomics Visium Image
Old1_img <- Old1_img[Cells(x = Old1)]
DefaultAssay(Old1 = Old1_img) <- "Spatial"
Old1[["slice1"]] <- Old1_img

#Old2
Old2 <- CreateSeuratObject(counts = Read10X("./raw/Old_R2/"), assay = "Spatial")#读取exp matrix，并创建seurat obj
Old2_img <- Read10X_Image(image.dir = file.path("./sptial/Old_R02_S2_spatial/"), filter.matrix = TRUE)#Load a 10X Genomics Visium Image
Old2_img <- Old2_img[Cells(x = Old2)]
DefaultAssay(Old2 = Old2_img) <- "Spatial"
Old2[["slice1"]] <- Old2_img


# rm(Old2_img, Old1_img, Mid2_img, Mid1_img, Early2_img, Early1_img)

#添加每一个样本信息
Early1$orig.ident <- "Early1"
Early1@project.name <- "Early1"

Early2$orig.ident <- "Early2"
Early2@project.name <- "Early2"

Mid1$orig.ident <- "Mid1"
Mid1@project.name <- "Mid1"

Mid2$orig.ident <- "Mid2"
Mid2@project.name <- "Mid2"

Old1$orig.ident <- "Old1"
Old1@project.name <- "Old1"

Old2$orig.ident <- "Old2"
Old2@project.name <- "Old2"


#================================================================================
#2---QC
#================================================================================
#QC无非就是对每个spot的features、counts、或者线粒体基因的比例的质控
#因为spots并不是像单个细胞，我对比了很多的文章，他们质控并不是一致的
#可能需要具体对待，有的文章甚至没有进行质控

# 一般进行质控，subset即可，这些其实都很熟悉，就是做scRNA的操作
# Spatial.filt <- subset(Spatial, subset =  nFeature_Spatial  > 100)
# Spatial.filt <- subset(Spatial, subset =  nCount_Spatial   > 5)
# Spatial.filt[["percent.mt"]] <- PercentageFeatureSet(Spatial.filt, pattern = "^MT-")


#merge到一起, 过滤下spots，当然也可以单个单个过滤
Spatial_list <- list(Early1,Early2,Mid1,Mid2,Old1,Old2)
names(Spatial_list) <- c("Early1","Early2","Mid1","Mid2","Old1","Old2")
Spatial_merge <-  Reduce(function(x,y) merge(x,y) , Spatial_list) 
Spatial_merge <- Spatial_merge[,Spatial_merge$nCount_Spatial >=5]


#================================================================================
#3---Integration整合
#================================================================================
#注意：我们这里Integration整合是为了后续方便操作和比较，并不是所有的数据都需要整合

#这里使用SCTransform标准化，使用seurat中的FindIntegrationAnchors进行整合
DefaultAssay(Spatial_merge) <- 'Spatial'
object_splitlist <- SplitObject(Spatial_merge, split.by = "orig.ident")

for (i in names(object_splitlist)) {
  object_splitlist[[i]] <- SCTransform(object_splitlist[[i]], verbose = T, assay = 'Spatial')
}

#这就和做scRNA的没啥区别了，nfeatures可以自行选择调整
Integration.features <- SelectIntegrationFeatures(object.list = object_splitlist, nfeatures = 2000)
object_splitlist <- PrepSCTIntegration(object.list = object_splitlist, anchor.features = Integration.features, verbose = T)


#integration，因为是cca整合，速度可能会稍微慢一点，耐心等待
integration.anchors <- FindIntegrationAnchors(object.list = object_splitlist, normalization.method = "SCT",
                                              anchor.features = Integration.features, verbose = T)
Spatial_integrated <- IntegrateData(anchorset =integration.anchors, normalization.method = "SCT")

#因为整合，导致image槽出现多个，只保留对应样本的6个即可
Spatial_integrated@images[-which(names(Spatial_integrated@images) %in% c('slice1', 'slice1.1.1', 'slice1.2.2', 'slice1.3.3', 'slice1.4.4', 'slice1.5.5', 'slice1.6.6'))] <- NULL


#================================================================================
#4--- dimensionality reduction and clustering
#================================================================================
#接下来就是降维聚类
# DefaultAssay(Spatial_integrated)
Spatial_integrated <- RunPCA(object = Spatial_integrated, verbose = T)
Spatial_integrated <- FindNeighbors(Spatial_integrated, dims = 1:30)
Spatial_integrated <- FindClusters(Spatial_integrated, resolution = 0.8)#resolution可设置多个，自行选择
Spatial_integrated <- RunUMAP(Spatial_integrated, dims = 1:30, verbose = T)
# save(Spatial_integrated, file = "Spatial_integrated.RData")


#修改下image slice的名字
names(Spatial_integrated@images) <- c("Early1","Early2","Mid1","Mid2","Old1","Old2")


#基本可视化
cols= c("#EDB931","#eb6841","#cc2a36","#00a0b0","#7A989A", "#849271", "#CF9546", "#C67052", "#C1AE8D",
                 "#3F6F76", "#C65840", "#62496F", "#69B7CE","#91323A", "#3A4960", "#6D7345", "#D7C969",
                 "#C1395E", "#AEC17B", "#E07B42", "#89A7C2", "#F0CA50","#a53e1f", "#457277", "#8f657d", "#8dcee2",
                 "#E69253", "#EDB931", "#E4502E", "#4378A0", "#272A2A","#3F6148", "#A4804C", "#4B5F80", "#DBD3A4")
                 
#转录组UMAP降维结果
#Figure1-2
DimPlot(Spatial_integrated, label = F, cols = cols,pt.size = 0.1)+
  theme_dr()+theme(panel.grid.major = element_blank(),
                   panel.grid.minor = element_blank())
DimPlot(Spatial_integrated, 
        label = F, cols = cols,
        pt.size = 0.1, split.by = "orig.ident", ncol = 3)+
  theme_dr()+theme(panel.grid.major = element_blank(),
                   panel.grid.minor = element_blank())


#展示空间位置
#Figure3
# SpatialDimPlot(Spatial_integrated, pt.size.factor = 0,ncol = 3) #只展示组织图片
#展示空间图片与cluster spots
SpatialDimPlot(Spatial_integrated, stroke=0.1,ncol=3)& #如果spots不需要边框，设置stroke=NA
  scale_fill_manual(values = cols) &
  theme_bw()&
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank())

#因为我们是合并数据，如果要展示单个image得图形，只需要选择images参数是对应得slice即可
# SpatialDimPlot(Spatial_integrated, images = 'Early2',
#                stroke=.1, label = T, label.size = 2)& 
#   scale_fill_manual(values = cols) &
#   theme_bw()&
#   theme(axis.text = element_blank(),
#         axis.ticks = element_blank(),
#         axis.title = element_blank())


#展示基因expression
#figure4
DefaultAssay(Spatial_integrated) <- 'SCT'
pdf('./Figures/figure4.pdf', height = 8, width = 12)
SpatialFeaturePlot(Spatial_integrated, 'Ttr', ncol = 3)&
  theme_bw()&
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank())
dev.off()


#================================================================================
#5--- Annotation
#================================================================================
#marker genes 和scRNA一样得操作
Spatial_integrated = PrepSCTFindMarkers(Spatial_integrated)
Markers <- FindAllMarkers(object = Spatial_integrated, only.pos = TRUE, min.pct = 0.1, 
                          thresh.use = 0.1, verbose = T, assay = 'SCT')


#如果你没有reference数据，annotation和scRNA一样，要根据marker基因确定每个cluster的celltype类型
#那么在空间转录组这里，我们可以结合组织每个区域的cluster、spots聚类clusters的marker基因确定celltype
current.cluster.ids <- c(0, 1, 2, 3,
                         4, 5, 6, 7,
                         8, 9, 10, 11,
                         12, 13, 14, 15,
                         16, 17, 18, 19,
                         20, 21, 22, 23,
                         24, 25, 26)

new.cluster.ids_clusterLevel <- c("White matter", "Th1", "Th2", "GPi",
                                  "Striatum", "V", "Hy", "Amy",
                                  "II", "III", "IV", "Mol",
                                  "Cort.sub", "I", "DG", "Rsp1&2",
                                  "I", "Bla", "Rtn", "VI",
                                  "Ent", "Cort.sub", "Vent", "Ep",
                                  "Chor.plx", "Th3", "CA3")

new.cluster.ids_regionLevel <- c("White matter", "Thalamus", "Thalamus", "GPi",
                                 "Striatum", "Cortex", "Hypoth", "Amyg",
                                 "Cortex", "Cortex", "Cortex", "Hipp.",
                                 "Cort.sub", "Cortex", "Hipp.", "Cortex",
                                 "Cortex", "Bla", "Rtn", "Cortex",
                                 "Cortex", "Cort.sub", "Vent", "Cortex",
                                 "Chor.plx", "Thalamus", "Hipp.")

#添加注释，很多种方式都可以，和scRNA一样，就是增加meta的一列
library(plyr)
Spatial_integrated@meta.data$clusterLevel <- mapvalues(x = Spatial_integrated@meta.data$seurat_clusters, from = current.cluster.ids, to = new.cluster.ids_clusterLevel)
Spatial_integrated@meta.data$regionLevel <- mapvalues(x = Spatial_integrated@meta.data$seurat_clusters, from = current.cluster.ids, to = new.cluster.ids_regionLevel)

#可视化celltype
Idents(Spatial_integrated) <- 'clusterLevel'
#figuer5
DimPlot(Spatial_integrated,label = T, repel = T, cols = cols)+NoLegend()

#figure6,可视化region
Idents(Spatial_integrated) <- 'regionLevel'
SpatialDimPlot(Spatial_integrated, images = 'Early2',
               stroke=0.1, label = T, label.size = 4,
               label.box=F, label.color = 'black',repel = T)&
  scale_fill_manual(values = cols) &
  theme_bw()&
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        legend.position = "none")&
  ggtitle("#Replicate2 Early")


#figure7,在image中可视化celltype
Idents(Spatial_integrated) <- 'clusterLevel'
SpatialDimPlot(Spatial_integrated, images = 'Early2',
               stroke=0.1, label = T, label.size = 4,
               label.box=F, label.color = 'black',repel = T)&
  scale_fill_manual(values = cols) &
  theme_bw()&
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        legend.position = "none")&
  ggtitle("#Replicate2 Early")


#figure8,强调某一个区域或者某一种celltype
SpatialDimPlot(Spatial_integrated, 
               ncol = 3,
               cells.highlight = CellsByIdentities(object = Spatial_integrated, idents = c('II')))




#最后，如果要过滤掉某些spots，即不是组织内的spots cluster或者质量不好的cluster
#使用subset即可

# Spatial_integrated <- subset(Spatial_integrated, clusterLevel != 'xxxx')

save(Spatial_integrated, file = 'Spatial_integrated.RData')