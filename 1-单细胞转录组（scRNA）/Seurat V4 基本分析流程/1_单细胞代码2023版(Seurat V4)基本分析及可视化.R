
######################======单细胞下游分析文件读入创建seurat对象======########################

#1=============、一般10X下机。经过前期处理后，我们拿到手的可有用于后续分析的文件包含三个，第一个是barcode文件，
#一个是gene文件，一个是matrix文件。10X单细胞测序，公共数据库上传的数据也会包含这三个文件。
#使用Read10X读入文件，三个文件包含在同一文件夹，需要注意的是要将feature那个文件命名为gene。
#A <- Read10X(data.dir = "D:/单细胞/A")


#2=============、如果下载的是.h5文件，则使用Read10X_h5函数，需要加载hdf5r包
devtools::install_github(repo = "hhoeflin/hdf5r")
library(hdf5r)
A1 <-Read10X_h5("GSE189889(1).h5")

#3=============、有些公共数据文件或者公司直接给了整理的表达矩阵txt文件，行为gene，列为细胞，直接用read.table读入即可
#A2 <- read.table(file="A2_matrix.txt",sep="\t",header = TRUE, row.names = 1)

#4=============、.loom文件
#devtools::install_github(repo = "hhoeflin/hdf5r")
#devtools::install_github(repo = "mojaveazure/loomR", ref = "develop")
#library(loomR)
#remotes::install_github("aertslab/SCopeLoomR")
#library(LoomExperiment)
#BiocManager::install("LoomExperiment")


#5=============、seurat对象。有些文章作者上传的文件时已经构建好的seurat对象，但是需要注意一个问题，有些上传的
#seurat版本较低，目前的版本打不开，需要更新转化一下。
#A4 = UpdateSeuratObject(object = A4)

#6=============、新遇到的情况，作者公共数据库上传的数据并不是标准的10X文件，具体参考GSE137537的数据，
#作者只提供了mtx和样本注释信息，这显然不符合10X三个文件全部满足，
#才能创建seurat对象。这里采用readMM读入矩阵，再加入行列信息即可。

#library(Seurat)
#library(Matrix)
#GSE137537=readMM('GSE137537_counts.mtx')
#GSE137537
#dim(GSE137537)
#cl=read.table('GSE137537_sample_annotations.tsv',header = T)
#rl=read.table('GSE137537_gene_names.txt')
#head(cl)
#head(rl)
#rownames(GSE137537) <- rl$V1
#colnames(GSE137537) <- cl$Barcode
#GSE137537 <- CreateSeuratObject(counts = GSE137537, project = "GSE137537",min.cells = 3, min.features = 200)
#metadat537 <- read.table('GSE137537_sample_annotations.tsv',header = T)
#metadat537 <- metadat537[, 1:2]
#rownames(metadat537) <- metadat537$Barcode
#GSE137537_meta <- GSE137537@meta.data
#GSE137537_metacombine <- cbind(GSE137537_meta, metadat537)
#GSE137537_metacombine <- GSE137537_metacombine[,-4]
#rownames(GSE137537_metacombine) <- rownames(GSE137537@meta.data)
#GSE137537@meta.data <- GSE137537_metacombine
#save(GSE137537, file = "raw_GSE137537.RData")

#7=============、膜蛋白数据读入及构建。适用于大部分。
#膜蛋白单细胞数据读入的文件是公司提供的Combined_sample_RSEC_MolsPerCell.csv
#sample <- read.csv("Combined_sample_RSEC_MolsPerCell.csv",comment.char="#")#读入csv文件，开头为注释行以#开头，去掉带#的行
#sample <- t(sample)#转置为matrix
#colnames(sample)<-sample[1,]#将第一行作为列名
#sample <-sample[-1,]
#sample.adt <- sample[grep(pattern=".pAbO",rownames(sample)),]
#sample.rna <- sample[-grep(pattern=".pAbO",rownames(sample)),]
#CreateSeuratObject
#sample <- CreateSeuratObject(counts = sample, project = "sample",min.cells = 5)

#sample <- NormalizeData(sample, verbose = FALSE)
#sample <- FindVariableFeatures(sample, selection.method = "vst", nfeatures = 2000)

#sample[["ADT"]] <- CreateAssayObject(counts = sample.adt)
#sample <- NormalizeData(sample, assay = "ADT", normalization.method = "CLR")

#读入metadata信息，有一个Sample_Tag_Calls.csv文件
#metadata <- read.csv("Sample_Tag_Calls.csv",comment.char="#")
#sample <- AddMetaData(object = sample, metadata = metadata)
#接下来就是正常的seurat流程了

#8=============、h5ad文件的读取转化。h5ad是python文件，R无法直接读取，也很麻烦。先转化再读入
#remotes::install_github("mojaveazure/seurat-disk", force = TRUE)
#library(SeuratDisk)
#setwd('D:/')#路径要是英文
#Convert("data.h5ad", "h5seurat",overwrite = TRUE, assay = "RNA")
#sce <- LoadH5Seurat("data.h5seurat")

#------------------------------好看配色-----------------------------------------
#以下代码中还有


cluster_cols <- c("#DC050C", "#FB8072", "#1965B0", "#7BAFDE", "#882E72",
                  "#B17BA6", "#FF7F00", "#FDB462", "#E7298A", "#E78AC3",
                  "#33A02C", "#B2DF8A", "#55A1B1", "#8DD3C7", "#A6761D",
                  "#E6AB02", "#7570B3", "#BEAED4", "#666666", "#999999",
                  "#aa8282", "#d4b7b7", "#8600bf", "#ba5ce3", "#808000",
                  "#aeae5c", "#1e90ff", "#00bfff", "#56ff0d", "#ffff00")


#------------------------------数据加载-----------------------------------------
setwd("F:/生物信息学/公众号cell单细胞实践")
library(Seurat)
#单个文件的读入
# GM1 <- Read10X(data.dir ="F:/生物信息学/公众号cell单细胞实践/BM1")
# GM1 <- CreateSeuratObject(counts = GM1, project = "GM1",min.cells = 3, min.features = 200)


#批量读入10X文件
folders=list.files('./',pattern='[123]$')#文件夹目录
folders

scList = lapply(folders,function(folder){ 
  CreateSeuratObject(counts = Read10X(folder), 
                     project = folder,
                     min.cells = 3, min.features = 200)
})

BM <- merge(scList[[1]], 
            y = c(scList[[2]],scList[[3]]), 
            add.cell.ids = c("BM1","BM2","BM3"), 
            project = "BM") #合并一个组的数据
BM
#An object of class Seurat 
#20407 features across 6366 samples within 1 assay 
#Active assay: RNA (20407 features, 0 variable features)
GM <- merge(scList[[4]], 
            y = c(scList[[5]],scList[[6]]), 
            add.cell.ids = c("GM1","GM2","GM3"), 
            project = "GM")
GM
#An object of class Seurat 
#18682 features across 5401 samples within 1 assay 
#Active assay: RNA (18682 features, 0 variable features)

#------------------------------数据QC-------------------------------------------
#线粒体基因比例
GM[["percent.mt"]] <- PercentageFeatureSet(GM,pattern = "^MT-")
BM[["percent.mt"]] <- PercentageFeatureSet(BM,pattern = "^MT-")

preQC_GM <- VlnPlot(GM, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
                    ncol = 3, 
                    group.by = "orig.ident", 
                    pt.size = 0)
preQC_BM <- VlnPlot(BM, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
                    ncol = 3, 
                    group.by = "orig.ident", 
                    pt.size = 0)

#除此之外，有些数据需要质控核糖体基因比例、红细胞基因比例，我用的数据这里我们忽略，代码如下
#计算核糖体基因比例
# ribo_genes=rownames(GM)[grep("^Rp[sl]", rownames(GM),ignore.case = T)]
# ribo_genes
# GM=PercentageFeatureSet(GM, "^RP[SL]", col.name = "percent_ribo")
# #计算红血细胞基因比例
# rownames(GM)[grep("^Hb[^(p)]", rownames(GM),ignore.case = T)]
# GM=PercentageFeatureSet(GM, "^HB[^(P)]", col.name = "percent_hb")

#过滤标准按照实际情况自行设定
GM <- subset(GM, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 15)
BM <- subset(BM, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 15)
#nFeature_RNA代表每个细胞测到的基因数目。
#nCount_RNA代表每个细胞测到所有基因的表达量之和。
#percent.mt代表测到的线粒体基因的比例。

postQC_GM <- VlnPlot(GM, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
                     ncol = 3, 
                     group.by = "orig.ident", 
                     pt.size = 0)
postQC_BM <- VlnPlot(BM, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
                     ncol = 3, 
                     group.by = "orig.ident", 
                     pt.size = 0)

#------------------------------数据合并去除批次效应-----------------------------
#intergation
BM <- NormalizeData(BM)
BM <- FindVariableFeatures(BM, nfeatures = 4000)
GM <- NormalizeData(GM)
GM <- FindVariableFeatures(GM, nfeatures = 4000)
#这里我们使用的是CNN去除批次效应
sampleList <- list(GM, BM)
Macrodata <- FindIntegrationAnchors(object.list = sampleList, dims = 1:50)
Macrodata <- IntegrateData(anchorset = Macrodata, dims = 1:50)
save(Macrodata, file = "Macrodata.RData")

#------------------------------添加分组-----------------------------------------
setwd("F:/生物信息学/公众号cell单细胞实践")
orig.ident <- c("GM1","GM2","GM3","BM1","BM2","BM3")
group <- c("GM","GM","GM","BM","BM","BM")
metadata <- data.frame(orig.ident, group)#创建数据框

seurat_metadata <- Macrodata@meta.data
seurat_metadata <- seurat_metadata[,!(colnames(seurat_metadata)) %in% 
                                     setdiff(colnames(metadata), "orig.ident")]
metadata_combined <- merge(seurat_metadata, metadata, by = "orig.ident")
rownames(metadata_combined) <- rownames(Macrodata@meta.data)
Macrodata@meta.data <- metadata_combined

#------------------------------数据降维-----------------------------------------
# cell-cycle scoring and regression
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes
Macrodata <- CellCycleScoring(Macrodata, 
                              s.features = s.genes, 
                              g2m.features = g2m.genes,
                              set.ident = TRUE)
VlnPlot(Macrodata,features = c("S.Score","G2M.Score"),group.by = "orig.ident")

# standard workflow for clustering
Macrodata <- ScaleData(Macrodata, vars.to.regress = c("S.Score", "G2M.Score"), verbose = FALSE)
Macrodata <- RunPCA(Macrodata, npcs = 50, verbose = FALSE)
Macrodata <- FindNeighbors(Macrodata, reduction = "pca", dims = 1:50)
Macrodata <- FindClusters(Macrodata, 
                          resolution = seq(from = 0.1, 
                                           to = 1.0, 
                                           by = 0.1))
Macrodata <- RunUMAP(Macrodata, reduction = "pca", dims = 1:50)

library(clustree)
clustree(Macrodata)
DimPlot(Macrodata,label = T)
DimPlot(Macrodata,label = T,split.by = "orig.ident",ncol = 3)

Idents(Macrodata) <- "integrated_snn_res.1"
Macrodata$seurat_clusters <- Macrodata@active.ident

#----------补充内容---------------Harmony去除批次效应--------------补充内容-----
#数据的话直接用merge将GM、BM合并
#sce <- merge(BM, GM)
# sce <- NormalizeData(sce, normalization.method = "LogNormalize") 
# sce <- FindVariableFeatures(sce)
# #ScaleData矫正什么因素就在regress里面些什么
# sce <- ScaleData(sce, vars.to.regress = c("S.Score", "G2M.Score","percent_ribo",
#                                                   "percent.mt", "nCount_RNA"), verbose = T)
# sce <- RunPCA(sce, features = VariableFeatures(object = sce.all))
# 
# install.packages("harmony")
# library(harmony)
# sce <- RunHarmony(sce, "orig.ident")
# names(sce@reductions)
# sce <- RunUMAP(sce,  dims = 1:25, reduction = "harmony")
# DimPlot(sce,reduction = "umap",label=T,split.by  = 'orig.ident') 
# sce <- FindNeighbors(sce, reduction = "harmony",dims = 1:25) 
# 
# #设置不同的分辨率，观察分群效果
# set.resolutions = seq(0, 1.5, by = 0.1)
# sce  <- FindClusters(object = sce , resolution = set.resolutions, verbose = FALSE) 
# 
# # for (res in c(0.1, 0.2, 0.3, 0.5, 0.8,1,1.2)) {
# #   sce.all=FindClusters(sce.all, #graph.name = "CCA_snn", 
# #                        resolution = res, algorithm = 1)
# # }
# clustree(sce)
# colnames(sce@meta.data)
# 

#-----------------------------marker基因及细胞群注释----------------------------
#FindAllMarkers找每一群的标志基因
DefaultAssay(Macrodata) <- "RNA"
all.markers  <- FindAllMarkers(Macrodata, 
                               only.pos = TRUE, 
                               min.pct = 0.25, 
                               logfc.threshold = 0.75)
significant.markers  <- all.markers [all.markers $p_val_adj < 0.2, ]
write.csv(significant.markers, file = "significant.markers.csv")


markers <- c("ACKR1","RAMP2","SELE","VWF","PECAM1",
             "LUM","COL3A1","DCN","COL1A1","CFD",
             "KRT14","KRT5","S100A2","CSTA","SPRR1B",
             "CD69","CD52","CXCR4","PTPRC","HCST")
alldata <- ScaleData(Macrodata, 
                     features = markers, 
                     assay = "RNA")

DoHeatmap(alldata, 
          features = markers,
          group.by = "seurat_clusters",
          assay = "RNA")
DotPlot(Macrodata,features = markers)+coord_flip()
FeaturePlot(Macrodata,features = c("ACKR1","LUM","KRT14","CD69"))
Macrodata <- subset(Macrodata, idents = c("21"), invert = TRUE)#去除21群，因为21不好
new.cluster.ids <- c("0"="Fibroblast", 
                     "1"="Endothelial", 
                     "2"="Endothelial", 
                     "3"="Endothelial", 
                     "4"="Immune", 
                     "5"="Immune", 
                     "6"="Endothelial", 
                     "7"="Fibroblast", 
                     "8"="Other", 
                     "9"="Immune", 
                     "10"="Epithelial", 
                     "11"="Endothelial", 
                     "12"="Fibroblast", 
                     "13"="Immune", 
                     "14"="Other", 
                     "15"="Immune", 
                     "16"="Fibroblast", 
                     "17"="Endothelial", 
                     "18"="Fibroblast", 
                     "19"="Epithelial", 
                     "20"="Endothelial", 
                     "22"="Immune",
                     "23"="Immune", 
                     "24"="Immune", 
                     "25"="Epithelial",
                     "26"="Immune",
                     "27"="Immune", 
                     "28"="Immune", 
                     "29"="Other")
Macrodata <- RenameIdents(Macrodata, new.cluster.ids)                        

# save general cell type names to metadata and relevel based on order in figures
levels(Macrodata) <- c("Endothelial",
                       "Fibroblast",
                       "Immune",
                       "Epithelial", 
                       "Other")
Macrodata$celltype <- Macrodata@active.ident
DimPlot(Macrodata, group.by = "celltype")
save(Macrodata, file = "Macrodata.RData")



###singleR注释单细胞---不太推荐，但可以作为参考--------------------------------
library(SingleR)
library(celldex)
#hpca.se <- HumanPrimaryCellAtlasData()
#hpca.se
mouse.se <- MouseRNAseqData()
mouse.se

sce_for_SingleR <- GetAssayData(sce, slot="data")
sce_for_SingleR

clusters=sce@meta.data$seurat_clusters
pred.msc <- SingleR(test = sce_for_SingleR, 
                    ref = mouse.se,
                    labels = mouse.se$label.main,
                    method = "cluster",
                    clusters = clusters, 
                    assay.type.test = "logcounts",
                    assay.type.ref = "logcounts")
table(pred.msc$labels)


cellType=data.frame(ClusterID=levels(sce@meta.data$seurat_clusters),
                    mouseRNA=pred.msc$labels )


#-----------------------------marker基因个性化可视1----------------------------

VlnPlot(Macrodata, 
        features = c("RAMP2","VWF","PECAM1","LUM"),
        pt.size = 0,
        ncol = 2)

#小提琴图1-----------------------------------------
markers <- c("ACKR1","RAMP2","SELE","VWF","PECAM1",
             "LUM","COL3A1","DCN","COL1A1","CFD",
             "KRT14","KRT5","S100A2","CSTA","SPRR1B",
             "CD69","CD52","CXCR4","PTPRC","HCST")
my36colors <-c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', '#476D87',
               '#E95Hallmarker9', '#E59CC4', '#AB3282', '#23452F', '#BD956A', '#8Hallmarker49C', '#585658',
               '#9FA3A8', '#E0D4CA', '#5F3D69', '#HallmarkerDEBA', '#58A4C3', '#E4C755', '#F7F398',
               '#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
               '#712820', '#DCC1DD', '#CCE0F5',  '#CCC9E6', '#625D9E', '#68A180', '#3A6963',
               '#968175')
install.packages("remotes")  
remotes::install_github("lyc-1995/MySeuratWrappers")#通过链接安装包  
library(MySeuratWrappers)
library(ggplot2)
DefaultAssay(Macrodata) <- "RNA"
Idents(Macrodata) <- "integrated_snn_res.0.4"
VlnPlot(Macrodata, features = markers,
        stacked=T,pt.size=0,
        cols = my36colors,#颜色
        direction = "horizontal", #水平作图
        x.lab = '', y.lab = '')+#横纵轴不标记任何东西
  theme(axis.text.x = element_blank(), 
        axis.ticks.x = element_blank())#不显示坐标刻度




#小提琴图2--------------------------------------
library(Seurat)
library(ggplot2)
library(ggsci)

movlnplot<- function(obj,
                     feature,
                     pt.size = 0,
                     plot.margin = unit(c(-1, 1, -0.5, 1), "cm"),
                     ...
) {
  p<- VlnPlot(obj, features = feature, pt.size = pt.size,  ... )  +
    xlab("") + ylab(feature) + ggtitle("")+ 
    scale_fill_manual(values = paletteer::paletteer_d('ggsci::category20c_d3'))+
    theme(legend.position = "none",
          panel.spacing = unit(x = 0, units = 'lines'),
          axis.line = element_blank(),
          panel.background = element_rect(fill = NA, color = 'black'),
          strip.background = element_blank(),
          axis.text.x = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.x = element_blank(),
          axis.ticks.y = element_line(),
          axis.title.y = element_text(size = rel(1), angle = 0, vjust = 0.5),
          axis.ticks.length = unit(x = 0, units = 'cm'))
  return(p)
}


FVlnPlot<- function(obj, features,
                    pt.size = 0,
                    plot.margin = unit(c(0, 1, 0,1), "cm"),
                    ...) {
  
  plot_list<- purrr::map(features, function(x) movlnplot(obj = obj,feature = x, ...))
  plot_list[[length(plot_list)]]<- plot_list[[length(plot_list)]] +
    theme(panel.spacing = unit(x = 0, units = 'lines'),
          axis.text.x=element_text(), 
          axis.ticks.x = element_line(),
          plot.margin =plot.margin,
          strip.background = element_blank())
  
  p<- patchwork::wrap_plots(plotlist = plot_list, ncol = 1)
  return(p)
}

marker <- c("ACKR1","RAMP2",
            "LUM","COL3A1",
            "KRT14","KRT5",
            "CD69","CD52")
FVlnPlot(scedata, marker, pt.size=0)
#modify_vlnplot(Macrodata, marker, pt.size=0, cols=my36colors)

#小提琴图3-----------------------------------


VlnPlot(Macrodata, 
        features = c("RAMP2","VWF","PECAM1","LUM"),
        pt.size = 0,
        ncol = 2,
        split.by = "orig.ident")


#小提琴图4-----------------------------------

markers <- c("ACKR1","RAMP2","SELE","VWF","PECAM1",
             "LUM","CD3E","DCN","CD3D","CFD",
             "MGP", "KCNJ8", "MYL9","COL4A1","CLDN5", "CD4",
             "CD8A","CD52","CXCR4","PTPRC","CD3G")
my36colors <-c('#9FA3A8', '#E0D4CA', '#5F3D69',  '#58A4C3', '#E4C755', '#F7F398',
               '#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
               '#712820', '#DCC1DD', '#CCE0F5',  '#CCC9E6', '#625D9E', '#68A180', '#3A6963',
               '#968175')

VlnPlot(scedata, features = markers, 
        group.by = 'integrated_snn_res.0.2',stack = T,
        pt.size = 0)&
  theme(legend.position = "none",
        panel.spacing = unit(x = 0, units = 'lines'),
        axis.line = element_blank(),
        panel.background = element_rect(fill = NA, color = 'black'),
        strip.background = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(),
        axis.ticks.length = unit(x = 0, units = 'cm'),
        axis.title.x = element_blank(),
        axis.title.y = element_blank())



#-----------------------------marker基因个性化可视2----------------------------

#气泡热图1----------------------------------简单修饰
marker <- c("ACKR1","RAMP2",
            "LUM","COL3A1",
            "KRT14","KRT5",
            "CD69","CD52")
DotPlot(Macrodata, features = marker)+coord_flip()+
  theme_bw()+
  theme(panel.grid = element_blank(), axis.text.x=element_text(hjust = 1,vjust=0.5))+
  labs(x=NULL,y=NULL)+guides(size=guide_legend(order=3))+
  scale_color_gradientn(values = seq(0,1,0.2),colours = c('#330066','#336699','#66CC66','#FFCC33'))

#气泡热图2--------------------------------复杂修饰
p <- DotPlot(Macrodata, features = marker)
exp <- p$data
library(ggplot2)
p1 <- ggplot(exp,aes(x=features.plot,y=id))+
  geom_point(aes(size=`pct.exp`,
                 color=`avg.exp.scaled`))+
  theme_bw()+coord_flip()+
  theme(panel.grid = element_blank(),
        axis.text.x=element_text(hjust = 1,vjust=0.5))+
  scale_color_gradient(low="lightgrey",high="blue")+
  labs(x=NULL,y=NULL)+guides(size=guide_legend(order=3))

#基因聚类
library(ggtree)
df1<-reshape2::dcast(exp,id~features.plot,value.var = "avg.exp.scaled")
rownames(df1)<-df1[,1] 
df1 <- df1[,-1]
df1 <- t(df1)
head(df1)
p4<-ggtree(hclust(dist(df1)))
p2+geom_tiplab()
#分组聚类
p3 <- ggtree(hclust(dist(t(df1))))+layout_dendrogram()
p3
#合并图形
library(aplot)
p1%>%insert_left(p2)
p1%>%insert_top(p3,height = 0.15)%>%insert_left(p2,width = 0.3)
library(patchwork)

#气泡热图3-------------------------------整合修饰

install.packages("devtools")
devtools::install_github("Simon-Leonard/FlexDotPlot")
library(FlexDotPlot)
library(Seurat)
library(ggplot2)
dp = DotPlot(Macrodata, features = marker) + RotatedAxis()
dot_plot(dp$data[,c(3,4,1,2,5)],
         size_var = "pct.exp", 
         col_var = "avg.exp.scaled",
         size_legend = "Percent Expressed", 
         col_legend = "Average Expression",
         x.lab.pos = "bottom", 
         y.lab.pos = "right",
         display_max_sizes = F, 
         shape.scale=8,
         hclust_method = "ward.D2",
         dend_x_var = c("pct.exp", "avg.exp.scaled"),
         dend_y_var = c("pct.exp", "avg.exp.scaled"),
         text.size = 0.5,
         text.vjust = 0.5,
         size.breaks.number=6,
         color.breaks.number=4,
         x.lab.size.factor = 0.8,
         cols.use = c('#330066','#336699','#66CC66','#FFCC33'),
         y.lab.size.factor = 1)

#气泡热图4-------------------------------整合修饰
my36colors <-c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', '#476D87',
               '#E95Hallmarker9', '#E59CC4', '#AB3282', '#23452F', '#BD956A', '#8Hallmarker49C', '#585658',
               '#9FA3A8', '#E0D4CA', '#5F3D69', '#HallmarkerDEBA', '#58A4C3', '#E4C755', '#F7F398',
               '#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
               '#712820', '#DCC1DD', '#CCE0F5',  '#CCC9E6', '#625D9E', '#68A180', '#3A6963',
               '#968175')
p <- DotPlot(Macrodata, features = marker,
             cols = my36colors, group.by = "celltype", split.by = "orig.ident")+coord_flip()
exp <- p$data
library(forcats)
exp$features.plot <- as.factor(exp$features.plot)
exp$features.plot <- fct_inorder(exp$features.plot)


p2 <- ggplot(exp,aes(x=id,y= features.plot))+
  geom_point(aes(size=`pct.exp`,
                 color=`avg.exp.scaled`))+theme_bw()+
  theme(panel.grid = element_blank(),
        axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5))+
  scale_color_gradientn(values = seq(0,1,0.2),colours = c('#6699CC','#FFFF99','#CC3333'))+
  labs(x=NULL,y=NULL)+guides(size=guide_legend(order=3))+
  geom_vline(xintercept=c(-3,6.5,12.5,18.5,24.5), linetype="dotted",size=1)+
  geom_rect(aes(xmin = 1 - 0.5, xmax = 6 + 0.5, ymin = 3 - 0.5, ymax = 6 + 0.5),
            fill = "transparent", color = "black", size = 0.5)+
  geom_rect(aes(xmin = 7 - 0.5, xmax = 12 + 0.5, ymin = 1 - 0.5, ymax =2 + 0.5),
            fill = "transparent", color = "black", size = 0.5)+
  geom_rect(aes(xmin = 13 - 0.5, xmax = 18 + 0.5, ymin = 9 - 0.5, ymax =6 + 0.5),
            fill = "transparent", color = "black", size = 0.5)+
  geom_rect(aes(xmin = 19 - 0.5, xmax = 24 + 0.5, ymin = 6 - 0.5, ymax =3 + 0.5),
            fill = "transparent", color = "black", size = 0.5)+
  theme(legend.direction = "horizontal", legend.position = "bottom")

library(aplot)
p2%>%
  insert_left(p4,width = 0.3)%>%insert_top(p3,height = 0.3)



#-----------------------------marker基因个性化可视3----------------------------
#热图1
markers <- c("ACKR1","RAMP2","SELE","VWF","PECAM1",
             "LUM","COL3A1","DCN","COL1A1","CFD",
             "KRT14","KRT5","S100A2","CSTA","SPRR1B",
             "CD69","CD52","CXCR4","PTPRC","HCST")
markers <- as.data.frame(markers)
markerdata <- ScaleData(Macrodata, features = as.character(unique(markers$markers)), assay = "RNA")
p <- DoHeatmap(markerdata,
               features = as.character(unique(markers$markers)),
               group.by = "celltype",
               assay = 'RNA')

#颜色改造
DoHeatmap(markerdata,
          features = as.character(unique(markers$markers)),
          group.by = "celltype",
          assay = 'RNA',
          group.colors = c("#00BFC4","#AB82FF","#00CD00","#C77CFF"))+
  scale_fill_gradientn(colors = c("white","grey","firebrick3"))

#分组调整
markerdata$celltype <- factor(x=markerdata$celltype,
                              levels = c("Endothelial","Fibroblast","Epithelial","Immune","Other"))
DoHeatmap(markerdata,
          features = as.character(unique(markers$markers)),
          group.by = "celltype",
          assay = 'RNA',
          size = 5,
          group.colors = c("#00BFC4","#AB82FF","#00CD00","#C77CFF"))+
  scale_fill_gradientn(colors = c("white","grey","firebrick3"))


#热图2-----------
library(ComplexHeatmap)
#作图数据提取
markers <- c("ACKR1",
             "RAMP2",
             "CLDN5",
             "TM4SF1",
             "PLVAP",
             "IFI27",
             "CLU",
             "AQP1",
             "GNG11",
             "VWF",
             "CLEC14A",
             "PECAM1",
             "SELE",
             "COL3A1",
             "LUM",
             "COL1A1",
             "COL1A2",
             "DCN",
             "SFRP2",
             "C1S",
             "COL6A2",
             "CXCL13",
             "CFD",
             "CCL5",
             "CCL4",
             "CXCR4",
             "PTPRC",
             "LYZ",
             "CD52",
             "HCST",
             "CD3D",
             "NKG7",
             "GZMA",
             "CD2",
             "S100A14",
             "KRT16",
             "LY6D",
             "LGALS7B",
             "SFN",
             "FXYD3",
             "DSP",
             "CALML3",
             "PITX1",
             "ALDH3A1",
             "DAPL1",
             "TRIM29",
             "PKP1",
             "PKP3",
             "DSC3",
             "ACTA2",
             "TAGLN",
             "TPM2",
             "MYH11",
             "RERGL",
             "RGS5",
             "FRZB",
             "LBH")

markers <- as.data.frame(markers)
markerdata <- ScaleData(Macrodata, features = as.character(unique(markers$markers)), assay = "RNA")
p <- DoHeatmap(markerdata,
               features = as.character(unique(markers$markers)),
               group.by = "celltype",assay = 'RNA')
exp <- p$data
library(reshape2)
exp <- dcast(exp,Identity+Cell~Feature, value.var = "Expression")#长数据转为宽数据
newexp <- exp[order(exp$Cell),]
library(tidyverse)
newexp <- separate(data = newexp, col = Cell, into = c("group", "cell"), sep = "_")#字符分割
newexp <- t(newexp[,-1])
colnames(newexp) <- newexp[2,]
newexp <-newexp[-1,]
newexp <-newexp[-1,]

newexp<-newexp[,-which(apply(newexp,2,function(x) all(is.na(x))))]#去除全部为NA的列
dim(newexp)
table(Macrodata$orig.ident)

#以上为数据提取小知识

#热图改造
library(Seurat)
library(stringr)   
library(dplyr)

markers <- c("ACKR1",
             "RAMP2",
             "CLDN5",
             "TM4SF1",
             "PLVAP",
             "IFI27",
             "CLU",
             "AQP1",
             "GNG11",
             "VWF",
             "CLEC14A",
             "PECAM1",
             "SELE",
             "COL3A1",
             "LUM",
             "COL1A1",
             "COL1A2",
             "DCN",
             "SFRP2",
             "C1S",
             "COL6A2",
             "CXCL13",
             "CFD",
             "CCL5",
             "CCL4",
             "CXCR4",
             "PTPRC",
             "LYZ",
             "CD52",
             "HCST",
             "CD3D",
             "NKG7",
             "GZMA",
             "CD2",
             "S100A14",
             "KRT16",
             "LY6D",
             "LGALS7B",
             "SFN",
             "FXYD3",
             "DSP",
             "CALML3",
             "PITX1",
             "ALDH3A1",
             "DAPL1",
             "TRIM29",
             "PKP1",
             "PKP3",
             "DSC3",
             "ACTA2",
             "TAGLN",
             "TPM2",
             "MYH11",
             "RERGL",
             "RGS5",
             "FRZB",
             "LBH")

all.markers  <- FindAllMarkers(Macrodata, 
                               only.pos = TRUE, 
                               min.pct = 0.25, 
                               logfc.threshold = 0.75)

sc_marker <- all.markers[markers,]
# 提取原始表达矩阵
exp <- GetAssayData(Macrodata, slot = "counts")
exp <- log10(exp + 1)
head(Macrodata$celltype)
new_celltype <- sort(Macrodata$celltype)
head(new_celltype)
cs_data <- as.matrix(exp[sc_marker$gene, names(new_celltype)])

ac=data.frame(cluster=new_celltype)
rownames(ac)=colnames(cs_data)

library(pheatmap)
pheatmap(cs_data,show_colnames =F,show_rownames = T,
         cluster_rows = F,
         cluster_cols = F,
         annotation_col=ac,
         border_color = "black")


library(ComplexHeatmap)
color = paletteer_d("ggsci::nrc_npg")[c(1,3,4,2,5)]
names(color) <- levels(new_celltype)
top_anno <- HeatmapAnnotation(cluster=anno_block(gp=gpar(fill=color),
                                                 labels = levels(new_celltype),
                                                 labels_gp = gpar(cex=0.5,color='white',fontsize = 18)))

Heatmap(cs_data,
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        show_column_names = FALSE,
        show_row_names = T,
        column_split = new_celltype,
        top_annotation = top_anno, 
        column_title = NULL,
        heatmap_legend_param = list(
          title='Expression',
          title_position='leftcenter-rot'),
        col = colorRampPalette(c("white","#66CCFF","#333366"))(100),
        border = "black",
        row_names_gp = gpar(fontsize = 8))

#-----------------------------marker基因个性化可视4---------------------------

plot1 <- UMAPPlot(Macrodata, label = T, pt.size = 1)
plot2 <- PCAPlot(Macrodata, label = T, pt.size = 1)
library(cowplot)
plot_grid(plot1,plot2)



markers <- c("ACKR1","RAMP2","SELE","VWF","PECAM1",
             "LUM","COL3A1","DCN","COL1A1","CFD",
             "KRT14","KRT5","S100A2","CSTA","SPRR1B",
             "CD69","CD52","CXCR4","PTPRC","HCST")



plot3 <- DimPlot(Macrodata, label = T, pt.size = 1)+
  NoLegend()+labs(x = "UMAP1", y = "UMAP2",title = "Celltype") +
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

library(ggsci)
library(ggplot2)
#nature版本
plot4 = plot3 + scale_color_npg()
#science版本
plot5 = plot3 +scale_color_aaas()
plot_grid(plot4,plot5)


library(paletteer)
pal <- paletteer_d("ggsci::nrc_npg")[c(1,3,4,9,5)]
plot6 <- DimPlot(Macrodata, label = T, pt.size = 1,cols = pal)+
  NoLegend()+labs(x = "UMAP1", y = "UMAP2",title = "Celltype") +
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

library(RColorBrewer)
cell_type_cols <- c(brewer.pal(9, "Set1"), 
                    "#FF34B3","#BC8F8F","#20B2AA","#00F5FF","#FFA500","#ADFF2F",
                    "#FF6A6A","#7FFFD4", "#AB82FF","#90EE90","#00CD00","#008B8B",
                    "#6495ED","#FFC1C1","#CD5HallmarkerC","#8B008B","#FF3030", "#7CFC00")  

plot7 <- DimPlot(Macrodata, label = T, pt.size = 1,cols = cell_type_cols)+
  NoLegend()+labs(x = "UMAP1", y = "UMAP2",title = "Celltype") +
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())
plot_grid(plot6,plot7)



color <- c('lightgrey', 'blue','seagreen2')#设置颜色  
plot8 <- FeaturePlot(Macrodata, features = 'ACKR1',cols = color, pt.size = 1)+  
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))#加边框 

cols = c("gray", "coral2")
plot9 <- FeaturePlot(Macrodata, features = 'ACKR1',cols = cols, pt.size = 1)+  
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))#加边框 
plot_grid(plot8,plot9)




#ggplot个性化UMAP图
allcolour=c("#20B2AA","#FFA500","#9370DB","#98FB98","#1E90FF","#7CFC00","#FFFF00",
            "#808000","#FF00FF","#FA8072","#7B68EE","#9400D3","#800080","#A0522D","#D2B48C","#D2691E","#87CEEB","#40E0D0","#5F9EA0",
            "#FF1493","#0000CD","#008B8B","#FFE4B5","#8A2BE2","#228B22","#E9967A","#4682B4","#32CD32","#F0E68C","#FFFFE0","#EE82EE",
            "#FF6347","#6A5ACD","#9932CC","#8B008B","#8B4513","#DEB887")
all=c("#808000","#FF00FF","#FA8072","#7B68EE","#9400D3","#800080","#A0522D","#D2B48C","#D2691E","#87CEEB","#40E0D0","#5F9EA0",
      "#FF1493","#0000CD","#008B8B","#FFE4B5","#8A2BE2","#228B22","#E9967A","#4682B4","#32CD32","#F0E68C","#FFFFE0","#EE82EE",
      "#FF6347","#6A5ACD","#9932CC","#8B008B","#8B4513","#DEB887")
DimPlot(NCsce, pt.size = 1.5, cols = allcolour)

umap = NCsce@reductions$umap@cell.embeddings %>% 
  as.data.frame() %>%
  cbind(cell_type = NCsce@meta.data$celltype)

ggplot(umap, aes(x= UMAP_1 , y = UMAP_2 ,fill = cell_type))+
  geom_point(size = 3,colour="grey35",shape=21) +
  scale_fill_manual(values = allcolour)+ 
  theme_bw()+
  theme(panel.grid =element_blank(),
        panel.border = element_blank(),
        axis.text.y = element_blank(),#去除标签
        axis.ticks.y = element_blank(),#去除刻度
        axis.ticks.x = element_blank(),
        axis.text.x = element_blank())+
  labs(x='', y='')


#------------------------------细胞比例-----------------------------------------
#---细胞比例可视化1---
table(Macrodata$orig.ident)#查看各组细胞数
prop.table(table(Idents(Macrodata)))
table(Idents(Macrodata), Macrodata$orig.ident)#各组不同细胞群细胞数
Cellratio <- prop.table(table(Idents(Macrodata), Macrodata$orig.ident), margin = 2)#计算各组样本不同细胞群比例
Cellratio <- as.data.frame(Cellratio)

colourCount = length(unique(Cellratio$Var1))
library(ggplot2)
ggplot(Cellratio) + 
  geom_bar(aes(x =Var2, y= Freq, fill = Var1),stat = "identity",width = 0.7,size = 0.5,colour = '#222222')+ 
  theme_classic() +
  labs(x='Sample',y = 'Ratio')+
  coord_flip()+
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"))

#---细胞比例可视化2---
table(Macrodata$orig.ident)#查看各组细胞数
prop.table(table(Idents(Macrodata)))
table(Idents(Macrodata), Macrodata$orig.ident)#各组不同细胞群细胞数
Cellratio <- prop.table(table(Idents(Macrodata), Macrodata$orig.ident), margin = 2)#计算各组样本不同细胞群比例
Cellratio <- data.frame(Cellratio)
library(reshape2)
cellper <- dcast(Cellratio,Var2~Var1, value.var = "Freq")#长数据转为宽数据
rownames(cellper) <- cellper[,1]
cellper <- cellper[,-1]


###添加分组信息
sample <- c("BM1","BM2","BM3","GM1","GM2","GM3")
group <- c("BM","BM","BM","GM","GM","GM")
samples <- data.frame(sample, group)#创建数据框

rownames(samples)=samples$sample
cellper$sample <- samples[rownames(cellper),'sample']#R添加列
cellper$group <- samples[rownames(cellper),'group']#R添加列

###作图展示
pplist = list()
Macro_groups = c('Endothelial','Fibroblast','Immune','Epithelial','Other')
library(ggplot2)
library(dplyr)
library(ggpubr)
for(group_ in Macro_groups){
  cellper_  = cellper %>% select(one_of(c('sample','group',group_)))#选择一组数据
  colnames(cellper_) = c('sample','group','percent')#对选择数据列命名
  cellper_$percent = as.numeric(cellper_$percent)#数值型数据
  cellper_ <- cellper_ %>% group_by(group) %>% mutate(upper =  quantile(percent, 0.75), 
                                                      lower = quantile(percent, 0.25),
                                                      mean = mean(percent),
                                                      median = median(percent))#上下分位数
  print(group_)
  print(cellper_$median)
  
  pp1 = ggplot(cellper_,aes(x=group,y=percent)) + #ggplot作图
    geom_jitter(shape = 21,size=4,aes(fill=group),width = 0.25) + 
    stat_summary(fun=mean, geom="point", color="black") +
    theme_cowplot() +
    theme(axis.text = element_text(size = 12),axis.title = element_text(size = 12),legend.text = element_text(size = 12),
          legend.title = element_text(size = 12),plot.title = element_text(size = 12,face = 'plain'),legend.position = 'none') + 
    labs(title = group_,y='Percentage') +
    geom_errorbar(aes(ymin = lower, ymax = upper),col = "black",width = 0.25)
  
  ###组间t检验分析
  labely = max(cellper_$percent)
  compare_means(percent ~ group,  data = cellper_)
  my_comparisons <- list( c("GM", "BM") )
  pp1 = pp1 + stat_compare_means(comparisons = my_comparisons,size = 3,method = "t.test")
  pplist[[group_]] = pp1
}

library(cowplot)
plot_grid(pplist[['Endothelial']],
          pplist[['Fibroblast']],
          pplist[['Immune']],
          pplist[['Epithelial']],
          pplist[['Other']])


#---细胞比例可视化3----------------
table(scedata$orig.ident)#查看各组细胞数
prop.table(table(Idents(scedata)))
table(Idents(scedata), scedata$orig.ident)#各组不同细胞群细胞数
Cellratio <- prop.table(table(Idents(scedata), scedata$orig.ident), margin = 2)#计算各组样本不同细胞群比例
Cellratio <- as.data.frame(Cellratio)
#cellratio重命名
colnames(Cellratio) <- c("celltype","sample","ratio")
allcolour=c("#DC143C","#0000FF","#20B2AA","#FFA500","#9370DB","#98FB98","#F08080","#1E90FF","#7CFC00","#FFFF00",
            "#808000","#FF00FF","#FA8072","#7B68EE","#9400D3","#800080","#A0522D","#D2B48C","#D2691E","#87CEEB","#40E0D0","#5F9EA0",
            "#FF1493","#0000CD","#008B8B","#FFE4B5","#8A2BE2","#228B22","#E9967A","#4682B4","#32CD32","#F0E68C","#FFFFE0","#EE82EE",
            "#FF6347","#6A5ACD","#9932CC","#8B008B","#8B4513","#DEB887")
library(ggplot2)
p <- ggplot(Cellratio) + 
  geom_bar(aes(x =sample, y= ratio, fill = celltype),stat = "identity",width = 0.7,size = 0.5,colour = '#222222')+ 
  theme_classic() +
  labs(x='Sample',y = 'Ratio')+
  scale_fill_manual(values = allcolour)+
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"))

library(tidyr)
cell <- spread(data=Cellratio,key=sample,value=ratio) 
rownames(cell) <- cell[,1]
cell <- cell[,-1]
cell <- cell[c('Mast','Neutrophil','mDC','T cell','Macrophage'),]#按照柱状图从低到高排列

#计算y轴累计节点值
BM1 <-  cumsum(cell[,1])
BM2 <-  cumsum(cell[,2])
BM3 <-  cumsum(cell[,3])
GM1 <-  cumsum(cell[,4])
GM2 <-  cumsum(cell[,5])
GM3 <-  cumsum(cell[,6])
#构建连接线数据
variable <- rev(unique(Cellratio$celltype))
link <- data.frame(variable = variable,
                   BM1=BM1,
                   BM2=BM2,
                   BM3=BM3,
                   GM1=GM1,
                   GM2=GM2,
                   GM3=GM3)
link <- link[-5,]

p + geom_segment(data = link,
                 aes(x = 1.35,xend = 1.65,y = BM1,yend = BM2),
                 size = 1 ,color = 'black') +
  geom_segment(data = link,
               aes(x = 2.35,xend = 2.65,y = BM2,yend = BM3),
               size = 1 ,color = 'black') +
  geom_segment(data = link,
               aes(x = 3.35,xend = 3.65,y = BM3,yend = GM1),
               size = 1 ,color = 'black') +
  geom_segment(data = link,
               aes(x = 4.35,xend = 4.65,y = GM1,yend = GM2),
               size = 1 ,color = 'black')+
  geom_segment(data = link,
               aes(x = 5.35,xend = 5.65,y = GM2,yend = GM3),
               size = 1 ,color = 'black')




#------------------------------细胞亚群分析----------------------------------------
#method1传统
library(Seurat)
immune <- subset(Macrodata, celltype=="Immune")

#这里需要注意一个问题，也是所有单细胞中需要注意的问题，就是使用subset函数提取细胞
#或者其他方式提取多个亚群
# immune <- Macrodata[,Idents(Macrodata) %in% c( "T cells" ,  "Mast" )]

#我们提取细胞之后，虽然拿到了细胞，但是table细胞数的时候发现，
#其他细胞也在，只是数量显示0，这一般没有啥影响，但是在做其他分析的时候会有问题，所以加一句代码处理一下

immune@meta.data$celltype = droplevels(immune@meta.data$celltype, 
                                            exclude = setdiff(levels(immune@meta.data$celltype),
                                                              unique(immune@meta.data$celltype)))

immune <- ScaleData(immune, vars.to.regress = c("nCount_RNA", "percent.mt"), verbose = FALSE)
immune <- FindVariableFeatures(immune, nfeatures = 4000)
immune <- RunPCA(immune, npcs = 50, verbose = FALSE)
immune <- FindNeighbors(immune, reduction = "pca", dims = 1:50)
immune <- FindClusters(immune, 
                       resolution = seq(from = 0.1, 
                                        to = 1.0, 
                                        by = 0.2))
immune <- RunUMAP(immune, reduction = "pca", dims = 1:50)
library(clustree)
clustree(immune)
Idents(immune) <- "RNA_snn_res.0.5"
immune$seurat_clusters <- immune@active.ident
DimPlot(immune, label = T,pt.size = 1)


immune_cellmarker <- c("CD3D",'CD3E','CD2',"CD4","CD8A",#T cell
                       'CD79A','MZB1','MS4A1','CD79B',#B cell
                       'FOXP3',"IL32",'TNFRSF18','TNFRSF4',#Treg
                       'IL17A','IL17F','CD40LG',#Th17
                       'S100A8','CXCL8','SOD2','NAMPT',#Neutrophil
                       'SEPP1','C1QA','APOE','CD14','RNASE1',#Macrophage
                       'TPSAB1','TPSB2','CPA3','HPGDS',#Mast
                       'HLA-DRA','HLA-DPB1','CST3','HLA-DPA1',#mDC
                       'PTGDS','SOX4','GZMB','IRF7',#pDC
                       'IGHA1','IGHG1',"IGHG2",#Plasma
                       'KLRF1','KLRD1','XCL2','XCL1'#NK
)
library(ggplot2)
DotPlot(immune, features = immune_cellmarker)+
  theme_bw()+
  theme(panel.grid = element_blank(), axis.text.x=element_text(hjust = 1,vjust=0.5,angle=90))+
  labs(x=NULL,y=NULL)+guides(size=guide_legend(order=3))+
  scale_color_gradientn(values = seq(0,1,0.2),colours = c('#330066','#336699','#66CC66','#FFCC33'))

DefaultAssay(immune) <- "RNA"
all.markers  <- FindAllMarkers(immune, 
                               only.pos = TRUE, 
                               min.pct = 0.25, 
                               logfc.threshold = 0.75)
write.csv(all.markers, file = "immune.all.markers.markers.csv")



immune <- subset(immune, idents = c("1","8","9"), invert = TRUE)
new.cluster.ids <- c("0"="Macrophage", 
                     "2"="T cell", 
                     "3"="Macrophage", 
                     "4"="mDC", 
                     "5"="Neutrophil", 
                     "6"="Macrophage", 
                     "7"="Macrophage", 
                     "10"="Mast")
immune <- RenameIdents(immune, new.cluster.ids)                        
immune$celltype <- immune@active.ident
DimPlot(immune, label = T,pt.size = 1,group.by = "celltype")

#########互作----cellcall
library(devtools)
devtools::install_github("ShellyCoder/cellcall")
library(cellcall)
BM_immune <- subset(immune, group=="BM")
test <- CreateObject_fromSeurat(Seurat.object= BM_immune, #seurat对象
                                slot="counts", 
                                cell_type="celltype", #细胞类型
                                data_source="UMI",
                                scale.factor = 10^6, 
                                Org = "Homo sapiens") #物种信息


mt <- TransCommuProfile(object = test,
                        pValueCor = 0.05,
                        CorValue = 0.1,
                        topTargetCor=1,
                        p.adjust = 0.05,
                        use.type="median",
                        probs = 0.9,
                        method="mean",
                        IS_core = TRUE,
                        Org = 'Homo sapiens')


#有多少细胞类型就设置多少个颜色
cell_color <- data.frame(color=c("#FF34B3","#BC8F8F","#20B2AA","#00F5FF","#FFA500"), stringsAsFactors = FALSE)
rownames(cell_color) <- c("Macrophage","T cell","mDC","Neutrophil","Mast")
#绘制互作图
ViewInterCircos(object = mt, font = 2, cellColor = cell_color, 
                lrColor = c("#F16B6F", "#84B1ED"),
                arr.type = "big.arrow",arr.length = 0.04,
                trackhight1 = 0.05, slot="expr_l_r_log2_scale",
                linkcolor.from.sender = TRUE,
                linkcolor = NULL, gap.degree = 0.5, #细胞类型多的话设置小点，不然图太大画不出来
                trackhight2 = 0.032, track.margin2 = c(0.01,0.12), DIY = FALSE)


#可视化互作受配体关系
viewPheatmap(object = mt, slot="expr_l_r_log2_scale", show_rownames = T,
             show_colnames = T,treeheight_row=0, treeheight_col=10,
             cluster_rows = T,cluster_cols = F,fontsize = 12,angle_col = "45",  
             main="score")


#=============================================
#单细胞亚群分析----重新去批次降维
#=============================================
DF=subset(DF.integrated,ident=3)#提取亚群
DefaultAssay(DF)="RNA"
DF.list<-SplitObject(DF, split.by = "orig.ident")
for(i in names(DF.list)){DF.list[[i]] <- SCTransform(DF.list[[i]],method = "glmGamPoi")}
DF.features <- SelectIntegrationFeatures(object.list = DF.list, nfeatures = 100)
DF.list <- PrepSCTIntegration(object.list = DF.list, anchor.features = DF.features)
DF.anchors <- FindIntegrationAnchors(object.list = DF.list, normalization.method = "SCT",anchor.features = DF.features,k.score=7,dims = 1:7)
DF.integrated <- IntegrateData(anchorset = DF.anchors, normalization.method = "SCT",verbose = FALSE, dims = 1:7,k.weight = 7)  
DF.integrated <- RunPCA(DF.integrated, verbose = FALSE, npcs = 50)
ElbowPlot(object = DF.integrated,ndim=50)
npc=15
DF.integrated <- RunUMAP(DF.integrated, dims = 1:npc,return.model=TRUE)
DF.integrated <- FindNeighbors(object = DF.integrated, dims = 1:npc,k.param=20)
DF.integrated <- FindClusters(object = DF.integrated, resolution = 0.05,n.start=100)
DimPlot(object = DF.integrated, reduction = "umap",label = TRUE,label.size=7,pt.size = 0.8)
K=list();for(i in 1:3){K[[i]]<-FindMarkers(DF.integrated, ident.1 = i-1,only.pos=TRUE ,logfc.threshold=0.25,min.pct=0.25,min.diff.pct=0.25)}
enrichGO.list=list();for(i in 1:3){enrichGO.list[[i]]=enrichGO(rownames(K[[i]]),ont="BP",OrgDb=org.Hs.eg.db,keyType = "SYMBOL")}


#----------------------差异基因分析及可视化-------------------------------
DimPlot(object = Macrodata,label = T,pt.size = 1)+
  labs(x = "UMAP1", y = "UMAP2",title = 'celltype') + 
  theme(legend.position = c(14,0),
        legend.justification = c(0,1),
        panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))
#DEGs
Immune <- subset(Macrodata, celltype=="Immune")
diff_Immune <- FindMarkers(Immune, min.pct = 0.25, 
                           logfc.threshold = 0.25,
                           group.by = "group",
                           ident.1 ="GM",
                           ident.2="BM")


BiocManager::install('EnhancedVolcano')
library(EnhancedVolcano)
EnhancedVolcano(diff_Fibroblast,
                lab = rownames(diff_Fibroblast),
                x = 'avg_log2FC',
                y = 'p_val_adj',
                pCutoff = 0.05,
                FCcutoff = 0.5,
                pointSize = 3.0,
                labSize = 6.0,
                title = 'diff_Fibroblast')

#Endothelial  Fibroblast      Immune  Epithelial       Other 


diff_Immune$celltype <- "Immune"
diff_cell<-rbind(diff_Endothelial,diff_Epithelial,diff_Fibroblast,diff_Immune)
diff_cell$GENE <- rownames(diff_cell)
head(diff_cell)

#显著性
diff_cell$label <- ifelse(diff_cell$p_val_adj<0.01,"adjust P-val<0.01","adjust P-val>=0.01")
top10_Epithelial <- filter(diff_cell,celltype=="Epithelial") %>% 
  distinct(GENE,.keep_all = T) %>% 
  top_n(10,abs(avg_log2FC))

top10 <- rbind(top10_Endothelial,top10_Epithelial,top10_Fibroblast,top10_Immune)
diff_cell$size <- case_when(!(diff_cell$GENE %in% top10$GENE)~ 1,
                            diff_cell$GENE %in% top10$GENE ~ 2)

#提取非Top10的基因表格；
dt <- filter(diff_cell,size==1)
head(dt)


p <- ggplot()+
  geom_jitter(data = dt,
              aes(x = celltype, y = avg_log2FC, color = label),
              size = 0.85,
              width =0.4)+
  geom_jitter(data = top10,
              aes(x = celltype, y = avg_log2FC, color = label),
              size = 1,
              width =0.4)


#根据图p中log2FC区间确定背景柱长度：
dfbar<-data.frame(x=c("Endothelial","Epithelial","Fibroblast","Immune"),
                  y=c(4.5,4,3.8,3.8))
dfbar1<-data.frame(x=c("Endothelial","Epithelial","Fibroblast","Immune"),
                   y=c(-6,-5.5,-5.5,-5))
#绘制背景柱：
p1 <- ggplot()+
  geom_col(data = dfbar,
           mapping = aes(x = x,y = y),
           fill = "#dcdcdc",alpha = 0.6)+
  geom_col(data = dfbar1,
           mapping = aes(x = x,y = y),
           fill = "#dcdcdc",alpha = 0.6)



p2 <- ggplot()+
  geom_col(data = dfbar,
           mapping = aes(x = x,y = y),
           fill = "#dcdcdc",alpha = 0.6)+
  geom_col(data = dfbar1,
           mapping = aes(x = x,y = y),
           fill = "#dcdcdc",alpha = 0.6)+
  geom_jitter(data = dt,
              aes(x = celltype, y = avg_log2FC, color = label),
              size = 0.85,
              width =0.4)+
  geom_jitter(data = top10,
              aes(x = celltype, y = avg_log2FC, color = label),
              size = 1,
              width =0.4)


#添加X轴的cluster色块标签：
dfcol<-data.frame(x=c("Endothelial","Epithelial","Fibroblast","Immune"),
                  y=0,
                  label=c("Endothelial","Epithelial","Fibroblast","Immune"))
mycol <- c("#E64B357F","#00A0877F","#3Hallmarker4887F","#F39B7F7F")
p3 <- p2 + geom_tile(data = dfcol,
                     aes(x=x,y=y),
                     height=0.8,
                     color = "black",
                     fill = mycol,
                     alpha = 0.6,
                     show.legend = F)
p3


library(ggrepel)
#给每个Cluster差异表达前Top10基因加上标签：
p4 <- p2 + geom_tile(data = dfcol,
                     aes(x=x,y=y),
                     height=0.8,
                     color = "black",
                     fill = mycol,
                     alpha = 0.6,
                     show.legend = F)+
  geom_text_repel(
    data=top10,
    aes(x=celltype,y=avg_log2FC,label=GENE),
    size =3,
    arrow = arrow(length = unit(0.008, "npc"),
                  type = "open", ends = "last")
  )
p4




p5 <- p4 +
  scale_color_manual(name=NULL,
                     values = c("red","black"))
p5



p6 <- p5+
  labs(x="celltype",y="avg_log2FC")+
  geom_text(data=dfcol,
            aes(x=x,y=y,label=label),
            size =3,
            color ="white")
p6



p7 <- p4 +
  scale_color_manual(name=NULL,
                     values = c("red","grey"))+
  labs(x="celltype",y="avg_log2FC")+
  geom_text(data=dfcol,
            aes(x=x,y=y,label=label),
            size =4,
            color ="white")+
  theme_minimal()+
  theme(
    axis.title = element_text(size = 12,
                              color = "black",
                              face = "bold"),
    axis.line.y = element_line(color = "black",
                               size = 0.8),
    axis.line.x = element_blank(),
    axis.text.x = element_blank(),
    panel.grid = element_blank(),
    legend.position = "top",
    legend.direction = "vertical",
    legend.justification = c(1,0),
    legend.text = element_text(size = 12)
  )
p7



#-----差异基因显示细胞比例---------------------------------
#DEGs
#levels(immune@meta.data$celltype)
#"Macrophage" "T cell"     "mDC"        "Neutrophil" "Mast"  

Macrophage <- subset(immune, celltype=='Macrophage')
Macrophage <- FindMarkers(Macrophage, min.pct = 0, 
                          logfc.threshold = 0,
                          group.by = "group",
                          ident.1 ="GM",
                          ident.2="BM")

setwd("F:/生物信息学/公众号cell单细胞实践/差异细胞比例热图")
write.csv(mDC, file="mDC.csv")

genes <- c("CD3D",'CD3E','CD2',"CD4","CD8A",
           'CD79A','MZB1','MS4A1','CD79B',
           'FOXP3',"IL32",'TNFRSF18','TNFRSF4',
           'IL17A','IL17F','CD40LG',
           'S100A8','CXCL8','SOD2','NAMPT',
           'SEPP1','C1QA','APOE','CD14','RNASE1',
           'TPSAB1','TPSB2','CPA3','HPGDS',
           'HLA-DRA','HLA-DPB1','CST3','HLA-DPA1',
           'PTGDS','SOX4','GZMB','IRF7',
           'IGHA1','IGHG1',"IGHG2",
           'KLRF1','KLRD1','XCL2','XCL1')

Macrophage <- Macrophage[genes, ]
write.csv(mDC, file = "mDC.csv")

A <- read.csv("mDC.csv", header = T, row.names = 1)
library(pheatmap)
pheatmap(A, color = colorRampPalette(c("white","red"))(100),
         border_color = "black", cluster_cols = F,
         display_numbers = TRUE)


library(ComplexHeatmap)
Heatmap(A, name = "mat", col = colorRampPalette(c("white","red"))(100),
        cell_fun = function(j, i, x, y, width, height, fill) {
          grid.text(sprintf("%.1f", A[i, j]), x, y, gp = gpar(fontsize = 10))
        },
        heatmap_legend_param = list(
          title='Expression \n Ratio',
          title_position='topcenter'),
        border = 'black',
        row_names_gp = gpar(fontsize = 10),
        border_gp = gpar(col = "black"))




#------------------气泡点图--------------------

immune <- subset(immune,celltype=='Mast',invert=T)
DefaultAssay(immune) <- "RNA"
markers <- FindAllMarkers(immune, logfc.threshold = 0.25, min.pct = 0.25, only.pos = T)
top5 <- markers %>% group_by(cluster) %>% top_n(5, avg_log2FC)
library(ggplot2)
p <- DotPlot(immune, features = top5$gene,
             cols = my36colors, group.by = "celltype", split.by = "orig.ident")+coord_flip()
exp <- p$data
library(forcats)
exp$features.plot <- as.factor(exp$features.plot)
exp$features.plot <- fct_inorder(exp$features.plot)

exp$id <- as.factor(exp$id)
exp$id <- fct_inorder(exp$id)


ggplot(exp,aes(x=id,y= features.plot))+
  geom_point(aes(size=`pct.exp`,
                 color=`avg.exp.scaled`))+
  geom_point(aes(size=`pct.exp`,color=`avg.exp.scaled`),
             shape=21,color="black",stroke=1)+
  theme(panel.background =element_blank(),
        axis.line=element_line(colour="black", size = 1),
        panel.grid = element_blank(),
        axis.text.x=element_text(size=11,color="black",angle=90), 
        axis.text.y=element_text(size=11,color="black"))+
  scale_color_gradientn(colors = colorRampPalette(c("white", "#00C1D4", "#FFED99","#FF7600"))(10))+
  labs(x=NULL,y=NULL)


#c("#1E3163", "#00C1D4", "#FFED99","#FF7600")


p1 <- ggplot(exp,aes(x=id,y= features.plot))+
  geom_point(aes(size=`pct.exp`,
                 color=`avg.exp.scaled`))+
  geom_point(aes(size=`pct.exp`,color=`avg.exp.scaled`),
             shape=21,color="black",stroke=1)+
  theme(panel.background =element_blank(),
        axis.line=element_line(colour="black"),
        panel.grid = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y=element_text(size=11,color="black"))+
  scale_color_gradientn(colors = colorRampPalette(c("white", "#00C1D4", "#FFED99","#FF7600"))(10))+
  labs(x=NULL,y=NULL)+ 
  geom_vline(xintercept=c(-3,6.5,12.5,18.5,24.5), linetype="dotted",size=1)







p2 <- p1+  
  geom_rect(aes(xmin = 1 - 0.6, xmax = 6 + 0.5, ymin = 1 - 0.6, ymax = 5 + 0.5),
            fill = "transparent", color = "black", size = 0.5)+
  geom_rect(aes(xmin = 7 - 0.5, xmax = 12 + 0.5, ymin = 6 - 0.5, ymax =10 + 0.5),
            fill = "transparent", color = "black", size = 0.5)+
  geom_rect(aes(xmin = 13 - 0.5, xmax = 18 + 0.5, ymin = 11 - 0.5, ymax =15 + 0.5),
            fill = "transparent", color = "black", size = 0.5)+
  geom_rect(aes(xmin = 19 - 0.5, xmax = 24 + 0.5, ymin = 16 - 0.5, ymax =20 + 0.5),
            fill = "transparent", color = "black", size = 0.5)+
  scale_x_discrete(labels = c('','','',"Macrophage",'','',
                              '','','',"T cell",'','',
                              '','','','mDC','','',
                              '','','','Neutrophil','',''))+
  theme(axis.text.x = element_text(angle=45,
                                   vjust=1, 
                                   size=11,
                                   hjust=1,
                                   color = 'black')) 







my36colors <-c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', '#476D87',
               '#E95C59', '#E59CC4', '#AB3282', '#23452F', '#BD956A', '#8C549C', '#585658',
               '#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', '#58A4C3', '#E4C755', '#F7F398',
               '#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
               '#712820', '#DCC1DD', '#CCE0F5',  '#CCC9E6', '#625D9E', '#68A180', '#3A6963',
               '#968175')


library(dplyr)
library(ggplot2)

group <- colnames(exp) %>% as.data.frame() %>% 
  mutate(group=c(rep("BM1",1),rep("BM2",1),rep("BM3",1),rep("GM1",1),rep("GM2",1),rep('GM3',1)),4) %>%
  mutate(p="group") %>%
  ggplot(aes(.,y=p,fill=group))+
  geom_tile() + 
  theme_minimal()+xlab(NULL) + ylab(NULL) +
  theme(axis.text.x = element_blank(),
        axis.text.y=element_blank())+
  theme(legend.position = "none")



p2$layout$clip[grep("panel-2-\\d+", p2$layout$name)] <- "off" 
top <- ggplotGrob(group)
library(aplot)#拼图
p2 +annotation_custom(top,xmin=0,xmax=7,ymin=20,ymax = 22)+
  annotation_custom(top,xmin=6.1,xmax=13,ymin=20,ymax = 22)+
  annotation_custom(top,xmin=12.1,xmax=19,ymin=20,ymax = 22)+
  annotation_custom(top,xmin=18.1,xmax=25,ymin=20,ymax = 22)+
  theme(legend.direction = 'horizontal',
        legend.position = 'bottom',
        legend.justification=c(1,2))



#-----------------------------Monocle2拟时分析-------------------------------------------

setwd("D:/KS项目/公众号文章/monocle2更新版")
library(Seurat)
install.packages("C:/Users/Downloads/monocle_2.26.0.tar.gz", repos = NULL, type = "source")
library(monocle)
devtools::load_all("C:/Users/tq199/AppData/Local/R/win-library/4.2/monocle")
library(dplyr)
# #提取文件做monocle分析
# #基因表达矩阵
# mouse_expr<-as.sparse(mouse_data[["RNA"]]@counts)
# #分组信息
# mouse_idents<-mouse_data@meta.data
# #基因信息
# mouse_features <-as.matrix(mouse_expr[,1])
# mouse_features[,1] <-row.names(mouse_features)
# colnames(mouse_features)[1] <-c("gene_short_name")
# mouse_features<-data.frame(mouse_features)
# 
# 
# #创建monocle文件
# mouse_idents <- new("AnnotatedDataFrame", data = mouse_idents)
# mouse_features <- new("AnnotatedDataFrame", data = mouse_features)
# mouse_monocle <- newCellDataSet(as.matrix(mouse_expr),
#                                 phenoData = mouse_idents, 
#                                 featureData = mouse_features, 
#                                 expressionFamily=negbinomial.size())
#===========================================================================
#直接构建monocle对象的函数
seurat_to_monocle <- function(otherCDS, assay, slot, lowerDetectionLimit = 0, import_all = FALSE) {
  if(class(otherCDS)[1] == 'Seurat') {
    requireNamespace("Seurat")
    data <- GetAssayData(otherCDS, assay = assay, slot = slot)
    data <- data[rowSums(as.matrix(data)) != 0,]
    pd <- new("AnnotatedDataFrame", data = otherCDS@meta.data)
    fData <- data.frame(gene_short_name = row.names(data), row.names = row.names(data))
    fd <- new("AnnotatedDataFrame", data = fData)
    if(all(data == floor(data))) {
      expressionFamily <- negbinomial.size()
    } else if(any(data < 0)){
      expressionFamily <- uninormal()
    } else {
      expressionFamily <- tobit()
    }
    valid_data <- data[, row.names(pd)]
    monocle_cds <- newCellDataSet(data,
                                  phenoData = pd, 
                                  featureData = fd,
                                  lowerDetectionLimit=lowerDetectionLimit,
                                  expressionFamily=expressionFamily)
    if(import_all) {
      if("Monocle" %in% names(otherCDS@misc)) {
        otherCDS@misc$Monocle@auxClusteringData$seurat <- NULL
        otherCDS@misc$Monocle@auxClusteringData$scran <- NULL
        monocle_cds <- otherCDS@misc$Monocle
        mist_list <- otherCDS
      } else {
        mist_list <- otherCDS
      }
    } else {
      mist_list <- list()
    } 
  } 
  return(monocle_cds)
}

mouse_monocle_fun <- seurat_to_monocle(mouse_data, assay = "RNA", slot = "counts")

#===========================================================================

#Estimate size factors and dispersions
mouse_monocle <- estimateSizeFactors(mouse_monocle_fun)
mouse_monocle <- estimateDispersions(mouse_monocle)


#质量控制
mouse_monocle <- detectGenes(mouse_monocle, min_expr = 0.1)#至少10%的表达，这一步完成之后，会出现num_cells_expressed这一列
print(head(fData(mouse_monocle)))
print(head(pData(mouse_monocle)))
expressed_genes <- row.names(subset(fData(mouse_monocle), num_cells_expressed >= 10))
pData(mouse_monocle)$Total_mRNAs <- Matrix::colSums(exprs(mouse_monocle))#将UMI加入cds
mouse_monocle <- mouse_monocle[,pData(mouse_monocle)$Total_mRNAs < 1e6]#阈值按照自己实际情况


#选差异基因(可以使用多个方法),主要是用于后期order cell，可自定义
#====================method1====================================================
#monocle计算高变基因
cds_monocle <- mouse_monocle
disp_table <- dispersionTable(cds_monocle)
unsup_clustering_genes <- subset(disp_table, mean_expression >= 0.1)#meanexpression筛选标准按自己情况
head(unsup_clustering_genes)
cds_monocle <- setOrderingFilter(cds_monocle, unsup_clustering_genes$gene_id)
save(cds_monocle, file = 'cds_monocle.RData')
#====================method2====================================================
#使用seurat计算
cds_seurat <- mouse_monocle
seurat_variable_genes <- VariableFeatures(FindVariableFeatures(mouse_data, assay = "RNA"), assay = "RNA")
cds_seurat <- setOrderingFilter(cds_seurat, seurat_variable_genes)
plot_ordering_genes(cds_DGT)
save(cds_seurat, file = 'cds_seurat.RData')

#====================method3====================================================
#differentialGeneTest
cds_DGT <- mouse_monocle
diff_test_res <- differentialGeneTest(cds_DGT,fullModelFormulaStr = "~celltype")
ordering_genes <- row.names (subset(diff_test_res, qval < 0.01))
# ordering_genes <- row.names(diff_test_res)[order(diff_test_res$qval)][1:2000]#或者选择前多少的基因
cds_DGT <- setOrderingFilter(cds_DGT, ordering_genes)
plot_ordering_genes(cds_DGT)
save(cds_DGT, file = "cds_DGT.RData")

#################################################################################
#接下来我们以第三种方法进行
#降维,排序
cds_DGT <- reduceDimension(cds_DGT, max_components = 2,reduction_method = 'DDRTree')
cds_DGT <- orderCells(cds_DGT)
cds_DGT <- orderCells(cds_DGT, root_state = NULL, num_paths = NULL, reverse = T) 


# #假设我们已经知道根了，就可以指定，这里我指定细胞群
# GM_state <- function(cds){
#   if (length(unique(pData(cds)$State)) > 1){
#     T0_counts <- table(pData(cds)$State, pData(cds)$celltype)[,"PMN(7)"]
#     return(as.numeric(names(T0_counts)[which
#                                        (T0_counts == max(T0_counts))]))
#   } else {
#     return (1)
#   }
# }
# 
# cds_DGT <- orderCells(cds_DGT, root_state = GM_state(cds_DGT))

#################################################################################
#初步可视化
plot_cell_trajectory(cds_DGT, cell_size = 2.2, color_by = "celltype") +
  facet_wrap(~celltype, nrow = 2)
plot_cell_trajectory(cds_DGT, color_by = "Pseudotime")
plot_cell_trajectory(cds_DGT, color_by = "orig.ident",cell_link_size = 1.5)
plot_cell_trajectory(cds_DGT, color_by = "State")

#基因表达拟时图
plot_cell_trajectory(cds_DGT, markers = "Il1b",use_color_gradient=T,cell_size = 1,cell_link_size = 1.5)
#各个分组拟时图
plot_cell_trajectory(cds_DGT, color_by = "orig.ident") + facet_wrap(~orig.ident, nrow = 2)



#################################################################################
#查看随着pseudotime变化的基因
cds_DGT_pseudotimegenes <- differentialGeneTest(cds_DGT,fullModelFormulaStr = "~sm.ns(Pseudotime)")
cds_DGT_pseudotimegenes_sig <- subset(cds_DGT_pseudotimegenes, qval < 0.01)
write.csv(cds_DGT_pseudotimegenes_sig,"cds_DGT_pseudotimegenes_sig.csv")

#筛选一些基因去做图，这里完全是为了作图，实际展示基因按照自己按要求
cds_DGT_pseudotimegenes_sig <- subset(cds_DGT_pseudotimegenes, qval < 1e-320)
Time_genes <- cds_DGT_pseudotimegenes_sig %>% pull(gene_short_name) %>% as.character()
p <- plot_pseudotime_heatmap(cds_DGT[Time_genes,], 
                             num_cluster = 4, 
                             show_rownames = T, 
                             return_heatmap = T)



#################################################################################
#查看在分叉处的差异基因
BEAM_res <- BEAM(cds_DGT, branch_point = 1, cores = 1)
BEAM_res <- BEAM_res[order(BEAM_res$qval),]
BEAM_res <- BEAM_res[,c("gene_short_name", "pval", "qval")]
write.csv(BEAM_res,file = "BEAM_res.csv")
plot_genes_branched_heatmap(mouse_monocle[row.names(subset(BEAM_res, qval < 1e-120)),],
                            branch_point = 1,
                            num_clusters = 6,
                            cores = 1,
                            use_gene_short_name = T,
                            show_rownames = T)
# colorRampPalette(c("steelblue", "white","darkorange2", "orangered4"))(100)




#--------------------------------基因评分及AUC score------------------------------------
#AUC score
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("AUCell",force = TRUE)
library(AUCell)
library(clusterProfiler)
library(ggplot2)


cells_rankings <- AUCell_buildRankings(immune@assays$RNA@data)  # 关键一???
setwd('F:/生物信息学/公众号cell单细胞实践')
##load gene set, e.g. GSEA lists from BROAD
Hallmarker <- read.gmt("h.all.v7.5.1.symbols.gmt") ## ALL  GO  tm


geneSets <- lapply(unique(Hallmarker$term), function(x){print(x);Hallmarker$gene[Hallmarker$term == x]})
names(geneSets) <- unique(Hallmarker$term)

cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings, aucMaxRank=nrow(cells_rankings)*0.1)


##set gene set of interest here for plotting
geneSet <- "HALLMARK_TNFA_SIGNALING_VIA_NFKB"

aucs <- as.numeric(getAUC(cells_AUC)[geneSet, ])
immune$AUC  <- aucs


#library(ggplot2)
#library(viridis)

library(ggraph)
ggplot(data.frame(immune@meta.data, immune@reductions$umap@cell.embeddings), aes(UMAP_1, UMAP_2, color=AUC)
) + geom_point( size=1.5
) + scale_color_viridis(option="A")  + theme_light(base_size = 15)+labs(title = "TNFA_SIGNALING_VIA_NFKB")+
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))+
  theme(plot.title = element_text(hjust = 0.2))


#基因评分---炎症分数
DefaultAssay(immune) <- "RNA"
cd_features <- list(c(
  'TNF',
  'CCL2',
  'CCL3',
  'CCL4',
  'CXCL10',
  'S100A8',
  'S100A9',
  'CXCL1',
  'MPO'
))


Inscore <- AddModuleScore(immune,
                          features = cd_features,
                          ctrl = 100,
                          name = "CD_Features")
colnames(Inscore@meta.data)
colnames(Inscore@meta.data)[17] <- 'Inflammatory_Score' 
#画小提琴???
VlnPlot(Inscore,features = 'Inflammatory_Score', pt.size = 0, adjust = 2)
#画UMAP图，将score映射到细???
library(ggplot2)
mydata<- FetchData(Inscore,vars = c("UMAP_1","UMAP_2","Inflammatory_Score"))
a <- ggplot(mydata,aes(x = UMAP_1,y =UMAP_2,colour = Inflammatory_Score))+
  geom_point(size = 1)+scale_color_gradientn(values = seq(0,1,0.2),
                                             colours = c('#333366',"#6666FF",'#CC3333','#FFCC33'))

a+ theme_bw() + theme(panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"),
                      panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))


#---------------------------SCENIC单细胞转录因子分析-------------------------------
#有些文件可能已经过期，最新的可去官网自行下载
library(Seurat)
library(SCENIC)
library(tidyverse)
library(foreach)
library(RcisTarget)
library(doParallel)
library(SCopeLoomR)
library(AUCell)
BiocManager::install(c("doMC", "doRNG"))
library(doRNG)
BiocManager::install("GENIE3")
library(GENIE3)
#if (!requireNamespace("devtools", quietly = TRUE)) 
devtools::install_github("aertslab/SCENIC") 
packageVersion("SCENIC")
library(SCENIC)

#为了演示，减少细胞数
immune <- subset(immune, subset= nFeature_RNA < 1000)

#构建分析数据
exprMat <- as.matrix(immune@assays$RNA@data)#表达矩阵
#exprMat <- exprMat[apply(exprMat, 1, sum) > 1, ]
exprMat[1:4,1:4]#查看数据
cellInfo <- immune@meta.data[,c("celltype","nCount_RNA","nFeature_RNA")]
colnames(cellInfo) <- c('CellType', 'nGene' ,'nUMI')
head(cellInfo)
table(cellInfo$CellType)
#构建scenicOptions对象，接下来的SCENIC分析都是基于这个对象的信息生成的
#转录因子配套数据库https://resources.aertslab.org/cistarget/

#  https://resources.aertslab.org/cistarget/
dbFiles <- c("https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg19/refseq_r45/mc9nr/gene_based/hg19-500bp-upstream-7species.mc9nr.feather",
             "https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg19/refseq_r45/mc9nr/gene_based/hg19-tss-centered-10kb-7species.mc9nr.feather")
# mc9nr: Motif collection version 9: 24k motifs
# dir.create("cisTarget_databases"); setwd("cisTarget_databases") # if needed
dbFiles <- c("https://resources.aertslab.org/cistarget/databases/mus_musculus/mm9/refseq_r45/mc9nr/gene_based/mm9-500bp-upstream-7species.mc9nr.feather",
             "https://resources.aertslab.org/cistarget/databases/mus_musculus/mm9/refseq_r45/mc9nr/gene_based/mm9-tss-centered-10kb-7species.mc9nr.feather")
# mc9nr: Motif collection version 9: 24k motifs
setwd("F:/生物信息学/公众号cell单细胞实践/cisTarget_databases")
dbFiles
for(featherURL in dbFiles)
{
  download.file(featherURL, destfile=basename(featherURL)) # saved in current dir
  #  (1041.7 MB)
  # 
}


#Scoring of regulon activity
#A regulon is a group of target genes regulated by a common transcription factor. 
#cisTarget databases (hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather, 
#hg38__refseq-r80__10kb_up_and_down_tss.mc9nr.feather), 
#and the transcription factor motif annotation database 
#(motifs-v9-nr.hgnc-m0.001-o0.0.tbl) were downloaded 
#from resources.aertslab.org/cistarget/, and the list of human
#transcription factors (hs_hgnc_tfs.txt) was downloaded 
#from github.com/aertslab/pySCENIC/tree/master/resources.

#https://resources.aertslab.org/cistarget/
# https://github.com/aertslab/pySCENIC/tree/master/resources



##设置分析环境===================
mydbDIR <- "./cisTarget"
mydbs <- c("hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather",
           "hg38__refseq-r80__10kb_up_and_down_tss.mc9nr.feather")
names(mydbs) <- c("500bp", "10kb")
scenicOptions <- initializeScenic(org="hgnc", 
                                  nCores=8,
                                  dbDir=mydbDIR, 
                                  dbs = mydbs,
                                  datasetTitle = "HNSCC")
saveRDS(scenicOptions, "int/scenicOptions.rds")
#======

# 保证 cisTarget_databases 文件夹下面有下载好2个1G的文件
scenicOptions <- initializeScenic(org = "hgnc", dbDir = "F:/cisTarget_databases", nCores = 1)


# Co-expression network
genesKept <- geneFiltering(exprMat, scenicOptions)
exprMat.filtered <- exprMat[genesKept, ]
exprMat.filtered[1:4,1:4]
runCorrelation(exprMat.filtered, scenicOptions)
exprMat.filtered.log <- log2(exprMat.filtered + 1)
runGenie3(exprMat.filtered.log, scenicOptions)

# Build and score the GRN
scenicOptions <- runSCENIC_1_coexNetwork2modules(scenicOptions)
scenicOptions <- runSCENIC_2_createRegulons(scenicOptions)
exprMat_log <- log2(exprMat + 1)
scenicOptions <- runSCENIC_3_scoreCells(scenicOptions,exprMat_log)
scenicOptions <- runSCENIC_4_aucell_binarize(scenicOptions)
saveRDS(scenicOptions, file = "int/scenicOptions.Rds")




##导入原始regulonAUC矩阵
setwd("F:/生物信息学/公众号cell单细胞实践")
AUCmatrix <- readRDS("int/3.4_regulonAUC.Rds")
AUCmatrix <- AUCmatrix@assays@data@listData$AUC
AUCmatrix <- data.frame(t(AUCmatrix), check.names=F)
RegulonName_AUC <- colnames(AUCmatrix)
RegulonName_AUC <- gsub(' \\(','_',RegulonName_AUC)
RegulonName_AUC <- gsub('\\)','',RegulonName_AUC)
colnames(AUCmatrix) <- RegulonName_AUC
scRNAauc <- AddMetaData(immune, AUCmatrix)
scRNAauc@assays$integrated <- NULL
saveRDS(scRNAauc,'immuneauc.rds')

##导入二进制regulonAUC矩阵
BINmatrix <- readRDS("int/4.1_binaryRegulonActivity.Rds")
BINmatrix <- data.frame(t(BINmatrix), check.names=F)
RegulonName_BIN <- colnames(BINmatrix)
RegulonName_BIN <- gsub(' \\(','_',RegulonName_BIN)
RegulonName_BIN <- gsub('\\)','',RegulonName_BIN)
colnames(BINmatrix) <- RegulonName_BIN
scRNAbin <- AddMetaData(immune, BINmatrix)
scRNAbin@assays$integrated <- NULL
saveRDS(scRNAbin, 'immunebin.rds')

##利用Seurat可视化AUC=========#FeaturePlot
FeaturePlot(scRNAauc, features='CEBPB_extended_1035g', label=T, reduction = 'umap')
FeaturePlot(scRNAbin, features='CEBPB_extended_1035g', label=T, reduction = 'umap')
FeaturePlot(immune, features='CEBPB', label=T, reduction = 'umap')


VlnPlot(scRNAauc, features = "CEBPB_extended_1035g", pt.size = 0, group.by="celltype") + 
  theme(legend.position='none')



library(pheatmap)
celltype = subset(cellInfo,select = 'CellType')
AUCmatrix <- t(AUCmatrix)
BINmatrix <- t(BINmatrix)
#挑选部分感兴趣的regulons
my.regulons <- c('CEBPB_extended_1035g','RUNX1_extended_200g',
                 'FOXC1_extended_100g','MYBL1_extended_112g',
                 'IRF1_extended_1785g',
                 'ELF1_1760g','ELF1_extended_2165g',
                 'IRF1_extended_1765g','ETS1_extended_2906g',
                 'YY1_extended_1453g','ATF3_extended_1022g',
                 'E2F4_extended_637g',
                 'KLF2_12g','HES1_13g',
                 'GATA3_20g','HOXB2_extended_362g',
                 'SOX4_extended_10g',
                 'RUNX3_extended_170g','EGR3_extended_23g',
                 'MXD4_extended_182g','HOXD9_extended_25g')
myAUCmatrix <- AUCmatrix[rownames(AUCmatrix)%in%my.regulons,]
myBINmatrix <- BINmatrix[rownames(BINmatrix)%in%my.regulons,]
#使用regulon原始AUC值绘制热图
pheatmap(myAUCmatrix, show_colnames=F, annotation_col=celltype,
         width = 6, height = 5)
#使用regulon二进制AUC值绘制热图
pheatmap(myBINmatrix, show_colnames=F, annotation_col=celltype,
         color = colorRampPalette(colors = c("white","black"))(100),
         width = 6, height = 5)



#----------------------------GSEA-------------------------------------------------------------
#方法1------------------------------------------
setwd('D:/tq/')
df1 <- read.csv("A.csv",header = T)

library(msigdbr)
library(fgsea)
library(dplyr)
library(ggplot2)
library(Seurat)
library(tidyverse)

## 预定义基因集
geneset_GO = msigdbr(species = "Mus musculus",
                     category = "C5", 
                     subcategory = "GO:BP") %>% dplyr::select(gs_name,gene_symbol)
geneset_GO$gs_name <- gsub('GO_','',geneset_GO$gs_name)#去除前缀KEGG_
#geneset_GO$gs_name <- tolower(geneset_GO$gs_name)#将大写换为小写
#geneset_GO$gs_name <- gsub('_',' ',geneset_GO$gs_name)#将_转化为空格

gsea_geneset_GO <- geneset_GO %>% split(x = .$gene_symbol, f = .$gs_name)


## 根据logfc降序排列基因
df3 <- df3[order(df3$log2FoldChange,decreasing = T),]
## fgsea中输入的关键基因信息
ranks3 <- df3$log2FoldChange
names(ranks3) <- df3$gene


## Perform the fgsea analysis
fgseaRes_A <- fgsea(pathways = gsea_geneset_GO, 
                    stats = ranks3,
                    minSize=5,
                    maxSize=500,
                    nperm=1000)
library(data.table)
fgseaRes_10526_vs_Control$pathway <- gsub('GOBP_','',fgseaRes_10526_vs_Control$pathway)#去除前缀KEGG_
fgseaRes_10526_vs_Control$pathway <- tolower(fgseaRes_10526_vs_Control$pathway)#将大写换为小写
fgseaRes_10526_vs_Control$pathway <- gsub('_',' ',fgseaRes_10526_vs_Control$pathway)#将_转化为空格
fwrite(fgseaRes_10526_vs_Control, file="fgseaRes_A.txt", sep="\t", sep2=c("", " ", ""))

## 最后一步 开始绘图


GOBP_T_CELL_RECEPTOR_SIGNALING_PATHWAY
GO_secleted <- c("GOBP_INFLAMMATORY_RESPONSE",
                 "GOBP_REGULATION_OF_NEUTROPHIL_ACTIVATION",
                 "GOBP_REGULATION_OF_CHEMOTAXIS",
                 "GOBP_NECROPTOTIC_PROCESS",
                 "GOBP_RESPONSE_TO_INTERFERON_ALPHA",
                 "GOBP_RESPONSE_TO_TYPE_I_INTERFERON",
                 "GOBP_T_CELL_DIFFERENTIATION")

plotGseaTable(gsea_geneset_GO["GOBP_ACUTE_INFLAMMATORY_RESPONSE"], ranks0, fgseaRes_cluster0, 
              gseaParam = 0.5)

library(ggplot2)
plotEnrichment(gsea_geneset_GO[["GOBP_RESPONSE_TO_TYPE_I_INTERFERON"]],
               ranks4,ticksSize = 0.5) + labs(title="Response to type I interferon")+
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))

#方法2-----------------------------------------

setwd("E:/生物信息学/GSEA分析")
library(org.Hs.eg.db)
library(clusterProfiler)
diff <- read.csv("diff.csv", header = T, row.names = 1)#所有基因

genesymbol <- rownames(diff)
entrezID <- bitr(genesymbol,
                 fromType = "SYMBOL",
                 toType = "ENTREZID",
                 OrgDb = "org.Hs.eg.db")#genesymbol转化为ID

#由于有部分gene没有匹配到ID，所以需要过滤，最后将基因按照FC从大到小降序排列：
genelist <- diff$avg_log2FC
names(genelist) <- rownames(diff)
genelist <- genelist[names(genelist) %in% entrezID[,1]]
names(genelist) <- entrez[match(names(genelist),entrezID[,1]),2]
genelist <- sort(genelist,decreasing = T)

#然后就可以进行分析了，这里使用KEGG进行演示，使用gseKEGG函数，如果是GO则使用gseGO函数等：

KEGG_gesa <- gseKEGG(
  geneList = genelist,
  organism = "hsa",
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  verbose = FALSE,
  eps = 0
)
#假设你这里出错，先运行下面的代码
install.packages('R.utils')
R.utils::setOption( "clusterProfiler.download.method",'auto' )

KEGG_ges_result = setReadable(KEGG_gesa,
                              OrgDb = "org.Hs.eg.db",
                              keyType = "ENTREZID")#提取结果，将结果中的ID转化为genesymbol。

KEGG_ges_result <- KEGG_ges_result@result

#可视化
library(ggplot2)
library(enrichplot)
gseaplot2(KEGG_gesa,
          geneSetID = 2,
          color = "#93C15A",
          rel_heights = c(1.5, 0.3, 1),
          subplots = 1:3,
          pvalue_table = T,
          ES_geom = "line",
          title=KEGG_gesa$Description[2])

#多条通路
gseaplot2(KEGG_gesa,
          geneSetID = c(1,3,5),
          color = c("#93C15A","red","purple"),
          rel_heights = c(1.5, 0.3, 1),
          subplots = 1:3,
          pvalue_table = F,
          ES_geom = "line")


#----------------------Scillus单细胞分析可视化一体包---------------------------------------------

#=======================安装===========
if (!require(devtools)) {
  install.packages("devtools")
}

devtools::install_github("xmc811/Scillus", ref = "development")
library(Scillus)

#=======================Read files======

library(tidyverse)
setwd("F:/生物信息学/Scillus单细胞分析可视化包")
#metadata
a <- list.files("F:/生物信息学/Scillus单细胞分析可视化包", full.names = TRUE)
m <- tibble(file = a, 
            sample = stringr::str_remove(basename(a), ".csv.gz"),
            group =c(rep("CTCL",5),rep("Normal", 4)),
            stage = rep(c("CTCL1","CTCL2","CTCL3","CTCL4","CTCL5","Nor1","Nor2","Nor3","Nor4"),each=1),
            sex = rep(c("F","F","M","M","F","M","F","M","F"),each=1))

#=======single cell construction=======
library(Scillus)
library(tidyverse)
library(Seurat)
library(magrittr)
scRNA <- load_scfile(m)
length(scRNA)

plot_qc(scRNA, metrics = "percent.mt")
plot_qc(scRNA, metrics = "nFeature_RNA")
plot_qc(scRNA, metrics = "nCount_RNA")

scRNAdata <- filter_scdata(scRNA, subset = nFeature_RNA > 500 & percent.mt < 10& nFeature_RNA < 5000)

#seurat标准流程
scRNAdata %<>% 
  purrr::map(.f = NormalizeData) %>%
  purrr::map(.f = FindVariableFeatures) %>%
  purrr::map(.f = CellCycleScoring, 
             s.features = cc.genes$s.genes, 
             g2m.features = cc.genes$g2m.genes)

scRNAdata <- IntegrateData(anchorset = FindIntegrationAnchors(object.list = scRNAdata, 
                                                              dims = 1:30, 
                                                              k.filter = 30),dims = 1:30)

scRNAdata <- ScaleData(object=scRNAdata, vars.to.regress = c("nCount_RNA", "percent.mt", "S.Score", "G2M.Score"))
scRNAdata <- RunPCA(object=scRNAdata, npcs = 50, verbose = TRUE)
scRNAdata %<>%
  RunUMAP(reduction = "pca", dims = 1:30, n.neighbors = 30) %>%
  FindNeighbors(reduction = "pca", dims = 1:30) %>%
  FindClusters(resolution = 0.4)

save(scRNAdata, file = "scRNAdata.RData")
#================可视化分析==============
my36colors <-c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', '#476D87',
               '#E95C59', '#E59CC4', '#AB3282', '#23452F', '#BD956A', '#8C549C', '#585658',
               '#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', '#58A4C3', '#E4C755', '#F7F398',
               '#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
               '#712820', '#DCC1DD', '#CCE0F5',  '#CCC9E6', '#625D9E', '#68A180', '#3A6963',
               '#968175')
plot_scdata(scRNAdata,pal_setup = my36colors)
DimPlot(scRNAdata,cols = my36colors)
plot_scdata(scRNAdata, color_by = "group", pal_setup = my36colors)
plot_scdata(scRNAdata, split_by = "stage", pal_setup = my36colors)



plot_stat(scRNAdata, plot_type = "prop_fill", group_by = "group",pal_setup = my36colors)


plot_stat(scRNAdata, 
          plot_type = "prop_multi", 
          group_by = "group", 
          pal_setup = c("black","red"),
          text_size = 8)



markers <- FindAllMarkers(scRNAdata, logfc.threshold = 0.2, min.pct = 0.25, only.pos = T)
plot_heatmap(dataset = scRNAdata, 
             markers = markers,
             n=3,
             hm_limit = c(-1, 0, 1),
             row_font_size = 8,
             sort_var = c("seurat_clusters","group"),
             anno_var = c("seurat_clusters","group","percent.mt","S.Score","G2M.Score"),
             anno_colors = list(my36colors,                                             # RColorBrewer palette
                                c("red","yellow"), # color vector
                                "Reds",
                                c("blue","white","red"),                            # Three-color gradient
                                "Greens"))


plot_heatmap(dataset = scRNAdata, 
             markers = markers,
             n=3,
             hm_limit = c(-1, 0, 1),
             row_font_size = 8,
             hm_colors = c("white","white","#66CCFF"),
             sort_var = c("seurat_clusters","group"),
             anno_var = c("seurat_clusters","group","percent.mt","S.Score","G2M.Score"),
             anno_colors = list(my36colors,                                             # RColorBrewer palette
                                c("red","yellow"), # color vector
                                "Reds",
                                c("blue","white","red"),                            # Three-color gradient
                                "Greens"))


plot_cluster_go(markers, cluster_name = "0", org = "human", ont = "BP")


pal = paletteer_d("ggsci::nrc_npg")[c(1,3,4,9,5,2,6,8,7)]
plot_measure(dataset = scRNAdata, 
             measures = c("KRT1","KRT14"), 
             group_by = "stage", 
             pal_setup = pal)

library(cowplot)
library(ggplot2)
library(rlang)
library(paletteer)
library(forcats)
library(tidyverse)
library(tidyr)
DefaultAssay(scRNAdata)<- 'RNA'
plot_measure_dim(dataset = immune, 
                 measures = c("KRT1","KRT14","CXCL8","CFD"))

plot_measure_dim(dataset = immune, 
                 measures = c("KRT1","KRT14","CXCL8","CFD"),
                 split_by = "group")




DEG1 <- find_diff_genes(dataset = scRNAdata, 
                        clusters = as.character(0),
                        comparison = c("group", "CTCL", "Normal"),
                        logfc.threshold = 0,   # threshold of 0 is used for GSEA
                        min.cells.group = 1)   # To include clusters with only 1 cell

gsea_res <- test_GSEA(DEG,pathway = pathways.hallmark)
plot_GSEA(gsea_res, p_cutoff = 0.05, colors = c("#0570b0", "grey", "#d7301f"))

#===============================
#plot_measure_dim函数bug修改
plot_measure_dim <- function(dataset, 
                             measures,
                             split_by = NA,
                             point.size = 1) {
  
  l <- get_measure_data(dataset = dataset,
                        measures = measures,
                        return_df = FALSE)
  
  split_by <- ifelse(split_by == "No Split", NA, split_by)
  
  df <- l[[1]]
  measures <- l[[2]]
  
  p <- list()
  
  for (i in seq_along(1:length(measures))) {
    
    p[[i]] <- ggplot(df) +
      geom_point(aes(x = df$UMAP_1,
                     y = df$UMAP_2,
                     color = df[[measures[i]]]),
                 size = point.size) +
      scale_color_viridis_c(option = "A",
                            name = "",
                            direction = -1, 
                            limits = c(quantile(df[[measures[i]]], 
                                                probs = 0.1), 
                                       quantile(df[[measures[i]]], 
                                                probs = 0.9)), 
                            oob = scales::squish) +
      theme(panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.background = element_blank(),
            axis.text = element_text(size = 12),
            axis.title = element_text(size = 12),
            panel.border = element_rect(colour = "black", 
                                        fill = NA, 
                                        size = 1, 
                                        linetype = 1),
            axis.line = element_blank()) +
      labs(x = "UMAP_1", y = "UMAP_2") +
      ggtitle(measures[i]) +
      if (!is.na(split_by)) {
        facet_wrap(as.formula(paste("~", split_by)))
      } else {
        theme(aspect.ratio = 1)
      }
    
  }
  patchwork::wrap_plots(p)
}



#----------------------------------------------------------------------------------------------------
#                                      GSVA及可视化
#----------------------------------------------------------------------------------------------------

exp <- as.matrix(sce@assays$RNA@counts)#提取count矩阵，一定要是as.matrix，如果开始时是dataframe，后期GSVA分析时也要转为matrix
meta <- sce@meta.data[,c("Samples", "Groups")]#分组信息，为了后续作图
library(msigdbr)
human <- msigdbr(species = "Homo sapiens")
table(human$gs_cat)
human_GO_bp = msigdbr(species = "Homo sapiens",
                      category = "C5", #GO在C5
                      subcategory = "GO:BP") %>% 
  dplyr::select(gs_name,gene_symbol)

human_GO_bp_Set = human_GO_bp %>% split(x = .$gene_symbol, f = .$gs_name)#后续gsva要求是list，所以将他转化为list

GO_gsva <- gsva(expr = exp, 
                     gset.idx.list = human_GO_bp_Set,
                     kcdf="Poisson", #查看帮助函数选择合适的kcdf方法 
                     parallel.sz = 5)
GO_gsva


library(limma)## limma gsva通路活性评估
meta_neu <- sce@meta.data[,c("Samples")]
design <- model.matrix(~0+factor(meta_neu))
colnames(design)=levels(factor(meta_neu))
rownames(design)=colnames(GO_gsva)
fit <- lmFit(GO_gsva,design)
contrast.matrix<-makeContrasts("test-control",levels=design)
fit2 <- contrasts.fit(fit, contrast.matrix) 
fit2 <- eBayes(fit2)
test_control_GOgsva <- topTable(fit2,adjust='fdr',coef=1,number=Inf)

write.csv(test_control_GOgsva, file = "test_control_GOgsva.csv")

##==========================
##KEGG GSVA
library(msigdbr)
human <- msigdbr(species = "Homo sapiens")
table(human$gs_cat)
human_KEGG = msigdbr(species = "Homo sapiens",
                     category = "C2", 
                     subcategory = "KEGG") %>% 
  dplyr::select(gs_name,gene_symbol)

human_KEGG_Set = human_KEGG %>% split(x = .$gene_symbol, f = .$gs_name)#后续gsva要求是list，所以将他转化为list

KEGG_gsva <- gsva(expr = as.matrix(exp), 
                       gset.idx.list = human_KEGG_Set,
                       kcdf="Poisson", #查看帮助函数选择合适的kcdf方法 
                       parallel.sz = 5)
#差异分析同GO

#GSVA可视化--------------------------
df <- data.frame(ID = rownames(test_control_GOgsva), score = test_control_GOgsva$t )
df$group =sapply(1:nrow(test_control_GOgsva),function(x){
  if(test_control_GOgsva[x,"logFC"]>0 & test_control_GOgsva[x,"adj.P.Val"]<0.01){return("up")}
  else if(test_control_GOgsva[x,"logFC"]<0 & test_control_GOgsva[x,"adj.P.Val"]<0.01){return("down")}
  else{return("noSig")}
})

df <- df[which(abs(df$score)>12),]#这里我只是为了减少数据设定的，具体你可以选定上调的前10和下调的前10
# df <- df[order(df$score),]
# df <- rbind(head(df,10), tail(df,10))

#修改terms
df$ID<- gsub('GOBP_','',df$ID)#去除前缀
df$ID <- tolower(df$ID)#将大写换为小写
df$ID <- gsub('_',' ',df$ID)#将_转化为空格


# 按照score排序
df$hjust = ifelse(df$score>0,1,0)
df$nudge_y = ifelse(df$score>0,-0.1,0.1)
sortdf <- df[order(df$score),]
sortdf$ID <- factor(sortdf$ID, levels = sortdf$ID)
limt = max(abs(df$score))



ggplot(sortdf, aes(ID, score,fill=group)) + 
  geom_bar(stat = 'identity',alpha = 0.7) + 
  scale_fill_manual(breaks=c("down","noSig","up"),
                    values = c("#008020","grey","#08519C"))+
  geom_text(data = df, aes(label = ID, y = nudge_y),
            nudge_x =0,nudge_y =0,hjust =df$hjust,
            size = 2)+
  labs(x = 'GO biologicla process',
       y="t value of GSVA score",
       title = '')+
  coord_flip() + 
  theme_bw() + #去除背景色
  theme(panel.grid =element_blank())+
  theme(panel.border = element_rect(size = 0.6))+
  theme(plot.title = element_text(hjust = 0.5,size = 12),
        axis.text.y = element_blank(),
        axis.title = element_text(hjust = 0.5,size = 12),
        axis.line = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = limt)




########################################################################
########################################################################
########################################################################
########################################################################
#循环火山图
A <- DEGs_A_vs_B
B <- DEGs_C_vs_B
C <- DEGs_A_vs_C

DEGs_list <- list(A, B, C)
Vlno_list <- list()
groups <- c("A_vs_B",
            "C_vs_B",
            "A_vs_C")


for (i in 1:3){
  
  data <- DEGs_list[[i]]
  
  data$group = 'ns'
  data$group[which((data$p_val_adj<=0.05)&(data$avg_log2FC>=0.25))]='up'
  data$group[which((data$p_val_adj<=0.05)&(data$avg_log2FC<= -0.25))]='down'
  data$label = ''
  data <- data[order(data$p_val_adj),]
  up <- head(rownames(data)[which(data$group=="up")], 15)
  down <- head(rownames(data)[which(data$group=="down")], 15)
  top15 <- c(as.character(up), as.character(down))
  data$label[match(top15,rownames(data))] <- top15
  
  
  p <- ggplot(data, aes(x=avg_log2FC, y=-log10(p_val_adj))) +
    geom_hline(aes(yintercept=1.3), color = "#999999", linetype="dashed", size=1) +
    geom_vline(aes(xintercept=0), color = "#999999", linetype="dashed", size=1) + 
    geom_point()+
    geom_point(data = data[data$p_val_adj <0.05&(data$avg_log2FC >0.25),], stroke = 0.5, size=2, shape=16, color="firebrick") + 
    geom_point(data = data[data$p_val_adj <0.05&(data$avg_log2FC < -0.25),], stroke = 0.5, size=2, shape=16,color="dodgerblue") + 
    labs(x = "Log2 fold change",y = "-Log10(p_val_adj)") + 
    theme_bw() + 
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(size=1, colour = "black")) +
    theme(axis.title =element_text(size = 12),axis.text =element_text(size = 8, color = "black"),
          plot.title =element_text(hjust = 0.5, size = 12)) +
    theme(legend.position = "none")+
    geom_text_repel(aes(label= `label`), color="black", size=3, fontface="italic",
                    arrow = arrow(ends="first", length = unit(0.01, "npc")), box.padding = 0.2,
                    point.padding = 0.3, segment.color = 'black', segment.size = 0.3, force = 1, 
                    max.iter = 3e3, max.overlaps = 500)+
    ggtitle(groups[i])
  
  Vlno_list[[i]] <- p
  
}

