#================================================================================

#                        Seurat V5 Integrated Data

#================================================================================
library(Seurat)
library(clustree)
library(ggplot2)
library(SeuratWrappers)
library(rlang)

setwd("/home/ks_ts/data_analysis/seuratV5_test/scRNA_analysis/")
# save(WT, GO, file='./scRNA_data/sample_seurat_obj.RData')
#merge data
sce <- merge(WT, y=GO,add.cell.ids = c("WT", "GO"))


#NormalizeData & ScaleData
sce <- NormalizeData(sce)
sce <- FindVariableFeatures(sce)
sce <- ScaleData(sce, vars.to.regress = c("percent.mt"))
sce <- RunPCA(sce, verbose=F)

# methods of Integration
# CCA integration (method=CCAIntegration)
# RPCA integration (method=RPCAIntegration)
# Harmony (method=HarmonyIntegration)
# JointPCA (method= JointPCAIntegration)

# FastMNN (method= FastMNNIntegration)
# scVI (method=scVIIntegration)

###Integrated with CCA
sce_cca <- IntegrateLayers(object = sce, 
                           method = CCAIntegration, 
                           orig.reduction = "pca", 
                           new.reduction = "integrated.cca",verbose = FALSE)

# re-join layers after integration
sce_cca[["RNA"]] <- JoinLayers(sce_cca[["RNA"]])

###Integrated with harmony

sce_harm <- IntegrateLayers(object = sce, 
                            method = HarmonyIntegration, 
                           orig.reduction = "pca", 
                           new.reduction = "integrated.Harmony",
                           verbose = FALSE)
# re-join layers after integration
sce_harm[["RNA"]] <- JoinLayers(sce_harm[["RNA"]])

###Integrated with scVI
#first, install scVI-tool before IntegrateLayers if you did not install previously
# conda create -n scvi-env python=3.8
# conda activate scvi-env
# pip install scvi-tools -i http://pypi.douban.com/simple/ --trusted-host pypi.douban.com
# pip install scanpy -i http://pypi.douban.com/simple/ --trusted-host pypi.douban.com

sce_scvi <- IntegrateLayers(object = sce, 
                            method = scVIIntegration, 
                            orig.reduction = "pca", 
                            new.reduction = "integrated.scvi",
                            conda_env="/home/ks_ts/miniconda3/envs/scvi-env",
                            verbose = FALSE)

# re-join layers after integration
sce_scvi[["RNA"]] <- JoinLayers(sce_scvi[["RNA"]])

#================================================================================
#Perform cca reduction
Seurat::ElbowPlot(sce_cca, ndims = 50)
sce_cca <- FindNeighbors(sce_cca, reduction = "integrated.cca", dims = 1:20)
sce_cca <- FindClusters(sce_cca, resolution = seq(from = 0.1, to = 1.0, by = 0.1))
sce_cca <- RunUMAP(sce_cca, dims = 1:20, reduction = "integrated.cca")
# clustree(sce_cca)


#Perform charmony reduction
Seurat::ElbowPlot(sce_harm, ndims = 50)
sce_harm <- FindNeighbors(sce_harm, reduction = "integrated.Harmony", dims = 1:20)
sce_harm <- FindClusters(sce_harm, resolution = seq(from = 0.1, to = 1.0, by = 0.1))
sce_harm <- RunUMAP(sce_harm, dims = 1:20, reduction = "integrated.Harmony")
# clustree(sce_harm)


#Perform scVI reduction
Seurat::ElbowPlot(sce_scvi, ndims = 50)
sce_scvi <- FindNeighbors(sce_scvi, reduction = "integrated.scvi", dims = 1:20)
sce_scvi <- FindClusters(sce_scvi, resolution = seq(from = 0.1, to = 1.0, by = 0.1))
sce_scvi <- RunUMAP(sce_scvi, dims = 1:20, reduction = "integrated.scvi")
# clustree(sce_scvi)


#cluster plot
DimPlot(sce_cca, reduction = "umap", group.by = "orig.ident")+
  ggtitle("CCA")
DimPlot(sce_harm, reduction = "umap", group.by = "orig.ident")+
  ggtitle("Harmony")
DimPlot(sce_scvi, reduction = "umap", group.by = "orig.ident")+
  ggtitle("scvi")


DimPlot(sce_cca, reduction = "umap", label = T)+
  ggtitle("CCA")
DimPlot(sce_harm, reduction = "umap", label = T)+
  ggtitle("Harmony")
DimPlot(sce_scvi, reduction = "umap", label = T)+
  ggtitle("scvi")

#================================================================================
#SCTransform-normalized
#merge data
sce <- merge(WT, y=GO,add.cell.ids = c("WT", "GO"))
sce <- SCTransform(sce)
sce <- RunPCA(sce, verbose=F)
sce_sct_cca <- IntegrateLayers(object = sce, method = CCAIntegration, normalization.method = "SCT", verbose = F)
sce_sct_cca[["RNA"]] <- JoinLayers(sce_sct_cca[["RNA"]])

sce_sct_cca <- FindNeighbors(sce_sct_cca, reduction = "integrated.dr", dims = 1:25)
sce_sct_cca <- FindClusters(sce_sct_cca, resolution = seq(from = 0.1, to = 1.0, by = 0.1))
sce_sct_cca <- RunUMAP(sce_sct_cca, dims = 1:25, reduction = "integrated.dr")
save(sce_sct_cca, file = "sce_sct_cca.RData")


#plot
DimPlot(sce_sct_cca, reduction = "umap", group.by = "orig.ident")
DimPlot(sce_sct_cca, reduction = "umap", label = T)


