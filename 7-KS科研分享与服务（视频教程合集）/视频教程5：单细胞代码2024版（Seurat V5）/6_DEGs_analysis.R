
#================================================================================

#                        Differentially expressed genes analysis

#================================================================================
# load("~/data_analysis/seuratV5_test/scRNA_analysis/sce_cca_cellltype.RData")

#for normal scaled data
#所有细胞类型中两组的差异
celltypes <- unique(sce_cca$celltype)
DEGs_celltype <- list()

for (i in 1:length(celltypes)) {
  
  data = subset(sce_cca, celltype==celltypes[i])
  deg = FindMarkers(data,
                    group.by="orig.ident",
                    ident.1 = 'GO',
                    ident.2 = "WT",
                    logfc.threshold=0.25,
                    min.pct = 0.25)
  
  DEGs_celltype[[i]] <- deg
  names(DEGs_celltype)[i] <- celltypes[i]
  
}


#for SCT data
# load("~/data_analysis/seuratV5_test/scRNA_analysis/sce_sct_cca.RData")

# SCT_deg <- FindMarkers(sce_sct_cca,
#                        group.by="orig.ident",
#                        ident.1 = 'GO',
#                        ident.2 = "WT",
#                        logfc.threshold=0.25,
#                        min.pct = 0.25)
# Error in FindMarkers.SCTAssay(object = data.use, slot = slot, cells.1 = cells$cells.1,  : 
#                                 Object contains multiple models with unequal library sizes. Run `PrepSCTFindMarkers()` before running `FindMarkers()`.

# perform differential expression
sce_sct_cca <- PrepSCTFindMarkers(sce_sct_cca)
sce_sct_cca$newgroup <- paste(sce_sct_cca$orig.ident, sce_sct_cca$seurat_clusters, sep = "_")
Idents(sce_sct_cca) <- "newgroup"
unique(sce_sct_cca$newgroup)

DEGs_0 <- FindMarkers(sce_sct_cca,
                      ident.1 = "GO_0", 
                      ident.2 = "WT_0",
                      logfc.threshold=0.25,
                      min.pct = 0.25)


