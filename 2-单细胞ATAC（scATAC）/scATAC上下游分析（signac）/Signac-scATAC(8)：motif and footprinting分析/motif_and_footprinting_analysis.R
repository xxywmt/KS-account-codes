#======================================================================================
#              Motif analysis
#======================================================================================

library(Signac)
library(Seurat)
library(JASPAR2020)
library(TFBSTools)
library(BSgenome.Hsapiens.UCSC.hg38)
library(patchwork)
# devtools::install_github("GreenleafLab/chromVARmotifs")
# library(chromVARmotifs)
# data("human_pwms_v2")
library(chromVAR)
library(ComplexHeatmap)
library(circlize)

load("./scATAC_signac/atac_obj_assign_celltype.RData")

#------------------------------------------------------------------------------------
#add the DNA sequence motif information
DefaultAssay(atac_obj_assign) <- 'ATAC'
Idents(atac_obj_assign) <- 'celltype'

# Get a list of motif position frequency matrices from the JASPAR database
pfm <- getMatrixSet(x = JASPAR2020, opts = list(collection = "CORE", tax_group = 'vertebrates', all_versions = FALSE))
# add motif information
atac_obj_assign <- AddMotifs(object = atac_obj_assign,genome = BSgenome.Hsapiens.UCSC.hg38, pfm = pfm)

#celltype specific motif
GetMotifs <- function(cluster, seurat_aggregate, assay, vars) {
  print(paste0("Finding motifs for: ",cluster))
  atac <- seurat_aggregate
  DefaultAssay(atac) <- assay
  dac <- FindMarkers(atac,
                     ident.1 = cluster,
                     test.use = 'LR',
                     min.pct = 0.25,#这些参数仅仅是为了演示快速设定，自行调整
                     latent.vars = vars) # find all cluster-specific degs
  enriched.motifs <- FindMotifs(object = atac, features = rownames(dac[dac$p_val < 0.05, ]))
  return(enriched.motifs)
}

#GetMotifs
idents <- levels(atac_obj_assign)
list.cluster.dac <- lapply(idents, function(x) GetMotifs(x, seurat_aggregate = atac_obj_assign, 
                                                         assay = 'ATAC', vars = 'nCount_ATAC'))

#plot motif
MotifPlot(
  object = atac_obj_assign,
  motifs = head(rownames(list.cluster.dac[[1]]))
)


#heatmap plot celltype motif
# names(list.cluster.dac) <- idents
# for (i in 1:length(idents)) {
#   
#   list.cluster.dac[[i]]$celltype <- idents[i]
#   
# }
# 
# motif_matrix <- do.call(rbind, list.cluster.dac)
# motif_matrix <- motif_matrix[which(motif_matrix$fold.enrichment >2 & motif_matrix$p.adjust < 0.01),]
# motif_matrix <- motif_matrix[,c("motif.name","p.adjust","celltype")]
# motif_matrix$p.adjust <- -log10(motif_matrix$p.adjust)
# 
# library(tidyr)
# motif_matrix_trans <- spread(motif_matrix,motif.name,p.adjust)
# rownames(motif_matrix_trans) <- motif_matrix_trans[,1]
# motif_matrix_trans <- motif_matrix_trans[,-1]
# motif_matrix_trans[is.na(motif_matrix_trans)] <- 0
# 
# motif_matrix_trans <- t(motif_matrix_trans) %>% as.data.frame()
# 
# 
# #color set
# cols = c("#edc951","#eb6841","#86AA7D","#00a0b0","#CF9546", "#69B7CE","#A4B7E1","#C67052")
# names(cols) <- unique(atac_obj_assign$celltype)
# 
# #scales
# library(scales)
# motif_matrix_trans <- as.data.frame(motif_matrix_trans) %>% mutate(across(everything(), ~rescale(., to = c(0, 100))))
# 
# source('./ks_Heatmap')
# ks_Heatmap(mat = motif_matrix_trans,
#            data_scale = F,
#            Order_col = colnames(motif_matrix_trans),
#            legendTitle = "-log10(P-adj)[0-Max]",
#            point_size = 5,
#            heat_col = c("#E6E7E8","#3A97FF","#8816A7","black"),
#            TitlePosition = "leftcenter-rot",
#            legend_at = c(0,50,100),
#            legend_Lab = c(0,50,100),
#            column_names_gp = gpar(fontsize = 6),
#            row_names_gp = gpar(fontsize = 6),
#            colanno_color = cols,
#            rowAnn = F)


#------------------------------------------------------------------------------------
# compute motif activities using chromvar
atac_obj_assign <- RunChromVAR(object = atac_obj_assign,
                               genome = BSgenome.Hsapiens.UCSC.hg38)


GetChromvarActivities <- function(cluster, seurat_aggregate, motif, var) {
  print(paste0("Finding chromVAR activities for: ",cluster))
  atac <- seurat_aggregate
  DefaultAssay(atac) <- 'chromvar'
  dam <- FindMarkers(atac, 
                     ident.1 = cluster,
                     test.use = 'LR',
                     latent.vars = var,
                     logfc.threshold = 0.25) # find all cluster-specific degs
  motifLookup <- rownames(dam)
  motifNames <- sapply(motifLookup, function(x) motif@motif.names[[x]])
  return(cbind(dam, gene = motifNames))
}

idents <- levels(atac_obj_assign)
list.cluster.dam <- lapply(idents, function(x) GetChromvarActivities(x, seurat_aggregate = atac_obj_assign, 
                                                                     motif = atac_obj_assign@assays$ATAC@motifs,
                                                                     var = 'nCount_ATAC'))
names(list.cluster.dam) <- idents


#plot motif activities in UMAP----------------------------------------------------
DefaultAssay(atac_obj_assign) <- 'chromvar'
FeaturePlot(object = atac_obj_assign,
            features = c('MA0688.1','MA0606.1',"MA0073.1","MA0051.1",
                         "MA0077.1","MA0109.1","MA0084.1","MA0526.3"),
            min.cutoff = 'q10',
            max.cutoff = 'q90',
            pt.size = 0.1,ncol = 4,
            cols = c('#3361A5', '#248AF3', '#14B3FF', '#88CEEF', '#C1D5DC',
                     '#EAD397', '#FDB31A', '#E42A2A', '#A31D1D'))&
  theme_bw()&
  theme(panel.grid = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_blank())
  


#Heatmap plot celltype motif------------------------------------------------------

#collect motif informaion
motif.info <- data.frame(originName = names(atac_obj_assign@assays$ATAC@motifs@motif.names), TF = unlist(atac_obj_assign@assays$ATAC@motifs@motif.names))
rownames(motif.info) <- NULL

#这里筛选top5用于热图展示，也可以自己筛选需要的展示
top5 <- sapply(list.cluster.dam, function(x){
  x <- arrange(x, desc(avg_log2FC)) #按照logFC排序
  return(x$gene[1:5])
})
top5 <- unique(as.character(top5))

#筛选显著的motif
sig.motifs <- list.cluster.dam %>% 
  bind_rows %>%
  filter(avg_log2FC > 1 & p_val_adj < 0.05) %>%
  select(gene) %>%
  distinct()
idx <- match(sig.motifs$gene, motif.info$TF)
sig.motifNames <- motif.info$originName[idx]

#计算chromvar motif activity avergae
motifs.avgExp <- AverageExpression(atac_obj_assign, features = sig.motifNames, assays = "chromvar")
motifs.avgExp <- motifs.avgExp$chromvar
rownames(motifs.avgExp) <- sig.motifs$gene
#数值Z-score处理
zScore <- function(x){(x - mean(x)) /sd(x)}
motifs.avgExp.scale <- apply(motifs.avgExp, 1, zScore) %>% t() # row: TF; column: cell type
mark.idx <- match(top5, rownames(motifs.avgExp.scale))

#plot heatmap
library(ComplexHeatmap)
pdf("./3-chromVAR.cellType.sig.motifs.heatmap.pdf",height = 8,width = 4)
ha <- rowAnnotation(link = anno_mark(at = mark.idx, labels = top5, link_width = unit(2, "mm"), labels_gp = gpar(fontsize = 5), padding = unit(1, "mm")))
Heatmap(motifs.avgExp.scale, right_annotation = ha,
        row_names_gp = gpar(fontsize = 12), column_names_gp = gpar(fontsize = 12),
        col = c('#3361A5','#248AF3','#14B3FF', '#88CEEF','#C1D5DC', '#EAD397', '#FDB31A', '#E42A2A','#A31D1D'),
        show_row_dend = F, show_column_dend = F, show_column_names = T, show_row_names = F, 
        heatmap_legend_param = list(color_bar = "continuous",legend_direction = "vertical",
                                    legend_width = unit(1, "cm"),title = "Deviation score",
                                    title_position="leftcenter-rot",border ="black",
                                    labels_gp = gpar(fontsize = 8,col='black',font = 3), by_row = T))

dev.off()



#======================================================================================
#              Transcription factor footprinting
#======================================================================================

DefaultAssay(atac_obj_assign) <- 'ATAC'
# gather the footprinting information for sets of motifs
atac_obj_assign <- Footprint(
  object = atac_obj_assign,
  motif.name = c("ETV2", "EBF3", "RUNX2","USF1"),
  genome = BSgenome.Hsapiens.UCSC.hg38
)

# plot the footprint data for each group of cells
PlotFootprint(atac_obj_assign, features = c("ETV2", "EBF3", "RUNX2","USF1"))




