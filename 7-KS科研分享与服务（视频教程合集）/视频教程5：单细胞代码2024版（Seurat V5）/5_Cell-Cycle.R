#================================================================================

#                        Cell-Cycle

#================================================================================
library(Seurat)

# For human data, Cell-Cycle genes 
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

#For mouse data, Cell-Cycle genes
s.genes <- c("Mcm4", "Exo1", "Slbp", "Gmnn", "Cdc45","Msh2", "Mcm6",
             "Rrm2", "Pold3","Blm",  "Ubr7", "Mcm5", "Clspn","Hells",   
             "Nasp", "Rpa2", "Rad51ap1", "Tyms", "Rrm1", "Rfc2", "Prim1",   
             "Brip1","Usp1", "Ung",  "Pola1","Mcm2", "Fen1", "Tipin" ,  
             "Pcna", "Cdca7","Uhrf1","Casp8ap2","Cdc6", "Dscc1","Wdr76",   
             "E2f8", "Dtl",  "Ccne2","Atad2","Gins2","Chaf1b","Pcna-ps2")

g2m.genes <- c("Nuf2", "Psrc1","Ncapd2","Ccnb2","Smc4", "Lbr",  "Tacc3",  
               "Cenpa","Kif23","Cdca2","Anp32e","G2e3", "Cdca3","Anln",
               "Cenpe","Gas2l3","Tubb4b","Cenpf","Dlgap5","Hjurp","Cks1brt",
               "Gtse1","Bub1", "Birc5","Ube2c","Rangap1","Hmmr", "Ect2",
               "Tpx2", "Ckap5","Cbx5", "Nek2", "Ttk",  "Cdca8","Nusap1", 
               "Ctcf", "Cdc20","Cks2", "Mki67","Tmpo", "Ckap2l","Aurkb",  
               "Kif2c","Cdk1", "Kif20b","Top2a","Aurka","Ckap2","Hmgb2",  
               "Cdc25c","Ndc80","Kif11")

#load data 
# load("~/data_analysis/seuratV5_test/scRNA_analysis/sce_cca_cellltype.RData")
#Assign Cell-Cycle Scores
sce_cca <- CellCycleScoring(sce_cca, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
# plot 
DimPlot(sce_cca, group.by = 'Phase')
DimPlot(sce_cca, group.by = 'Phase', reduction = 'pca')

#If cell cycle affect the cluster in your data 
#Please Regress out cell cycle scores during data scaling
