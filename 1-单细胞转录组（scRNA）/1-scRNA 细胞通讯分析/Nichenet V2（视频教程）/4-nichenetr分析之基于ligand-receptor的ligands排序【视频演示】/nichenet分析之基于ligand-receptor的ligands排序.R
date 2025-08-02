
#--------------------------------------------------------------------------------------------
# Nichenet 拓展分析
#--------------------------------------------------------------------------------------------
#这个教程是nichenet拓展分析：
#之前基础分析流程是按照配体活性分析对配体进行排序，
#但是还可以根据配体和受体的细胞类型和条件特异性对配体进行优先排序。
#与之前唯一的区别在于对ligand的排序，前期的分析是一样的！
#这里的教程还是建议使用step-by-step，分步运行，以便理解过程并且调整合适的参数，一步法的包装函数不推荐了，就不再演示


#load packages and data
library(nichenetr) 
library(Seurat)
library(SeuratObject)
library(tidyverse)
#--------------------------------------------------------------------------------------------
#load data
setwd("D:\\KS项目\\公众号文章\\nichenet单细胞通讯分析及可视化")
load("D:/KS项目/公众号文章/nichenet单细胞通讯分析及可视化/scRNA_nichenet.RData")
lr_network <- readRDS('./nichent-human-network/lr_network_human_21122021.rds')
ligand_target_matrix <- readRDS('./nichent-human-network/ligand_target_matrix_nsga2r_final.rds')# target genes in rows, ligands in columns
weighted_networks <- readRDS('./nichent-human-network/weighted_networks_nsga2r_final.rds')
lr_network <- lr_network %>% distinct(from, to)


#Perform the NicheNet analysis
## 1. Define set of potential ligands
receiver = "Tcell"
expressed_genes_receiver <- get_expressed_genes(receiver, sce, pct = 0.1)

sender_celltypes <- c("Endo","Fib","Musc","Ker","APCs","Tcell","Mast","LY","Mela")
list_expressed_genes_sender <- sender_celltypes %>% unique() %>% lapply(get_expressed_genes, sce, 0.1)
expressed_genes_sender <- list_expressed_genes_sender %>% unlist() %>% unique()


all_ligands <- unique(lr_network$from)
all_receptors <- unique(lr_network$to)

expressed_ligands <- intersect(all_ligands, expressed_genes_sender)
expressed_receptors <- intersect(all_receptors, expressed_genes_receiver)

potential_ligands <- lr_network %>% filter(from %in% expressed_ligands & to %in% expressed_receptors) %>%
  pull(from) %>% unique()


# 2. Define the gene set of interest
seurat_obj_receiver <- subset(sce, idents = receiver)
DE_table_receiver <-  FindMarkers(object = seurat_obj_receiver,
                                  ident.1 = "SD", 
                                  ident.2 = "HC",
                                  group.by = "group",
                                  min.pct = 0.1) %>% rownames_to_column("gene")

geneset_oi <- DE_table_receiver %>% filter(p_val_adj <= 0.05 & abs(avg_log2FC) >= 0.25) %>% pull(gene)
geneset_oi <- geneset_oi %>% .[. %in% rownames(ligand_target_matrix)]

# 3. Define background genes
background_expressed_genes <- expressed_genes_receiver %>% .[. %in% rownames(ligand_target_matrix)]

# 4. Perform NicheNet ligand activity analysis
ligand_activities <- predict_ligand_activities(geneset = geneset_oi,
                                               background_expressed_genes = background_expressed_genes,
                                               ligand_target_matrix = ligand_target_matrix,
                                               potential_ligands = potential_ligands)
ligand_activities <- ligand_activities %>% arrange(-aupr_corrected) %>% mutate(rank = rank(desc(aupr_corrected)))

#--------------------------------------------------------------------------------------------
#上面就是之前的步骤，没什么问题，这里演示的是sender focused approach
#那么接下来就是不一样的分析了，不是直接按照ligand_activities排序挑选top ranked liagnds
#而是首先执行配体-受体对的优先排序，需要执行已下几个分析：

# Differential expression of the ligand/receptor in a sender/receiver cell type
#1、ligand/receptor在sender/receiver cell中差异表达分析，得到de_ligand & de_receptor（up-regulated)


# The average expression of each ligand/receptor in each sender/receiver cell type
#2、每个ligand/receptor在sender/receiver cell中的平均表达量，exprs_ligand & exprs_receptor


# Differential expression of the ligand/receptor between the two conditions
#3、ligand/receptor在两种条件下差异表达，Condition-specificity ligand/receptor


lr_network_filtered <-  lr_network %>% filter(from %in% expressed_ligands & to %in% expressed_receptors)
# 只计算实验组, with genes that are in the ligand-receptor network
DE_table <- FindAllMarkers(subset(sce, subset = group == "SD"),
                           min.pct = 0, logfc.threshold = 0, return.thresh = 1,
                           features = unique(unlist(lr_network_filtered))) 


# Average expression information - only for LCMV condition
expression_info <- get_exprs_avg(sce, "celltype", condition_colname = "group", 
                                 condition_oi = "SD",
                                 features = unique(unlist(lr_network_filtered)))

# Calculate condition specificity - only for datasets with two conditions!
condition_markers <- FindMarkers(object = sce, ident.1 = "SD", ident.2 = "HC",
                                 group.by = "group", min.pct = 0, logfc.threshold = 0,
                                 features = unique(unlist(lr_network_filtered))) %>% rownames_to_column("gene")


# Combine DE of senders and receivers -> used for prioritization
processed_DE_table <- process_table_to_ic(DE_table, table_type = "celltype_DE", lr_network_filtered,
                                          senders_oi = sender_celltypes, receivers_oi = receiver)

processed_expr_table <- process_table_to_ic(expression_info, table_type = "expression", lr_network_filtered)

processed_condition_markers <- process_table_to_ic(condition_markers, table_type = "group_DE", lr_network_filtered)


# 不跑，一步法包装函数
# info_tables <- generate_info_tables(seuratObj,
#                                     celltype_colname = "celltype",
#                                     senders_oi = sender_celltypes,
#                                     receivers_oi = receiver,
#                                     lr_network = lr_network_filtered,
#                                     condition_colname = "aggregate",
#                                     condition_oi = condition_oi,
#                                     condition_reference = condition_reference,
#                                     scenario = "case_control")

prioritizing_weights = c("de_ligand" = 1,
                         "de_receptor" = 1,
                         "activity_scaled" = 1,
                         "exprs_ligand" = 1,
                         "exprs_receptor" = 1,
                         "ligand_condition_specificity" = 1,
                         "receptor_condition_specificity" = 1)

prior_table <- generate_prioritization_tables(processed_expr_table,
                                              processed_DE_table,
                                              ligand_activities,
                                              processed_condition_markers,
                                              prioritizing_weights)

#选取用去看排序的列即可
prior_table <- prior_table %>% select(c('sender', 'receiver', 'ligand', 'receptor', 'scaled_p_val_adapted_ligand', 'scaled_p_val_adapted_receptor', 'scaled_avg_exprs_ligand', 'scaled_avg_exprs_receptor', 'scaled_p_val_adapted_ligand_group', 'scaled_p_val_adapted_receptor_group', 'scaled_activity'))











