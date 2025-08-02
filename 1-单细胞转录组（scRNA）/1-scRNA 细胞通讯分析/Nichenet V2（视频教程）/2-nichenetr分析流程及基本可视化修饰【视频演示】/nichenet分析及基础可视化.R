
#load packages and data
library(nichenetr) 
library(Seurat)
library(SeuratObject)
library(tidyverse)

#work
setwd("D:\\KS项目\\公众号文章\\nichenet单细胞通讯分析及可视化")
lr_network <- readRDS('./nichent-human-network/lr_network_human_21122021.rds')
ligand_target_matrix <- readRDS('./nichent-human-network/ligand_target_matrix_nsga2r_final.rds')# target genes in rows, ligands in columns
weighted_networks <- readRDS('./nichent-human-network/weighted_networks_nsga2r_final.rds')
lr_network <- lr_network %>% distinct(from, to)

#seurat
load("D:/KS项目/公众号文章/nichenet单细胞通讯分析及可视化/scRNA_nichenet.RData")
unique(sce$celltype)
# [1] Fib   Endo   Musc   Ker   APCs  Tcell  Mast  LY   Mela 

#-------------------------------------------------------------------------------------------
#定义receiver和sender cells
receiver="Fib"  
sender=c("Tcell","LY","Fib","Endo")

#在分析receiver cell的时候，在基因的选取上，我想基因是receiver 特异上调的基因
#receiver expressed_genes
sce$cell_cluster = ifelse(sce$celltype==receiver, receiver,"other_cells")
DEG_Fib<-FindMarkers(sce, ident.1=receiver, ident.2="other_cells", only.pos=TRUE, logfc.threshold=0.2, group.by = "cell_cluster")
expressed_genes_receiver = get_expressed_genes(receiver, sce, pct = 0.1) %>% .[. %in% rownames(DEG_Fib)] 

#sender expressed_genes
list_expressed_genes_sender <- sender %>% unique() %>% lapply(get_expressed_genes, sce, 0.1)
expressed_genes_sender <- list_expressed_genes_sender %>% unlist() %>% unique()


#potential_ligands
expressed_receptors <- intersect(unique(lr_network$to) , expressed_genes_receiver)
expressed_ligands = intersect(unique(lr_network$from),expressed_genes_sender)
potential_ligands = lr_network %>% filter(from %in% expressed_ligands & to %in% expressed_receptors) %>% pull(from) %>% unique()

#Define the gene set of interest
seurat_obj_receiver <- subset(sce, idents = receiver)
DE_table_receiver <-  FindMarkers(object = seurat_obj_receiver,ident.1 = "SD", ident.2 = "HC",group.by = "group",min.pct = 0.1) %>% rownames_to_column("gene")
geneset_oi <- DE_table_receiver %>% filter(p_val_adj <= 0.05 & abs(avg_log2FC) >= 0.25) %>% pull(gene)
geneset_oi <- geneset_oi %>% .[. %in% rownames(ligand_target_matrix)]

#Define the background genes
background_expressed_genes = expressed_genes_receiver %>% .[. %in% rownames(ligand_target_matrix)] 


#nichenet analysis
ligand_activities = predict_ligand_activities(geneset = geneset_oi, background_expressed_genes = background_expressed_genes, ligand_target_matrix = ligand_target_matrix, potential_ligands = potential_ligands)
ligand_activities = ligand_activities %>% arrange(-pearson) %>% mutate(rank = rank(desc(pearson)))
best_upstream_ligands = ligand_activities %>% top_n(20, pearson) %>% arrange(-pearson) %>% pull(test_ligand) %>% unique()

# targets
active_ligand_target_links_df = best_upstream_ligands %>% lapply(get_weighted_ligand_target_links,geneset = geneset_oi, ligand_target_matrix = ligand_target_matrix, n = 200) %>% bind_rows() %>% drop_na()

# receptors
ligand_receptor_links_df <- get_weighted_ligand_receptor_links(best_upstream_ligands, expressed_receptors,lr_network, weighted_networks$lr_sig) 
#分析结束

#-------------------------------------------------------------------------------------------
#可视化1：
#p1-ligands排序
vis_ligand_aupr <- ligand_activities %>% filter(test_ligand %in% best_upstream_ligands) %>%
  column_to_rownames("test_ligand") %>% select(aupr_corrected) %>% arrange(aupr_corrected) %>% as.matrix(ncol = 1)

p1 = make_heatmap_ggplot(vis_ligand_aupr,"Prioritized ligands","Ligand activity",legend_title = "AUPR", color ="#EFBD37")+
  theme_bw()+
  theme(axis.text.x.top = element_blank(),
        axis.text = element_text(colour = 'black'),
        axis.ticks.x = element_blank(),
        axis.text.x = element_blank(),
        axis.title.x = element_text(size = 10,face ="bold",hjust = 1))+
  xlab("Ligand\nactivity")


#p2-expression sender
p2 <- DotPlot(subset(sce, celltype %in% sender),
                     features = rev(best_upstream_ligands), cols = "RdYlBu") + 
  coord_flip() +
  scale_y_discrete(position = "right")+
  theme_bw()+
  geom_point(shape=21, aes(size=pct.exp),stroke=1)+
  theme(axis.text.x = element_text(colour = 'black'), size=10)+
  theme(axis.ticks = element_blank(),
        axis.title.y = element_blank(),
        axis.title.x = element_text(size = 10,face ="bold"),
        axis.text.y = element_blank(),
        axis.text.x = element_text(size = 9,  angle = 90, hjust = 0)) +
  ylab("Ligand Expression\nin Sender")
  

#p3-ligands-target heatmap
# Target gene plot
active_ligand_target_links <- prepare_ligand_target_visualization(
  ligand_target_df = active_ligand_target_links_df,
  ligand_target_matrix = ligand_target_matrix,
  cutoff = 0.92) 

order_ligands <- intersect(best_upstream_ligands, colnames(active_ligand_target_links)) %>% rev()
order_targets <- active_ligand_target_links_df$target %>% unique() %>% intersect(rownames(active_ligand_target_links))

vis_ligand_target <- t(active_ligand_target_links[order_targets,order_ligands])

p3 <- make_heatmap_ggplot(vis_ligand_target, "Prioritized ligands", "Predicted target genes",
                                       color = '#810f7c', legend_title = "Regulatory potential") +
  theme(axis.text.x.top = element_text(colour = 'black', face = "italic", angle = 90, hjust = 0),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.x = element_text(size = 10,face ="bold"),
        panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))



#组合展示
library(patchwork)
#组合图，将注释的图形宽度设置小一点，添加参数guides = 'collect'，这样两幅图的legend就结合在一起了。
pp=p1+p2+p3+plot_layout(ncol = 3, widths  = c(2, length(sender)+7, ncol(vis_ligand_target)),guides = 'collect')
pp & theme(plot.margin = margin(1,2,2,0),
           legend.position = "bottom",
           legend.direction = 'horizontal',
           # legend.justification=c(0,1),
           legend.key.width=unit(0.5,"cm"),
           legend.key.height = unit(0.3, "cm"),
           legend.title.position = 'top')




#receptor
vis_ligand_receptor_network <- prepare_ligand_receptor_visualization(
  ligand_receptor_links_df,
  best_upstream_ligands,
  order_hclust = "both") 

p4  = make_heatmap_ggplot(t(vis_ligand_receptor_network), 
                     y_name = "Ligands", x_name = "Receptors",  
                     color ="springgreen4", legend_title = "Prior interaction potential")+
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.x = element_text(size = 10,face ="bold"),
        panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))


#组合
pp2=p1+p4+p3+plot_layout(ncol = 3, widths  = c(2, nrow(vis_ligand_receptor_network), ncol(vis_ligand_target)),guides = 'collect')
pp2 & theme(plot.margin = margin(1,2,2,0),
           legend.position = "bottom",
           legend.direction = 'horizontal',
           # legend.justification=c(0,1),
           legend.key.width=unit(0.5,"cm"),
           legend.key.height = unit(0.3, "cm"),
           legend.title.position = 'top')



#-------------------------------------------------------------------------------------------
#可视化2：弦图展示受配体
#Circos plots to visualize ligand-target and ligand-receptor interactions
#Assign ligands to sender cells
Assign_ligands_to_celltype <- function(object,ligands,celltype_col,sender){
  
  Average_sender_ligand_exp <- AverageExpression(object,features = ligands,group.by = celltype_col,slot = 'data') 
  Average_sender_ligand_exp <- as.data.frame(Average_sender_ligand_exp$RNA)
  Average_sender_ligand_exp <- Average_sender_ligand_exp[,sender]
  
  func.assign <- function(x) {mean(x)+sd(x)}
  sender_ligand_assignment <- Average_sender_ligand_exp %>% apply(1, function(ligand_expression){
    ligand_expression > func.assign(ligand_expression)}) %>% t()
  
  sender_ligand_assignment <- sender_ligand_assignment %>% apply(2, function(x){x[x == TRUE]}) %>% purrr::keep(function(x){length(x) > 0})
  
  all_assigned_ligands = sender_ligand_assignment %>% lapply(function(x){names(x)}) %>% unlist()
  unique_ligands = all_assigned_ligands %>% table() %>% .[. == 1] %>% names()
  general_ligands = ligands %>% setdiff(unique_ligands)
  
  ligand_type_indication_df <- lapply(names(sender_ligand_assignment), function(sender) {
    unique_ligands_sender <- names(sender_ligand_assignment[[sender]]) %>% setdiff(general_ligands)
    
    if (length(unique_ligands_sender) > 0) {
      return(data.frame(ligand_type = sender, ligand = unique_ligands_sender))
    }}) %>% bind_rows()
  
  ligand_type_indication_df <- bind_rows(ligand_type_indication_df,data.frame(ligand = general_ligands) %>% mutate(ligand_type = "General"))
  
  
  
}




ligand_type_indication_df <- Assign_ligands_to_celltype(sce,
                                                        best_upstream_ligands,
                                                        celltype_col = "celltype",
                                                        sender = sender) 


#Define the ligand-target links of interest
active_ligand_target_links_df$target_type <- "SD" # needed for joining tables
circos_links <- get_ligand_target_links_oi(ligand_type_indication_df,
                                           active_ligand_target_links_df,
                                           cutoff = 0.25) 





ligand_colors <- c("General" = "#377EB8", "Tcell" = "#4DAF4A", "Endo" = "#984EA3",
                   "LY" = "#FF7F00", "Fib" = "#F781BF") 
target_colors <- c("SD" = "#999999") 

vis_circos_obj <- prepare_circos_visualization(circos_links,
                                               ligand_colors = ligand_colors,
                                               target_colors = target_colors,
                                               celltype_order = NULL) 




make_circos_plot(vis_circos_obj, transparency = FALSE,  args.circos.text = list(cex = 0.5)) 



#ligand-receptor
lr_network_top_df <- get_weighted_ligand_receptor_links(best_upstream_ligands,
                                                        expressed_receptors,
                                                        lr_network,
                                                        weighted_networks$lr_sig) %>%
  rename(ligand=from, target=to) %>% 
  mutate(target_type = "SDDDD") %>% 
  inner_join(ligand_type_indication_df)

receptor_colors <- c("SDDDD" = "#E41A1C")

vis_circos_receptor_obj <- prepare_circos_visualization(lr_network_top_df,
                                                        ligand_colors = ligand_colors,
                                                        target_colors = receptor_colors) 


make_circos_plot(vis_circos_receptor_obj, transparency = T,link.visible = TRUE,  args.circos.text = list(cex = 0.8)) 






















