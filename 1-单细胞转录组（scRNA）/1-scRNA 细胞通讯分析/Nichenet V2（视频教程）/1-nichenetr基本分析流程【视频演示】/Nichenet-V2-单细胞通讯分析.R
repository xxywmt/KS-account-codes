
setwd("D:\\KS项目\\公众号文章\\nichenet单细胞通讯分析及可视化")

#=========================================================================================
#1-安装nichenetr v2

# if(!requireNamespace("devtools", quietly = TRUE)) {
#   install.packages("devtools") 
# }

devtools::install_github("saeyslab/nichenetr")
packageVersion('nichenetr')
# [1] ‘2.2.0’

library(nichenetr) 
library(Seurat)
library(SeuratObject)
library(tidyverse)


#understand nichenetr
#nichenetr是由使用条件的，简单来说就是，它适用于有处理的实验，起码是两组，
#例如一个是正常对照，一个是实验处理，nichenet分析需要提供不同条件下receiver cell差异基因列表
#如果你只有稳态的样本，只想看细胞之间互作受配体推测，那么就不适用nichnet，可以使用cellchat或者cpdb


#nichenetr对于seurat v3-v5的object都可以进行分析

#不同于cellchat和cpdb，nichentr先验数据库提供了受配体、作用信号、蛋白以及靶基因等等信息
#NicheNet分析可以帮助我们生成细胞通讯调控的整个过程假设。
#简单来说：可以预测来自微环境或者发送信号细胞的哪个配体最有可能影响目标细胞（receiver/target）中的靶基因表达。
#还可以预测哪些特定的靶基因受到哪些预测配体的影响。


#可能看网上的教程，nichenet有分步法和一步法，不要被迷惑，两者区别不大，一步发其实就是
#将分布的步骤包装为一个函数，但是很多步骤的具体参数可能调整不了，所以我们建议一步步
#分析，以调整分析适合你的数据，本教程也是分步法演示！




#=========================================================================================
#2-Read in NicheNet’s networks
#nichenet分析需要先下载官网提供的先验模型，你可以理解为像cellchat和cpdb一样，需要
#受配体相关信息数据库，nichenet支持人和小鼠的数据分析

#主要有三个文件
#ligand-receptor network：包含潜在配体-受体结合的信息，并用于识别潜在配体。
#ligand-target prior model：描述配体调控靶基因潜力的矩阵，用于配体活性分析。# target genes in rows, ligands in columns
#weighted integrated networks：包含表示配体与受体结合的潜力的权重，并用于可视化

#请注意，nichenetr V2 这些文件都更新了，所以看到网上以前的教程就不要使用那些文件链接了
#因为文件是储存在zenodo.org，很遗憾，这个网站我们很多时候链接不上，所以我就直接下载了，自己读取即可
#服务器wget是可以下载的

#human
# wget https://zenodo.org/record/7074291/files/lr_network_human_21122021.rds
# wget https://zenodo.org/record/7074291/files/ligand_target_matrix_nsga2r_final.rds
# wget https://zenodo.org/record/7074291/files/weighted_networks_nsga2r_final.rds
#read
lr_network <- readRDS('./nichent-human-network/lr_network_human_21122021.rds')
ligand_target_matrix <- readRDS('./nichent-human-network/ligand_target_matrix_nsga2r_final.rds')# target genes in rows, ligands in columns
weighted_networks <- readRDS('./nichent-human-network/weighted_networks_nsga2r_final.rds')

lr_network <- lr_network %>% distinct(from, to)


#如果你的数据是小鼠，那么也有对应的文件直接读取即可，不用像之前一样同源转化
#mouse
# lr_network <- readRDS(url("https://zenodo.org/record/7074291/files/lr_network_mouse_21122021.rds"))
# ligand_target_matrix <- readRDS(url("https://zenodo.org/record/7074291/files/ligand_target_matrix_nsga2r_final_mouse.rds"))
# weighted_networks <- readRDS(url("https://zenodo.org/record/7074291/files/weighted_networks_nsga2r_final_mouse.rds"))

#=========================================================================================
#3-加载单细胞数据
load("D:/KS项目/公众号文章/nichenet单细胞通讯分析及可视化/sce_niche.RData")
table(sce$orig.ident, sce$celltype)
#           Endo  Fib Musc  Ker APCs Other Tcell Mast   LY Mela
# HC_scRNA  434  878  526  792  217    10   343   67   33   47
# SD_scRNA 1201 1083  899 1810  825   850   159  298  134   89
sce = subset(sce, celltype=="Other", invert=T)
table(sce$orig.ident)
# HC_scRNA SD_scRNA 
# 3337     6498 

# sce$group =''
# sce$group = ifelse(sce$orig.ident=="HC_scRNA","HC","SD")

table(sce$group)
# HC   SD 
# 3337 6498
table(sce$group, sce$celltype)
#      Endo  Fib Musc  Ker APCs Tcell Mast   LY Mela
# HC  434  878  526  792  217   343   67   33   47
# SD 1201 1083  899 1810  825   159  298  134   89


#=========================================================================================
#4-analysis=Perform the NicheNet analysis

#粗略的解释一下提到的两个approach：sender-agnostic & Sender-focused approach
#我思考了很久怎么解释才能一下懂，估计初学者刚看教程会被绕疯了，流程跑完可能就理解了，为了不蒙圈，先解释一下
#这是nichenet分析的两种途径：
#所谓的sender-agnostic就是只有receiver cell，不考虑sender，根据receiver cell中基因的表达定义receptor，反过来定义与这些receptor相匹配的ligands
#所谓的Sender-focused就是考虑sender cell，考虑sender cell中基因的表达，结合receiver cell定义的ligands。可以输这种情况才是考虑”互作‘


#-----------------------------------------------------------------------------------------
#sender-agnostic：定义一组潜在配体
#定义receiver cell，只能是一种celltype
#也就是你感兴趣的细胞，我们这里随便选择一个演示
receiver = "Tcell"
expressed_genes_receiver <- get_expressed_genes(receiver, sce, pct = 0.1)

#获取定义的receiver cell中表达基因中receprter基因
all_receptors <- unique(lr_network$to)  
expressed_receptors <- intersect(all_receptors, expressed_genes_receiver)
#将潜在配体定义为所有同源受体表达的配体。
potential_ligands <- lr_network %>% filter(to %in% expressed_receptors) %>% pull(from) %>% unique()



#define sender cell types，作用于receiver，也可以包括receiver cell自身
#还是一样，需要返回sender cell返回在给定细胞簇中表达的基因。
sender_celltypes <- c("Endo","Fib","Musc","Ker","APCs","Tcell","Mast","LY","Mela")
list_expressed_genes_sender <- sender_celltypes %>% unique() %>% lapply(get_expressed_genes, sce, 0.1)
expressed_genes_sender <- list_expressed_genes_sender %>% unlist() %>% unique()
#sender cell表达的配体
potential_ligands_focused <- intersect(potential_ligands, expressed_genes_sender) 

#-----------------------------------------------------------------------------------------
#Define the gene set of interest
#感兴趣的基因集是受体细胞类型中可能受到通讯事件配体影响的基因。
#一般情况下，也就是我们进行了分组，我们可以定义receiver细胞在两组间的差异基因作为基因集
#这可以认为是因为条件改变导致的互作中配体调控导致基因表达模式的改变
#对照组是参考条件，实验组是感兴趣的条件
#那么按照这个思路，感兴趣的基因集可以自定义，比如你通过其他方式知道了某些基因表达的变化

#至于差异基因的分析方式，按照自己的实际数据去选择，不是固定的这里我们就用FindMarkers

seurat_obj_receiver <- subset(sce, idents = receiver)
DE_table_receiver <-  FindMarkers(object = seurat_obj_receiver,
                                  ident.1 = "SD", 
                                  ident.2 = "HC",
                                  group.by = "group",
                                  min.pct = 0.1) %>% rownames_to_column("gene")

geneset_oi <- DE_table_receiver %>% filter(p_val_adj <= 0.05 & abs(avg_log2FC) >= 0.25) %>% pull(gene)
geneset_oi <- geneset_oi %>% .[. %in% rownames(ligand_target_matrix)]

#-----------------------------------------------------------------------------------------
#Define the background genes
#受体细胞群（ligand_target_matrix）中所有表达的基因(expressed_genes_receiver)都被定义为下一步配体优先排序程序的“背景集”。
#背景基因集大小也要看看，一般5000-10000，比感兴趣基因集要大得多
background_expressed_genes <- expressed_genes_receiver %>% .[. %in% rownames(ligand_target_matrix)]

#-----------------------------------------------------------------------------------------
#Perform NicheNet ligand activity analysis
#这一步是NicheNet分析的主要步骤，根据感兴趣基因集中target基因对ligand进行排序
#the results of the sender-agnostic approach
ligand_activities <- predict_ligand_activities(geneset = geneset_oi,
                                               background_expressed_genes = background_expressed_genes,
                                               ligand_target_matrix = ligand_target_matrix,
                                               potential_ligands = potential_ligands)
ligand_activities <- ligand_activities %>% arrange(-aupr_corrected) %>% mutate(rank = rank(desc(aupr_corrected)))

#选择后续分析的ligand数量需要按照实际情况，可以做下面的直方图，截断点是top30
# ggplot(ligand_activities, aes(x=aupr_corrected)) +
#   geom_histogram(color="black", fill="darkorange")  +
#   geom_vline(aes(xintercept=min(ligand_activities %>% top_n(30, aupr_corrected) %>% pull(aupr_corrected))),
#              color="red", linetype="dashed", size=1) +
#   labs(x="ligand activity (PCC)", y = "# ligands") +
#   theme_classic()
best_upstream_ligands <- ligand_activities %>% top_n(30, aupr_corrected) %>% arrange(-aupr_corrected) %>% pull(test_ligand)


#=========================================================================================
#5- Infer target genes and receptors of top-ranked ligands
#活性靶基因推断
#每个ranked ligands具有最高调控潜能的位于感兴趣基因集中的基因定义为Active target genes
#推断基于先验的ligand-target-martrix
active_ligand_target_links_df <- best_upstream_ligands %>%
  lapply(get_weighted_ligand_target_links,
         geneset = geneset_oi,
         ligand_target_matrix = ligand_target_matrix,
         n = 200) %>%
  bind_rows() %>% drop_na()

#如果配体-靶标先验模型的分数低于预定义的截止值（默认值：0.25，自行调整），
#那么将配体-靶标先验模型设置为0。需要自己调整阈值，以进行热图合适的可视化，否则矩阵基本都是0
# active_ligand_target_links <- prepare_ligand_target_visualization(
#   ligand_target_df = active_ligand_target_links_df,
#   ligand_target_matrix = ligand_target_matrix,
#   cutoff = 0.25)
# 
# order_ligands <- intersect(best_upstream_ligands, colnames(active_ligand_target_links)) %>% rev()
# order_targets <- active_ligand_target_links_df$target %>% unique() %>% intersect(rownames(active_ligand_target_links))
# 
# vis_ligand_target <- t(active_ligand_target_links[order_targets,order_ligands])
# 
# make_heatmap_ggplot(vis_ligand_target, "Prioritized ligands", "Predicted target genes",
#                     color = "purple", legend_title = "Regulatory potential") +
#   scale_fill_gradient2(low = "whitesmoke",  high = "purple")


#Receptors of top-ranked ligands
#确定哪些受体与排名靠前的配体具有最高的相互作用潜力。
ligand_receptor_links_df <- get_weighted_ligand_receptor_links(
  best_upstream_ligands, expressed_receptors,
  lr_network, weighted_networks$lr_sig) 



#=========================================================================================
# Sender-focused approach  
#ligand是sender cell表达的，与potential_ligands的交集
ligand_activities_all <- ligand_activities 
best_upstream_ligands_all <- best_upstream_ligands

ligand_activities <- ligand_activities %>% filter(test_ligand %in% potential_ligands_focused)
best_upstream_ligands <- ligand_activities %>% top_n(30, aupr_corrected) %>% arrange(-aupr_corrected) %>%
  pull(test_ligand) %>% unique()


# ligand_aupr_matrix <- ligand_activities %>% filter(test_ligand %in% best_upstream_ligands) %>%
#   column_to_rownames("test_ligand") %>% select(aupr_corrected) %>% arrange(aupr_corrected)
# vis_ligand_aupr <- as.matrix(ligand_aupr_matrix, ncol = 1)
# 
# p_ligand_aupr <- make_heatmap_ggplot(vis_ligand_aupr,
#                                      "Prioritized ligands", "Ligand activity",
#                                      legend_title = "AUPR", color = "darkorange") +
#   theme(axis.text.x.top = element_blank())
# 
# p_ligand_aupr

#target和recepeter和之前一样
active_ligand_target_links_df <- best_upstream_ligands %>%
  lapply(get_weighted_ligand_target_links,
         geneset = geneset_oi,
         ligand_target_matrix = ligand_target_matrix,
         n = 200) %>%
  bind_rows() %>% drop_na()

ligand_receptor_links_df <- get_weighted_ligand_receptor_links(
  best_upstream_ligands, expressed_receptors,
  lr_network, weighted_networks$lr_sig) 




#=========================================================================================
#---Visualizing expression and log-fold change in sender cells
#对于Sender-focused approach，还可以进一步研究哪些发送者细胞群可能是这些配体的真正发送者。
#可以先看看哪些sender cell表达top ligands
DotPlot(subset(sce, celltype %in% sender_celltypes),
        features = rev(best_upstream_ligands), cols = "RdYlBu") + 
  coord_flip() +
  scale_y_discrete(position = "right")



#也可以看是否在实验组 vs HC 中ligand的表达变化情况
#从结果中看，大多数ligand up regulated in 实验处理组
#也是从另一个方面展示这些ligand 可能的重要性
celltype_order <- levels(Idents(sce)) 
DE_table_top_ligands <- lapply(
  celltype_order[celltype_order %in% sender_celltypes],
  get_lfc_celltype, 
  seurat_obj = sce,
  condition_colname = "group",
  condition_oi = "SD",
  condition_reference = "HC",
  celltype_col = "celltype",
  min.pct = 0, logfc.threshold = 0,
  features = best_upstream_ligands 
) 

DE_table_top_ligands <- DE_table_top_ligands %>%  reduce(., full_join) %>% column_to_rownames("gene") 
vis_ligand_lfc <- as.matrix(DE_table_top_ligands[rev(best_upstream_ligands), , drop = FALSE])

p_lfc <- make_threecolor_heatmap_ggplot(vis_ligand_lfc,
                                        "Prioritized ligands", "LFC in Sender",
                                        low_color = "midnightblue", mid_color = "white",
                                        mid = median(vis_ligand_lfc), high_color = "red",
                                        legend_title = "LFC")

p_lfc


# compare rankings between the sender-agnostic and sender-focused approach
(make_line_plot(ligand_activities = ligand_activities_all,
                potential_ligands = potential_ligands_focused) +
    theme(plot.title = element_text(size=11, hjust=0.1, margin=margin(0, 0, -5, 0))))


#=========================================================================================
#=========================================================================================
#=========================================================================================





































