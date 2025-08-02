setwd('D:\\KS项目\\公众号文章\\Multinechenetr多组受配体分析')
# install.packages("devtools")
# devtools::install_github("saeyslab/nichenetr")
devtools::install_github("saeyslab/multinichenetr")
library(multinichenetr)

#==================================================================================
#multinichenetr主要目标是分析在两组之间（实验组 vs 对照）哪些受配体互作是差异表达以及具有活性差异
#相比于NicheNet，multinichenetr更加强大：
#2、适用于复杂的实验设计，多样本多组设计，以及可以多个receiver cell分析
#3、能够整合其他互补数据，例如蛋白组学，以确定细胞-细胞相互作用的优先级
#1、考虑更多的信息有限排列互作，除了配体活性外，还有考虑差异表达和细胞类型特异性表达
# >>>Upregulation of the ligand in a sender cell type and/or upregulation of the receptor in a receiver cell type - in the condition of interest.
# >>>配体和受体在同一组的各个样本中有足够高的表达水平（以减轻离群样本的影响）。
# >>>the ligand in the sender cell type and receptor in the receiver cell type 细胞类型和条件特异性表达（减轻上调，但仍然相对弱表达的配体/受体的影响）
# >>>高NicheNet配体活性，根据受体细胞类型中预测靶基因的富集程度，进一步优先考虑配体-受体对

#multiichenet将以上这些标准结合在一个单一的优先级评分中，该评分在所有sender-receiver pairs也具有可比性。
#multiichenet拓展了nichenet仅依靠ligand activaty的优先级排序


#注意：：：
#multinichenetr执行多组分析，建议单细胞数据又样本重复，每组至少4个样本
#因为它的差异分析是基于为bulk，如果没有重复或者样本少，那么差异分析的优势就不能体现了
#对于少样本的数据，也有替代方法(!!!由于我没有有重复的样本，那么这个教程的演示使用官网的数据)
#multinichenetr的input需要是SingleCellExperiment object，所以你是seurat对象就需要转化
#sce = Seurat::as.SingleCellExperiment(seurat_obj, assay = "RNA")

#===================================================================================
#       一、prepare work 准备分析
#===================================================================================
library(SingleCellExperiment)
library(dplyr)
library(ggplot2)
library(nichenetr)
library(multinichenetr)
library(Seurat)
#----------------------------------------------------------------------------------
# scetion1.1：加载模型数据  Load NicheNet's ligand-receptor network and ligand-target matrix
#先验网络模型记得用V2，目前是V2版本（2024-10-23）
#我们是人的数据，这里加载human的网络模型数据即可

#lr
lr_network_all = readRDS('./multinechenetr-human-network/lr_network_human_allInfo_30112033.rds') %>% 
  mutate(ligand = convert_alias_to_symbols(ligand, organism = "human"), 
         receptor = convert_alias_to_symbols(receptor, organism = "human"))
  
lr_network_all = lr_network_all  %>% mutate(ligand = make.names(ligand), receptor = make.names(receptor)) #对lr_network_all数据框中的ligand列和receptor列的值进行处理，使得这些值变为有效的R变量名。
lr_network = lr_network_all %>% distinct(ligand, receptor)#去除重复的行，只保留唯一的组合

#weight matrix
ligand_target_matrix = readRDS('./multinechenetr-human-network/ligand_target_matrix_nsga2r_final.rds')# target genes in rows, ligands in columns
colnames(ligand_target_matrix) = colnames(ligand_target_matrix) %>% convert_alias_to_symbols(organism = "human") %>% make.names()
rownames(ligand_target_matrix) = rownames(ligand_target_matrix) %>% convert_alias_to_symbols(organism = "human") %>% make.names()

lr_network = lr_network %>% filter(ligand %in% colnames(ligand_target_matrix))
ligand_target_matrix = ligand_target_matrix[, lr_network$ligand %>% unique()]


#----------------------------------------------------------------------------------
# scetion1.2：load your data
sce_subset_misc <- readRDS("D:/KS项目/公众号文章/Multinechenetr多组受配体分析/sce_subset_misc.rds")
sce = alias_to_symbol_SCE(sce_subset_misc, "human") %>% makenames_SCE()

# sce1 <- as.Seurat(sce_subset_misc)
# unique(sce1$Annotation_v2.0)
# unique(sce1$MIS.C.AgeTier)
# unique(sce1$ShortID)

#！！！multinichenetr建议每个样本中每种celltype有足够的数量
table(sce1$ShortID, sce1$MIS.C.AgeTier)
#      A    M    S
# A1 1335    0    0
# A2  863    0    0
# A3  816    0    0
# A4 1312    0    0
# M1    0 1052    0
# M2    0  229    0
# M3    0  704    0
# M4    0  927    0
# M5    0  248    0
# M6    0  368    0
# M7    0 1756    0
# S1    0    0  812
# S2    0    0  497
# S3    0    0  731
# S4    0    0 1174
# S5    0    0  519


table(sce1$ShortID, sce1$Annotation_v2.0)
#           L_NK_CD56._CD16.   L_T_TIM3._CD38._HLADR.   M_Monocyte_CD16
# A1             1302                     27               6
# A2              712                    137              14
# A3              462                    291              63
# A4             1273                     36               3
# M1              158                    873              21
# M2               53                    102              74
# M3              273                    426               5
# M4              573                    130             224
# M5               96                     56              96
# M6               47                    320               1
# M7              367                   1193             196
# S1              620                     76             116
# S2              355                     38             104
# S3              352                     50             329
# S4             1082                     21              71
# S5              329                     23             167


# sample_id = "ShortID"
# group_id = "MIS.C.AgeTier"
# celltype_id = "Annotation_v2.0"
# rm(sce1,sce_subset_misc)

#----------------------------------------------------------------------------------
#scetion 1.3 :Prepare the settings of the MultiNicheNet cell-cell communication analysis
#设置三个关键信息，也就是你单细胞数据中关于group, sample 和cell type IDs这三组分类的列名
#这个示例数据中，M组是疾病组，S和A是健康组
#在这个数据中，分别储存在以下三列
sample_id = "ShortID"
group_id = "MIS.C.AgeTier"
# celltype_id = "Annotation_v2.0"

#有协变量或者批次效应的数据，可设置，本数据不包含，设置NA即可
covariates = NA
batches = NA

#！！！自己的数据，也要做一下make.names，确保这些是有效变量名
#SummarizedExperiment::colData(sce)$ShortID = SummarizedExperiment::colData(sce)$ShortID %>% make.names()
#SummarizedExperiment::colData(sce)$MIS.C.AgeTier = SummarizedExperiment::colData(sce)$MIS.C.AgeTier %>% make.names()
#SummarizedExperiment::colData(sce)$Annotation_v2.0 = SummarizedExperiment::colData(sce)$Annotation_v2.0 %>% make.names()


#----------------------------------------------------------------------------------
#section 1.4:设置比较组
#比如有A，B，C三个组，要想比较一个组与其他组，例如A与其他两组比较，设置形式为 A vs B+C
#如果只想两个组比较，设置A vs B, B vs C等等即可
#！！！一个对比要用单引号括起来‘’，没有空格，多个对比用双引号括起来“”。
contrasts_oi = c("'M-(S+A)/2','S-(M+A)/2','A-(S+M)/2'")
contrast_tbl = tibble(contrast = c("M-(S+A)/2","S-(M+A)/2", "A-(S+M)/2"),
                      group = c("M","S","A"))

# contrasts_oi = c("'M-S','S-M'")
# contrast_tbl = tibble(contrast = c('M-S','S-M'), group = c("M",,"S"))


#----------------------------------------------------------------------------------
#section 1.5:sendercell，receiver cells
# SummarizedExperiment::colData(sce)[,celltype_id] %>% unique()
# [1] "L_T_TIM3._CD38._HLADR." "L_NK_CD56._CD16."       "M_Monocyte_CD16" 
library(dplyr)
sce$celltype <- ""
sce$celltype <- case_when(sce$Annotation_v2.0=="L_T_TIM3._CD38._HLADR." ~ "HLADR",
                          sce$Annotation_v2.0=="L_NK_CD56._CD16." ~ "NK",
                          sce$Annotation_v2.0=="M_Monocyte_CD16" ~ "Monocyte")

celltype_id = "celltype"
SummarizedExperiment::colData(sce)[,celltype_id] %>% unique()
# [1] "HLADR"    "NK"       "Monocyte"

# senders_oi = SummarizedExperiment::colData(sce)[,celltype_id] %>% unique()
# receivers_oi = SummarizedExperiment::colData(sce)[,celltype_id] %>% unique()
senders_oi = c("HLADR","NK","Monocyte")
receivers_oi = c("HLADR","NK","Monocyte")
sce = sce[, SummarizedExperiment::colData(sce)[,celltype_id] %in% c(senders_oi, receivers_oi)]

# 需要注意，如果有在你的数据中，你只想分析指定组，还有其他分组或者cells请删除
# conditions_keep = c("M", "S", "A")
# sce = sce[, SummarizedExperiment::colData(sce)[,group_id] %in% conditions_keep]


#===================================================================================
#       二、Running the MultiNicheNet
#===================================================================================
#----------------------------------------------------------------------------------
#section 2.1:Cell-type filtering
#就是通俗的细胞过滤，看每个sample中celltype的数量，太少的过滤掉
#因为目前的差异分析依赖的是：(currently via Muscat - pseudobulking + EdgeR)，所以要保证每个样本要有足够的细胞数量
#建议使用min_cells = 10，除非数据集有几个较少的感兴趣的cells。对于这些数据集，建议min_cells = 5。
#最终，每组至少有2个sample

abundance_info = get_abundance_info(
  sce = sce,
  sample_id = sample_id, 
  group_id = group_id, 
  celltype_id = celltype_id,
  min_cells = 10,
  senders_oi = senders_oi, 
  receivers_oi = receivers_oi,
  batches = batches)

# abundance_info$abund_plot_sample
# 
# 
# abundance_df_summarized = abundance_info$abundance_data %>%
#   mutate(keep = as.logical(keep)) %>%
#   group_by(group_id, celltype_id) %>%
#   summarise(samples_present = sum((keep)))
# 
# celltypes_absent_one_condition = abundance_df_summarized %>%
#   filter(samples_present == 0) %>% pull(celltype_id) %>% unique()
# # find truly condition-specific cell types by searching for cell types
# # truely absent in at least one condition
# 
# celltypes_present_one_condition = abundance_df_summarized %>%
#   filter(samples_present >= 2) %>% pull(celltype_id) %>% unique()
# # require presence in at least 2 samples of one group so
# # it is really present in at least one condition
# 
# condition_specific_celltypes = intersect(
#   celltypes_absent_one_condition,
#   celltypes_present_one_condition)
# 
# total_nr_conditions = SummarizedExperiment::colData(sce)[,group_id] %>%
#   unique() %>% length()
# 
# absent_celltypes = abundance_df_summarized %>%
#   filter(samples_present < 2) %>%
#   group_by(celltype_id) %>%
#   count() %>%
#   filter(n == total_nr_conditions) %>%
#   pull(celltype_id)
# 
# print("condition-specific celltypes:")
# ## [1] "condition-specific celltypes:"
# print(condition_specific_celltypes)
# ## character(0)
# 
# print("absent celltypes:")
# ## [1] "absent celltypes:"
# print(absent_celltypes)
# ## character(0)
# 
# analyse_condition_specific_celltypes = FALSE
# if(analyse_condition_specific_celltypes == TRUE){
#   senders_oi = senders_oi %>% setdiff(absent_celltypes)
#   receivers_oi = receivers_oi %>% setdiff(absent_celltypes)
# } else {
#   senders_oi = senders_oi %>%
#     setdiff(union(absent_celltypes, condition_specific_celltypes))
#   receivers_oi = receivers_oi %>%
#     setdiff(union(absent_celltypes, condition_specific_celltypes))
# }
# 
# sce = sce[, SummarizedExperiment::colData(sce)[,celltype_id] %in%
#             c(senders_oi, receivers_oi)
# ]

#----------------------------------------------------------------------------------
#section 2.2:Gene filtering
#基因的过滤就是说，一个基因至少要在百分之几的样本中表达
#min_sample_prop = 0.50就表示50%，例如有4个样本，这个基因至少在2个样本中表达
#除了考虑样本，还要考虑基因怎样才能定义为表达，需要看一个基因在一个样本细胞中表达的比例
#fraction_cutoff = 0.05表示至少5%的细胞表达此基因，fraction_cutoff建议不要大于0.1
min_cells=10
fraction_cutoff = 0.05
min_sample_prop = 0.5

frq_list = get_frac_exprs(
  sce = sce, 
  sample_id = sample_id, celltype_id =  celltype_id, group_id = group_id, 
  batches = batches, 
  min_cells = min_cells, 
  fraction_cutoff = fraction_cutoff, 
  min_sample_prop = min_sample_prop)
#保留至少在一种celltype中表达的基因
genes_oi = frq_list$expressed_df %>% filter(expressed == TRUE) %>% pull(gene) %>% unique() 
sce = sce[genes_oi, ]


#----------------------------------------------------------------------------------
#section 2.3：Pseudobulk expression calculation
#确定并标准化每个样本中每个表达基因在每种细胞类型中的Pseudobulk表达水平
#这个函数会将sender cell ligand，receiver cell receptor的表达结合，方便后续定义配体和受体的细胞类型特异性标准。
abundance_expression_info = process_abundance_expression_info(
  sce = sce, 
  sample_id = sample_id, group_id = group_id, celltype_id = celltype_id, 
  min_cells = min_cells, 
  senders_oi = senders_oi, 
  receivers_oi = receivers_oi, 
  lr_network = lr_network, 
  batches = batches, 
  frq_list = frq_list, 
  abundance_info = abundance_info)

#----------------------------------------------------------------------------------
#section 2.4：Differential expression (DE) analysis: determine which genes are differentially expressed
#按照之前设置的比较组，对recevier和sender cell进行差异分析
#基于差异基因，随后可以定义配体在发送者和受体在受体中的差异表达水平，并定义受体细胞类型中受影响的靶基因集（这将用于配体活性分析）。

#差异分析
DE_info = get_DE_info(
  sce = sce, 
  sample_id = sample_id, group_id = group_id, celltype_id = celltype_id, 
  batches = batches, covariates = covariates, 
  contrasts_oi = contrasts_oi, 
  min_cells = min_cells, 
  expressed_df = frq_list$expressed_df)#认为在每种细胞类型中表达的基因

celltype_de = DE_info$celltype_de$de_output_tidy

#将差异结果于ligands和receptor结合，看看他们表达的差异性
sender_receiver_de = multinichenetr::combine_sender_receiver_de(
  sender_de = celltype_de,
  receiver_de = celltype_de,
  senders_oi = senders_oi,
  receivers_oi = receivers_oi,
  lr_network = lr_network)

#----------------------------------------------------------------------------------
#section 2.5：Ligand activity prediction：基于差异分析结果预测NicheNet配体活性和NicheNet配体-靶基因关系

#这里是基于对receiver cell预测效应来对interaction进行优先级排序
#假设对于group-specific最重要的相互作用是那些导致receiver cell中group-specific基因表达变化的相互作用。

#于之前的nichenet一样，还是需要先假定一个geneset of interest”，这里是celltype差异基因
#在配体活性预测中，将评估target基因在感兴趣的基因组中的富集程度。如果某个配体的高度调控target在该基因集中比背景基因集更高，我们预测该配体可能具有较高的活性。
#这里要求感兴趣的基因集需要有一个合适的但是不能太大的数目，理想情况下，geneset_oi/background的比率应该在0.005和0.1之间（或接近这些比率）


#2.5.1 计算geneset_oi-vs-background ratios 


#所以为了根据前面差异结果定义合适的geneset of interest，需要计算geneset_oi-vs-background ratios ，
#关于差异基因p值和FC阈值的筛选需要按照实际数据调整.
#！！！注意事项，默认logFC_threshold = 0.50，使用pval <= 0.05 而不是p_val_adj
#作者解释说是因为单细胞样本少的问题，缺乏统计能力，但是你的每个组sample数量>20,建议用p_val_adj
#当然，两外一种情况就是你的两组生物学差异本身很大，会得到很多的差异基因，这时候也可以增大logFC和使用p_val_adj。

logFC_threshold = 0.50
p_val_threshold = 0.05
p_val_adj = FALSE 
geneset_assessment = contrast_tbl$contrast %>% 
  lapply(process_geneset_data, 
         celltype_de, logFC_threshold, p_val_adj, p_val_threshold) %>% bind_rows() 
geneset_assessment



#2.5.2 Perform the ligand activity analysis and ligand-target inference
#这里ligand activity分析和ligand-target推断是合在一起一个函数分析，但是还是先进行ligand activity，后进行ligand-target
#和nichenetr一样，ligand-target推断需要选择ligands预测的前n个靶基因（数量需要自己定义，默认250，这里使用的是nichenet函数）
#对于这个参数的设置不要太过担心，他不会影响配体的预测分析，仅仅影响下游可视化网络中基因的多少。
#所以作者建议数量可以自调整设置尝试，以便在感兴趣的情况下，可以探索较少但更确定的目标基因，或者反之亦然。
#配体活性分析并线分析，设置相应的线程数即可（cores_system ），celltype与设置的比较组越多，计算时间越长

ligand_activities_targets_DEgenes = suppressMessages(suppressWarnings(
  get_ligand_activities_targets_DEgenes(
    receiver_de = celltype_de,
    receivers_oi = intersect(receivers_oi, celltype_de$cluster_id %>% unique()),
    ligand_target_matrix = ligand_target_matrix,
    logFC_threshold = logFC_threshold,
    p_val_threshold = p_val_threshold,
    p_val_adj = F,
    top_n_target = 250,
    verbose = T, 
    n.cores = 2
  )
))


#----------------------------------------------------------------------------------
#section 2.6: Prioritization: rank cell-cell communication patterns through multi-criteria prioritization
#这一步，结合前面计算的信息，根据组别或条件特异性对所有的sender-ligand—receiver-receptor排序
#优先级评分需要考虑很多标准，作者最终将这些标准合并在一个单独的综合优先级score中。
#！！！需要注意的参数：
#scenario = "regular"，默认设置，这里表示所有的标准权重都是相同的。
#scenario = "lower_DE"则表示DE权重减半，ligand activity的权重双倍，这种适用于你的通讯可能并不是由差异基因引起的
#scenario = "no_frac_LR_expr"表示忽略在“同一组的许多样品中配体和受体的表达水平足够高”的标准，这适用于样本数有限的数据


#对于NicheNet配体活性，可以选择优先考虑仅诱导靶基因上调的配体（ligand_activity_down = FALSE）或可能导致上调和下调的配体（ligand_activity_down = TRUE）。
#前者的优势是结果好解释，优先的配体-受体对将在感兴趣的条件下上调
#后者结果可能难以解释，但是我们也可以想象，靶基因下调，也是正常的，说明相互作用导致的基因抑制，这方面的分析建议选择ligand_activity_down = FALSE


sender_receiver_tbl = sender_receiver_de %>% distinct(sender, receiver)
metadata_combined = SummarizedExperiment::colData(sce) %>% tibble::as_tibble()

if(!is.na(batches)){
  grouping_tbl = metadata_combined[,c(sample_id, group_id, batches)] %>% 
    tibble::as_tibble() %>% distinct()
  colnames(grouping_tbl) = c("sample","group",batches)
} else {
  grouping_tbl = metadata_combined[,c(sample_id, group_id)] %>% tibble::as_tibble() %>% distinct()
  colnames(grouping_tbl) = c("sample","group")
}


prioritization_tables = suppressMessages(multinichenetr::generate_prioritization_tables(
  sender_receiver_info = abundance_expression_info$sender_receiver_info,
  sender_receiver_de = sender_receiver_de,
  ligand_activities_targets_DEgenes = ligand_activities_targets_DEgenes,
  contrast_tbl = contrast_tbl,
  sender_receiver_tbl = sender_receiver_tbl,
  grouping_tbl = grouping_tbl,
  scenario = "regular", # all prioritization criteria will be weighted equally
  fraction_cutoff = 0.05, 
  abundance_data_receiver = abundance_expression_info$abundance_data_receiver,
  abundance_data_sender = abundance_expression_info$abundance_data_sender,
  ligand_activity_down = F
))


# prioritization_tables$group_prioritization_tbl
#最终得优先级排序表

#至此，所有基本的分析就结束了，这代码如同老太太得裹脚布，又臭又长，了解各部分参数后，用一步法函数吧！

#一个额外的内容，如果你是多样本有重复的数据，还可以观察所有样本中配体受体的表达是否与NicheNet预测的靶基因的表达相关。
#据此进行优先级排序
# lr_target_prior_cor = lr_target_prior_cor_inference(
#   receivers_oi = prioritization_tables$group_prioritization_tbl$receiver %>% unique(),
#   abundance_expression_info = abundance_expression_info,
#   celltype_de = celltype_de,
#   grouping_tbl = grouping_tbl,
#   prioritization_tables = prioritization_tables,
#   ligand_target_matrix = ligand_target_matrix,
#   logFC_threshold = logFC_threshold,
#   p_val_threshold = p_val_threshold,
#   p_val_adj = p_val_adj
# )

#保存所有分析结果：

path = "./"

multinichenet_output = list(
  celltype_info = abundance_expression_info$celltype_info,
  celltype_de = celltype_de,
  sender_receiver_info = abundance_expression_info$sender_receiver_info,
  sender_receiver_de =  sender_receiver_de,
  ligand_activities_targets_DEgenes = ligand_activities_targets_DEgenes,
  prioritization_tables = prioritization_tables,
  grouping_tbl = grouping_tbl
) 


saveRDS(multinichenet_output, paste0(path, "multinichenet_output.rds"))


# 一步函数：Running the MultiNicheNet wrapper function
# multinichenet_output = multi_nichenet_analysis(
#   sce = sce, 
#   celltype_id = celltype_id, sample_id = sample_id, group_id = group_id, 
#   batches = batches, covariates = covariates, 
#   lr_network = lr_network, ligand_target_matrix = ligand_target_matrix, 
#   contrasts_oi = contrasts_oi, contrast_tbl = contrast_tbl, 
#   senders_oi = senders_oi, receivers_oi = receivers_oi,
#   min_cells = min_cells, 
#   fraction_cutoff = fraction_cutoff, 
#   min_sample_prop = min_sample_prop,
#   scenario = scenario, 
#   ligand_activity_down = ligand_activity_down,
#   logFC_threshold = logFC_threshold, 
#   p_val_threshold = p_val_threshold, 
#   p_val_adj = p_val_adj, 
#   empirical_pval = empirical_pval, 
#   top_n_target = top_n_target, 
#   n.cores = n.cores, 
#   verbose = TRUE
# )

#===================================================================================
#       三、可视化
#===================================================================================

multinichenet_output <- readRDS("D:/KS项目/公众号文章/Multinechenetr多组受配体分析/multinichenet_output.rds")

#可视化interactions
#弦图
#可视化每个组中，感兴趣sender与receiver最优先级的受配体对
#首先提取数据，可视化排序score top多少的受配体对
prioritized_tbl_oi_all = get_top_n_lr_pairs(
  multinichenet_output$prioritization_tables, 
  top_n = 30, 
  rank_per_group = T)


prioritized_tbl_oi = 
  multinichenet_output$prioritization_tables$group_prioritization_tbl %>%
  filter(id %in% prioritized_tbl_oi_all$id) %>%
  distinct(id, sender, receiver, ligand, receptor, group) %>% 
  left_join(prioritized_tbl_oi_all)

# prioritized_tbl_oi <- na.omit(prioritized_tbl_oi)
prioritized_tbl_oi$prioritization_score[is.na(prioritized_tbl_oi$prioritization_score)] = 0


senders_receivers = union(prioritized_tbl_oi$sender %>% unique(), prioritized_tbl_oi$receiver %>% unique()) %>% sort()

colors_sender = RColorBrewer::brewer.pal(n = length(senders_receivers), name = 'Spectral') %>% magrittr::set_names(senders_receivers)
colors_receiver = RColorBrewer::brewer.pal(n = length(senders_receivers), name = 'Spectral') %>% magrittr::set_names(senders_receivers)


par(mfrow = c(2,2), xpd=TRUE)
circos_list = make_circos_group_comparison(prioritized_tbl_oi, colors_sender, colors_receiver)


#整合气泡图
#可视化每组受配体详细信息
prioritized_tbl_oi_M_30 = prioritized_tbl_oi_all %>%  filter(group == "M")
plot_oi = make_sample_lr_prod_activity_plots_Omnipath(
  multinichenet_output$prioritization_tables, 
  prioritized_tbl_oi_M_30 %>% inner_join(lr_network_all)
)
plot_oi



#可视化target基因
#可以设定感兴趣的组，感兴趣的receiver cell

group_oi = "M"
receiver_oi = "Monocyte"
prioritized_tbl_oi_M_10 = get_top_n_lr_pairs(
  multinichenet_output$prioritization_tables, 
  10,  groups_oi = group_oi, receivers_oi = receiver_oi)


combined_plot = make_ligand_activity_target_plot(
  group_oi, 
  receiver_oi, 
  prioritized_tbl_oi_M_10,
  multinichenet_output$prioritization_tables, 
  multinichenet_output$ligand_activities_targets_DEgenes, 
  contrast_tbl, 
  multinichenet_output$grouping_tbl, 
  multinichenet_output$celltype_info, 
  ligand_target_matrix, 
  plot_legend = FALSE)
combined_plot
## $combined_plot












