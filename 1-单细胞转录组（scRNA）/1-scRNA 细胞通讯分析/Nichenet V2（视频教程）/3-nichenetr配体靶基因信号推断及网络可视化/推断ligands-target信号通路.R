
#Inferring ligand-to-target signaling paths
#推断ligands-target信号通路
#为了确定配体与目标蛋白之间的信号通路，首先需要查看哪些转录因子最可能调控目标基因，并且与配体的距离最近。（基于整合的配体-信号通路和基因调控网络中的边的权重）。
#然后，确定这些转录因子与感兴趣的配体之间的最短路径，并将参与该路径的基因视为重要的信号传递介质。
#最后，模型数据中查找所有配体、信号传递介质、转录因子和目标基因之间的相互作用。



#对于这个分析推断，我们需要自己定义
#感兴趣的ligands
#感兴趣的target genes

#首先需要加载必须的数据库模型，如果链接读取不成功，建议自己下载读入
library(nichenetr)
library(tidyverse)
library(DiagrammeR)

weighted_networks <- readRDS('./nichent-human-network/weighted_networks_nsga2r_final.rds')
ligand_tf_matrix <- readRDS('./nichent-human-network/ligand_tf_matrix_nsga2r_final.rds')

lr_network <- readRDS('./nichent-human-network/lr_network_human_21122021.rds')
sig_network <- readRDS('./nichent-human-network/signaling_network_human_21122021.rds')
gr_network <- readRDS('./nichent-human-network/gr_network_human_21122021.rds')


#定义感兴趣的ligands和target，这取决于你自己研究
ligands_oi <- "LRPAP1" 
targets_oi <- c("CDKN1A","VEGFA")

#Extract possible signaling paths between a ligand and target gene of interest. The most highly weighted path(s) will be extracted.
ligand_target_signaling_list <- get_ligand_signaling_path(ligands_all = ligands_oi,
                                                      targets_all = targets_oi,
                                                      weighted_networks = weighted_networks,
                                                      ligand_tf_matrix = ligand_tf_matrix,
                                                      top_n_regulators = 4,#The number of top regulators that should be included in the ligand-target signaling network.  
                                                      minmax_scaling = TRUE) #标准化边缘权重

#Prepare extracted ligand-target signaling network for visualization with DiagrammeR.
graph_min_max <- diagrammer_format_signaling_graph(signaling_graph_list = ligand_target_signaling_list,
                                                   ligands_all = ligands_oi, targets_all = targets_oi,
                                                   sig_color = "indianred", gr_color = "steelblue")



head(graph_min_max$edges_df)
# id from to  rel  penwidth     color
# 1  1    1  3 <NA> 1.3659550 indianred
# 2  2    1  4 <NA> 1.4384229 indianred
# 3  3    1  6 <NA> 1.1312300 indianred
# 4  4    1  7 <NA> 0.8400395 indianred
# 5  5    1  8 <NA> 0.8034608 indianred
# 6  6    1 10 <NA> 0.8951246 indianred

head(graph_min_max$nodes_df)
# id type  label nodes  style width fillcolor fontcolor
# APP     1 <NA>    APP     1 filled  0.75    grey50     white
# ESR1    2 <NA>   ESR1     2 filled  0.75    grey50     white
# JUN     3 <NA>    JUN     3 filled  0.75    grey50     white
# LRP1    4 <NA>   LRP1     4 filled  0.75    grey50     white
# LRPAP1  5 <NA> LRPAP1     5 filled  0.75 indianred     white
# MAPK1   6 <NA>  MAPK1     6 filled  0.75    grey50     white


#可视化-保存为pdf
graph_min_max %>% export_graph(file_name = "./graph1.pdf", file_type='pdf', 
                               title = " ",width=100,height=90)







#look which of the collected data sources support the interactions in this network
data_source_network = infer_supporting_datasources(signaling_graph_list = ligand_target_signaling_list,lr_network = lr_network, sig_network = sig_network, gr_network = gr_network)
head(data_source_network) 
# A tibble: 6 × 5
# from  to     source                     database        layer     
# <chr> <chr>  <chr>                      <chr>           <chr>     
#   1 ESR1  CDKN1A harmonizome_CHEA           harmonizome_gr  regulatory
# 2 ESR1  CDKN1A harmonizome_TRANSFAC_CUR   harmonizome_gr  regulatory
# 3 ESR1  CDKN1A regnetwork_source          regnetwork      regulatory
# 4 ESR1  CDKN1A trrust                     trrust          regulatory
# 5 ESR1  CDKN1A harmonizome_GEO_TF         harmonizome_gr  regulatory
# 6 ESR1  CDKN1A evex_regulation_expression evex_expression regulatory


