setwd('D:\\KS项目\\公众号文章\\ggtree复现Nature层次聚类树')
human_data <- read.csv('GSE44183_human_expression_mat.csv', header = T, row.names = 1,check.names = F)
human_data <- t(human_data)

#计算距离并进行聚类
library(ggtree)
sampleTree = hclust(dist(human_data), method = "average")
col_cluster <- setNames(c(rep("#AEC7E8",3),rep("#FFBB78",3),
                          rep("#9467BD",2),rep("#7200DA",3),
                          rep("#17BECF",4),rep("#FF7F0E",11),
                          rep("#2CA02C",3)),
                                   c("oocyte1","oocyte2","oocyte3",
                                     "pronuclear1","pronuclear2","pronuclear3",
                                     "zygote1","zygote2",
                                     "2_cell1","2_cell2","2_cell3",
                                     "4_cell1","4_cell2","4_cell3","4_cell4",
                                     "8_cell1","8_cell2","8_cell3","8_cell4",
                                     "8_cell5","8_cell6","8_cell7","8_cell8","8_cell9",    
                                     "8_cell10","8_cell11",
                                     "morula1","morula2","morula3"))
# #绘制聚类图
p <- ggtree(sampleTree) +  #聚类树
  geom_tippoint(size = 2, color=col_cluster) +  #不要节点的时候设置为0， color设置颜色，这里不同的组使用不同的颜色
  xlim_tree(0.1)+#树的长度
  geom_tiplab(hjust = -0.5, color=col_cluster)#设置树端文字和颜色

#==================================================================================
#设置聚类树的分组
cluster_tree<-list(oocyte = c("oocyte1","oocyte2","oocyte3"),     
                   pronuclear=c("pronuclear1","pronuclear2","pronuclear3"),
                   zygote=c("zygote1","zygote2"),     
                   cell2=c("2_cell1","2_cell2","2_cell3"),     
                   cell4=c("4_cell1","4_cell2","4_cell3","4_cell4"),     
                   cell8=c("8_cell1","8_cell2","8_cell3","8_cell4",
                           "8_cell5","8_cell6","8_cell7","8_cell8","8_cell9",    
                           "8_cell10","8_cell11"),   
                   morula=c("morula1","morula2","morula3") )#根据上面的聚类结果设置分组，存储为list
library(treeio)
library(ggplot2)
tree1 <- as.phylo(sampleTree)#将hclust组的tree对象转化为phylo
tree2<-groupOTU(tree1,cluster_tree)#将分组添加到tree


# MRCA(tree2, "4_cell1","4_cell2","4_cell3","4_cell4")

ggtree(tree2, #聚类树
       aes(color=group), #分组颜色
       size=1) +  #树枝大小
  guides(color ="none")+#不要legend
  scale_color_manual(values = c("black","#AEC7E8","#FFBB78",
                                       "#9467BD","#7200DA","#17BECF","#FF7F0E","#2CA02C"))+
                                         geom_highlight(node = 33, fill="#9467BD")+
  theme_tree2()+ 
  coord_cartesian(xlim=c(0,20000))+
  geom_cladelabel(node=33,label="8-cell", offset=10,barsize =1,color=c("black","#9467BD"), fontsize = 4)+ 
  geom_cladelabel(node=34,label="Morula",offset=10,barsize =1,color=c("black","#7200DA"), fontsize = 4)+ 
  geom_cladelabel(node=46,label="Pronuclear",offset=10,barsize=1,color=c("black","#FF7F0E"), fontsize = 4)+ 
  geom_cladelabel(node=49,label="oocyte",offset=10,barsize=1,color=c("black","#17BECF"), fontsize = 4) + 
  geom_cladelabel(node=7,label="zygote",offset=10,barsize=1,color=c("black","#2CA02C"), fontsize = 4)+ 
  geom_cladelabel(node=8,label="zygote",offset=10,barsize=1,color=c("black","#2CA02C"), fontsize = 4) + 
  geom_cladelabel(node=35,label="2-cell",offset=10,barsize=1,color=c("black","#AEC7E8"), fontsize = 4) + 
  geom_cladelabel(node=41,label="4-cell",offset=10,barsize=1,color=c("black","#FFBB78"), fontsize = 4) 


# remotes::install_github('YuLab-SMU/ggtree')
