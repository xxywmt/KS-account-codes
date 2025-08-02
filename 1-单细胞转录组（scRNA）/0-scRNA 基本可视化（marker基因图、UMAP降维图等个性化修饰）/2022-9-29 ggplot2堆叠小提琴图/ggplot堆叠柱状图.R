
setwd("D:/KS项目/公众号文章/ggplot_堆叠vln")
df <- read.csv("vln.csv", header = T)
library(Seurat)
library(tidyverse)
library(ggplot2)
library(patchwork)

# 
df$cluster=factor(df$cluster,
                              levels = c('YSMP','ErP',"MkP","GMP",
                                         "Myeloblast","Monocyte","Mac_1",
                                         "Mac_2","Mac_3","Mac_4",
                                         "HSPC","CD7loP","CD7hiP",'ILC',"Mast cell"))



df=df[order(df$cluster),]
df$cluster=factor(df$cluster,levels = unique(df$cluster))

#转化为长数据
library(tidyr)
df <-gather(df, gene, value, 2:21)
data_long_t

# 小提琴图的填充颜色
nature_col = c("#AEC7E8","#FFBB78","#9467BD","#7200DA",
               "#17BECF","#FF7F0E","#C49C94","#2CA02C","#8C564B",
               "#E377C2","#D62728","#FF9896","#98DF8A","#BCBD22","#C5B0D5")

# 堆积小提琴图
ggplot(df,aes(x=gene,y=value,fill=cluster))+
  geom_violin(scale = "width",trim = F,
              draw_quantiles = c(0.25, 0.5, 0.75))+
  scale_fill_manual(values = nature_col)+
  facet_grid(cluster~.)+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        axis.text.x = element_text(angle = 90,hjust = 1,vjust = .5),
        strip.text.y = element_text(angle = 0),
        axis.title.x = element_blank(),
        axis.ticks = element_blank(),
        axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        strip.background = element_blank(),
        legend.position = "none")









