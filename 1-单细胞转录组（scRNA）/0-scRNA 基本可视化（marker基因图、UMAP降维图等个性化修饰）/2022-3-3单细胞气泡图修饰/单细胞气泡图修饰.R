#-----------------------------marker基因个性化可视2----------------------------

#气泡热图1----------------------------------简单修饰
marker <- c("ACKR1","RAMP2",
            "LUM","COL3A1",
            "KRT14","KRT5",
            "CD69","CD52")
DotPlot(Macrodata, features = marker)+coord_flip()+
  theme_bw()+
  theme(panel.grid = element_blank(), axis.text.x=element_text(hjust = 1,vjust=0.5))+
  labs(x=NULL,y=NULL)+guides(size=guide_legend(order=3))+
  scale_color_gradientn(values = seq(0,1,0.2),colours = c('#330066','#336699','#66CC66','#FFCC33'))

#气泡热图2--------------------------------复杂修饰
p <- DotPlot(Macrodata, features = marker)
exp <- p$data
library(ggplot2)
p1 <- ggplot(exp,aes(x=features.plot,y=id))+
  geom_point(aes(size=`pct.exp`,
                 color=`avg.exp.scaled`))+
  theme_bw()+coord_flip()+
  theme(panel.grid = element_blank(),
        axis.text.x=element_text(hjust = 1,vjust=0.5))+
  scale_color_gradient(low="lightgrey",high="blue")+
  labs(x=NULL,y=NULL)+guides(size=guide_legend(order=3))

#基因聚类
library(ggtree)
df1<-reshape2::dcast(exp,id~features.plot,value.var = "avg.exp.scaled")
rownames(df1)<-df1[,1] 
df1 <- df1[,-1]
df1 <- t(df1)
head(df1)
p4<-ggtree(hclust(dist(df1)))
p2+geom_tiplab()
#分组聚类
p3 <- ggtree(hclust(dist(t(df1))))+layout_dendrogram()
p3
#合并图形
library(aplot)
p1%>%insert_left(p2)
p1%>%insert_top(p3,height = 0.15)%>%insert_left(p2,width = 0.3)
library(patchwork)

#气泡热图3-------------------------------整合修饰

install.packages("devtools")
devtools::install_github("Simon-Leonard/FlexDotPlot")
library(FlexDotPlot)
library(Seurat)
library(ggplot2)
dp = DotPlot(Macrodata, features = marker) + RotatedAxis()
dot_plot(dp$data[,c(3,4,1,2,5)],
         size_var = "pct.exp", 
         col_var = "avg.exp.scaled",
         size_legend = "Percent Expressed", 
         col_legend = "Average Expression",
         x.lab.pos = "bottom", 
         y.lab.pos = "right",
         display_max_sizes = F, 
         shape.scale=8,
         hclust_method = "ward.D2",
         dend_x_var = c("pct.exp", "avg.exp.scaled"),
         dend_y_var = c("pct.exp", "avg.exp.scaled"),
         text.size = 0.5,
         text.vjust = 0.5,
         size.breaks.number=6,
         color.breaks.number=4,
         x.lab.size.factor = 0.8,
         cols.use = c('#330066','#336699','#66CC66','#FFCC33'),
         y.lab.size.factor = 1)

#气泡热图4-------------------------------整合修饰
my36colors <-c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', '#476D87',
               '#E95Hallmarker9', '#E59CC4', '#AB3282', '#23452F', '#BD956A', '#8Hallmarker49C', '#585658',
               '#9FA3A8', '#E0D4CA', '#5F3D69', '#HallmarkerDEBA', '#58A4C3', '#E4C755', '#F7F398',
               '#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
               '#712820', '#DCC1DD', '#CCE0F5',  '#CCC9E6', '#625D9E', '#68A180', '#3A6963',
               '#968175')
p <- DotPlot(Macrodata, features = marker,
             cols = my36colors, group.by = "celltype", split.by = "orig.ident")+coord_flip()
exp <- p$data
library(forcats)
exp$features.plot <- as.factor(exp$features.plot)
exp$features.plot <- fct_inorder(exp$features.plot)


p2 <- ggplot(exp,aes(x=id,y= features.plot))+
  geom_point(aes(size=`pct.exp`,
                 color=`avg.exp.scaled`))+theme_bw()+
  theme(panel.grid = element_blank(),
        axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5))+
  scale_color_gradientn(values = seq(0,1,0.2),colours = c('#6699CC','#FFFF99','#CC3333'))+
  labs(x=NULL,y=NULL)+guides(size=guide_legend(order=3))+
  geom_vline(xintercept=c(-3,6.5,12.5,18.5,24.5), linetype="dotted",size=1)+
  geom_rect(aes(xmin = 1 - 0.5, xmax = 6 + 0.5, ymin = 3 - 0.5, ymax = 6 + 0.5),
            fill = "transparent", color = "black", size = 0.5)+
  geom_rect(aes(xmin = 7 - 0.5, xmax = 12 + 0.5, ymin = 1 - 0.5, ymax =2 + 0.5),
            fill = "transparent", color = "black", size = 0.5)+
  geom_rect(aes(xmin = 13 - 0.5, xmax = 18 + 0.5, ymin = 9 - 0.5, ymax =6 + 0.5),
            fill = "transparent", color = "black", size = 0.5)+
  geom_rect(aes(xmin = 19 - 0.5, xmax = 24 + 0.5, ymin = 6 - 0.5, ymax =3 + 0.5),
            fill = "transparent", color = "black", size = 0.5)+
  theme(legend.direction = "horizontal", legend.position = "bottom")

library(aplot)
p2%>%
  insert_left(p4,width = 0.3)%>%insert_top(p3,height = 0.3)
