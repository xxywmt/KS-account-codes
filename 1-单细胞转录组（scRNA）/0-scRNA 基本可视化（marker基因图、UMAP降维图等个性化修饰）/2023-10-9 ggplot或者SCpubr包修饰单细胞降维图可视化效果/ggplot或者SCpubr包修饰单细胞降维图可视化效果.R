setwd("D:/KS项目/公众号文章/单细胞降维图边框修饰scpubr包")
library(Seurat)
library(ggplot2)

#=================================================================================

# ----------------------------------1、ggplot叠加图层实现效果---------------------

#=================================================================================

#提取降维数据
reduc.df <- as.data.frame(Embeddings(sce@reductions$tsne))#降维坐标
metadata <- as.data.frame(sce@meta.data)#metadata
reduc.df[,"cluster"] <- metadata[,"seurat_clusters", drop=T]
colnames(reduc.df)
# [1] "tSNE_1"   "tSNE_2"   "cluster"


#作图---降维聚类
#seurat
cluster_col <- c("#7DD06F", "#844081", "#688EC1", "#C17E73", "#484125",
                 "#6CD3A7", "#597873", "#7B6FD0", "#CF4A31", "#D0CD47",
                 "#722A2D", "#CBC594", "#D19EC4", "#5A7E36", "#D4477D",
                 "#403552", "#76D73C", "#96CED5", "#CE54D1", "#C48736",
                 "#FFB300", "#803E75", "#FF6800", "#A6BDD7", "#C10020",
                 "#FF7A5C", "#53377A", "#FF8E00", "#B32851", "#F4C800",
                 "#CEA262", "#817066", "#007D34", "#F6768E", "#00538A")


p1 = DimPlot(sce, pt.size = 2, cols = cluster_col, raster = F)+NoLegend()+NoAxes()+
  ggtitle("Seurat_plot")
p1

#ggplot
p2 = ggplot(reduc.df, aes(x=tSNE_1, y=tSNE_2))+
  ggrastr::rasterise(geom_point(size=1, color="black"), dpi = 200)+
  ggrastr::rasterise(geom_point(size=0.8, aes(color=cluster)), dpi = 200) + 
  theme_classic()+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text = element_blank(),
        axis.line = element_blank(),
        axis.title = element_blank(),
        axis.ticks = element_blank(),
        legend.position = "none")+
  scale_color_manual(values = cluster_col)+
  ggtitle("ggplot2_layer")


p1+p2


#作图---gene expression

#seurat
whitePurple = c('#e0ecf4','#bfd3e6','#9ebcda','#8c96c6',
                '#8c6bb1','#88419d','#810f7c','#4d004b')
p3 <- FeaturePlot(sce, features = "EPCAM", cols = whitePurple, pt.size = 1)+
  NoAxes()

#ggplot
#提取基因表达数据
exp_data <- p3[[1]]$data
colnames(exp_data)[4] <- "EPCAM"
colnames(exp_data)
# [1] "tSNE_1" "tSNE_2" "ident"  "EPCAM" 

p4 = ggplot(exp_data, aes(x=tSNE_1, y=tSNE_2))+
  ggrastr::rasterise(geom_point(size=1.2, color="black"), dpi = 200)+
  ggrastr::rasterise(geom_point(size=1, aes(color=EPCAM)), dpi = 200) + 
  theme_classic()+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text = element_blank(),
        axis.line = element_blank(),
        axis.title = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5, size = 15, face = "bold"))+
  scale_color_gradientn(colours = whitePurple)+
  ggtitle("EPCAM")

p3|p4


#=================================================================================

# ----------------------------------2、SCpubr包实现效果---------------------

#=================================================================================
#用R包就方便很多了
#安装包
install.packages("SCpubr")
library(SCpubr)

#降维聚类图
#这里需要注意以下颜色的设置，他提供的颜色必须是一个named color vetor

color_plot <- cluster_col[1:24]
names(color_plot) <- unique(Idents(sce))

p5 = do_DimPlot(sce,legend.position = "none", colors.use = color_plot)


#gene expession

#颜色使用scale_color_gradientn替换默认颜色
p6 = do_FeaturePlot(sce, features = "EPCAM")+
  scale_color_gradientn(colours = whitePurple)


#=================================================================================

# ----------------------------------3、基因表达密度图--------------------

#=================================================================================
#还可以展示密度图


whiteBlue = c('#ece7f2','#d0d1e6','#a6bddb','#74a9cf',
                       '#3690c0','#0570b0','#045a8d','#023858')
                       
###使用Nebulosa包
library(Nebulosa)
library(cowplot)
p7 = plot_density(sce, features = "EPCAM") +
  xlab("") + ylab("") + ggtitle("EPCAM") +
  theme_cowplot() +
  theme(axis.line = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        legend.title = element_blank(),
        plot.margin = unit(c(0, 0, 0, 0), "cm"))+
  scale_color_gradientn(colours = whiteBlue)



p8 = do_NebulosaPlot(sce, features = "EPCAM")+
  scale_color_gradientn(colours = whiteBlue)

p7|p8



