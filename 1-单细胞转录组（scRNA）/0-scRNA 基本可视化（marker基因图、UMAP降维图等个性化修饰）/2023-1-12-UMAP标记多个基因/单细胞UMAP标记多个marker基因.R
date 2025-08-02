setwd("D:/KS项目/公众号文章/单细胞UMAP展示多个基因")
#==============================（一）===================================
#使用Featureplot标记基因
FeaturePlot(human_data, features = c("CD3E", "IL1B"),
            cols = c("lightgrey", "blue", "blue"),
            blend=T,blend.threshold=0)

#三个基因的时候就不行了
FeaturePlot(human_data, features = c("CD3E", "IL1B","CD74"),
            cols = c("lightgrey", "blue", "blue"),
            blend=T,blend.threshold=0)
# Error in FeaturePlot(human_data, features = c("CD3E", "IL1B", "CD74"),  : 
#                        Blending feature plots only works with two features


#===============================（二）=================================
#找到表达这些基因的细胞坐标，添加上去
p1=DimPlot(human_data,group.by = 'celltype',
           cols = c("grey","grey",
                    "grey","grey","grey"),
           pt.size = 1)+NoLegend()

gene1 <- "CD3E"
gene2 <- "CD74"
gene3 <- "IL1B"

pos_gene=human_data@reductions$umap@cell.embeddings
pos_gene1=pos_gene[human_data@assays$RNA@data[gene1,]>0,]
pos_gene2=pos_gene[human_data@assays$RNA@data[gene2,]>0,]
pos_gene3=pos_gene[human_data@assays$RNA@data[gene3,]>0,]


p1+geom_point(data = as.data.frame(pos_gene1),
              aes(x=UMAP_1,y=UMAP_2), 
              shape = 16,size = 0.5, color="blue")+
  geom_point(data = as.data.frame(pos_gene2),
             aes(x=UMAP_1,y=UMAP_2), 
             shape = 16,size = 0.5, color="blue")+
  geom_point(data = as.data.frame(pos_gene3),
             aes(x=UMAP_1,y=UMAP_2), 
             shape = 16,size = 0.5, color="blue")

#但是这样是直接添加了，虽然所有表达基因的细胞都被标记出来了，
#可是没有表达量，没有渐变的效果。下面还是从坐标和表达量两个方面提取，做一下


#===============================（三）=============================

#提取表达数据（scaled）
exp <- human_data@assays$RNA@data
exp <- as.data.frame(exp)#行为基因，列是细胞
#提取UMAP坐标
position=human_data@reductions$umap@cell.embeddings
position <- as.data.frame(position)
position$cell <- rownames(position)

#构建作图数据
gene <- c("CD3E", "IL1B", "CD3D")
data_gene <- position
for (i in 1:length(gene)) {
  gene_exp <- exp[gene[i],]
  gene_exp <- t(gene_exp)
  gene_exp <- as.data.frame(gene_exp)
  gene_exp$cell <- rownames(gene_exp)
  data_gene <- merge(data_gene, gene_exp, by='cell')
}


#ggplot作图
library(ggplot2)
library(scales)
library(ggnewscale)
colnames(data_gene)
rownames(data_gene) <- data_gene$cell
data_gene <- data_gene[, -1]

#我们提取表达这些基因的细胞，如果不这么做，因为很多细胞都是0，作图后面的会覆盖前面的
data_CD3E <- data_gene[, c(1:3)]
data_CD3E <- data_CD3E[which(data_CD3E$CD3E>0),]

data_IL1B <- data_gene[, c(1,2,4)]
data_IL1B <- data_IL1B[which(data_IL1B$IL1B>0),]

data_CD3D <- data_gene[, c(1,2,5)]
data_CD3D <- data_CD3D[which(data_CD3D$CD3D>0),]


ggplot()+
  geom_point(data = data_gene,
             aes(x = UMAP_1, y = UMAP_2),
             size=1, shape=16, color='grey')+
  new_scale("color")+
  geom_point(data=data_CD3E,
             aes(x = UMAP_1, y = UMAP_2, colour = CD3E), shape = 16) +
  scale_colour_gradient(low = "lightgrey", high = "red")+
  new_scale("color")+
  geom_point(data=data_IL1B,
             aes(x = UMAP_1, y = UMAP_2, colour = IL1B), shape = 16) +
  scale_colour_gradient(low = "lightgrey", high = "blue")+
  new_scale("color")+
  geom_point(data=data_CD3D,
             aes(x = UMAP_1, y = UMAP_2, colour = CD3D), 
             shape = 16, alpha=0.5) +
  scale_colour_gradient(low = "lightgrey", high = "darkgreen")



#前面区分颜色是为了看清楚，表达三种基因的细胞都在，后续统一颜色
#修饰下主题
ggplot()+
  geom_point(data = data_gene,
             aes(x = UMAP_1, y = UMAP_2),
             size=1.5, shape=16, color='grey')+
  new_scale("color")+ #添加这个可以在后续连续添加颜色
  geom_point(data=data_CD3E,
             aes(x = UMAP_1, y = UMAP_2, colour = CD3E), shape = 16) +
  scale_colour_gradient(low = "lightgrey", high = "blue")+
  new_scale("color")+
  geom_point(data=data_IL1B,
             aes(x = UMAP_1, y = UMAP_2, colour = IL1B), shape = 16) +
  scale_colour_gradient(low = "lightgrey", high = "blue")+
  new_scale("color")+
  geom_point(data=data_CD3D,
             aes(x = UMAP_1, y = UMAP_2, colour = CD3D), 
             shape = 16, alpha=0.5) +
  scale_colour_gradient(low = "lightgrey", high = "blue")+
  theme_classic()+
  theme(legend.position = 'none',
        axis.text = element_text(color = 'black', size = 12),
        axis.title = element_text(color = 'black', size = 15),
        axis.line = element_line(size = 1),
        axis.ticks = element_line(size=1),
        plot.title = element_text(size=15,hjust=0.5, color = 'black'))+#标题居中对齐
  ggtitle("Cell marker gene \n (CD3E,IL1B,CD3D)")









