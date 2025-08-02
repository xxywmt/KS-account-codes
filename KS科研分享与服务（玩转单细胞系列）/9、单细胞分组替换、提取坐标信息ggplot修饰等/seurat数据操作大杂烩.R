
library(plyr)
library(Seurat)
library(ggplot2)
library(ggstatsplot)
#======================================================================================
#case1:重命名，例如我们要对细胞名进行重命名，或者分组重命名，这样修改添加metadta就非常方便
#这里我们以cluster为例
Idents(human_data) <- 'seurat_clusters'
p1 <- DimPlot(human_data, label = T)
unique(human_data@meta.data$seurat_clusters)
# [1] 5  0  3  4  2  10 7  6 
# Levels: 0 2 3 4 5 6 7 10

human_data@meta.data$newCluster <- mapvalues(human_data@meta.data$seurat_clusters,
                                              from=c(0,2:7,10),
                                              to=c(1:8))

Idents(human_data) <- human_data@meta.data$newCluster
p2 <- DimPlot(human_data, label = T)
p1+p2


#同样的，我们需要对细胞重命名，可是可以操作的
Idents(human_data) <- 'celltype'
p4 <- DimPlot(human_data, label = T)

human_data@meta.data$newcell <- mapvalues(human_data@meta.data$celltype,
                                          from=c("Neutrophil","Macrophage","mDC","T cell","Mast"),
                                          to=c("Neu","MAc","DC","T","M"))
Idents(human_data) <- human_data@meta.data$newcell
p3 <- DimPlot(human_data, label = T)

p4+p3


#还可以按照样本添加分组
unique(human_data$orig.ident)
# [1] "BM1" "BM2" "BM3" "GM1" "GM2" "GM3"
human_data@meta.data$newgroup <- mapvalues(human_data@meta.data$orig.ident,
                                          from=unique(human_data$orig.ident),
                                          to=c("F_BM","F_BM","M_BM","M_GM","M_GM","F_GM"))

p5 <- DimPlot(human_data, group.by = "newgroup")
p6 <- DimPlot(human_data, group.by = "orig.ident")
p5+p6


#======================================================================================
#case2:提取数据进行ggplot修饰(直接将坐标信息与metadat结合，这样就可以进程多种图形修饰了)
coord = Embeddings(object = human_data, reduction = "umap") %>%
  as.data.frame()%>%
  `colnames<-`(c('UMAP1','UMAP2'))#提取降维坐标信息
coord$ID <- rownames(coord)#添加细胞名一列
#把mtetadata与坐标信息结合，这样不论你想修饰什么，可随意使用数据
meta = data.frame(ID = rownames(human_data@meta.data), human_data@meta.data,stringsAsFactors = F)
meta = left_join(meta, coord, by = 'ID') #将metadata与坐标信息结合

#计算细胞群中心点，用于label，这个我们在很多地方提到过
label <- meta %>%
  group_by(newCluster) %>%
  select(UMAP1, UMAP2) %>%
  summarize_all(mean) #计算每种细胞类型中心点坐标，用于标记label

ggplot() + 
  geom_point(data = meta,
             mapping = aes(x = UMAP1, 
                           y = UMAP2, 
                           color = newCluster),
             size = 0.5)+
  geom_text(data = label, aes(x = UMAP1, 
                              y = UMAP2,
                              label=newCluster))


#再例如我们要做不同样本的UMAp图，那么直接将颜色填充换成orig.ident或者group即可。
ggplot() + 
  geom_point(data = meta,
             mapping = aes(x = UMAP1, 
                           y = UMAP2, 
                           color = orig.ident),
             size = 0.5)


#======================================================================================
#case3:细胞比例

cellratio <- prop.table(table(human_data$celltype, human_data$orig.ident), margin = 2)%>%
  as.data.frame()%>%
  `colnames<-`(c('celltype','orig.ident','Freq'))#计算细胞比例

cellratio$group <- c(rep('BM',15), rep("GM",15))#添加分组

cellratio1 <- cellratio%>%
  group_by(celltype, group) %>%
  summarise(avg.freq = mean(Freq),
            sd.freq = sd(Freq),
            se.freq = sd(Freq)/sqrt(n()))#计算平均值，sd用于添加误差线


#这种作图就比较普通了，也就所有celltype放在一起
ggplot(data = cellratio1, mapping = aes(x = celltype, y = avg.freq,
                                             color = group, fill = group)) +
  theme_bw() +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(data = cellratio1,
                aes(ymin=avg.freq-se.freq, ymax=avg.freq+se.freq),#加误差线
                width=0.3,
                size = 0.5,
                color = "black",
                position=position_dodge(0.9)) +
  geom_jitter(data = cellratio,
              mapping = aes(x = celltype, y = Freq),
              color = "black",
              position = position_dodge(width = 0.9),
              size = 1) #加散点




#这里提示一种比较好用的统计分析作图R包ggstatsplot
#非常友好，分析结果清晰直接展示在图上，有兴趣的可以学习下
g <-ggstatsplot::grouped_ggbetweenstats(
    data = cellratio,
    x = group,
    y = Freq,
    grouping.var = celltype,
    xlab = "Group",
    ylab = "Sample fraction",
    p.adjust.method = "fdr", # adjust p-values for multiple tests using this method
    ggtheme = theme_classic(base_size = 20),
    package = "ggsci",
    palette = "default_jco",
    plotgrid.args = list(ncol = 3))
ggsave("cellretaio_figure.pdf", g, width = 650, height = 500, units =  "mm")


#======================================================================================






