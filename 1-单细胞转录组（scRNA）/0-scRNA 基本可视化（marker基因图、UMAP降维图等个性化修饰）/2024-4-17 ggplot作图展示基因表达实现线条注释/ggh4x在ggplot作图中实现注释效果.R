
setwd("/home/ks_ts/data_analysis/ggh4x/")
#----------------安装加载包
library(Seurat)
# devtools::install_github("teunbrand/ggh4x")
library(ggh4x)
library(ggplot2)
library(dplyr)

# DimPlot(sce_cca, label = T)

#-------------用seurat的DotPlot作图，获取作图数据

# df <- sce_cca@reductions$umap@cell.embeddings%>% 
#   as.data.frame() %>%
#   cbind(clusters = sce_cca@meta.data$seurat_clusters)%>%
#   cbind(celltype = sce_cca@meta.data$celltype)
markers <- c("Pparg", "Myh11", "Mrc1", "Flt1", "Col11a1", "Mymk", "Pax7", "Pdgfra","Ttn","Sox2")
p = DotPlot(sce_cca, features = markers)
dat <- p$data#提取气泡图数据，用于ggplot2作图


#获取cluster注释
anno <- distinct(df, sce_cca$seurat_clusters,sce_cca$celltype)
colnames(anno) <- c("id","celltype")

#将注释与dat对应
df <- left_join(dat, anno, by = "id")

#根据注释结果，讲cluster排序
cluster.order <- c(2,4,5,6,8,15,16,18,0,1,3,22,11,12,9,7,10,21,14,13,17,19,20)
dat$id <- factor(dat$id, levels= cluster.order)
colnames(dat)
# [1] "avg.exp"        "pct.exp"        "features.plot"  "id"            
# [5] "avg.exp.scaled"


#正常的气泡图
#[plot]
ggplot(dat, aes(features.plot, id,size=pct.exp, fill=avg.exp.scaled)) + 
  geom_point(shape = 21, colour="black", stroke=0.5) +#气泡
  guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill=NA))) + #legend
  theme(
    panel.background = element_blank(),
    panel.border = element_rect(fill = NA),
    panel.grid.major.x = element_line(color = "grey80"),
    panel.grid.major.y = element_line(color = "grey80"),
    axis.title = element_blank(),
    axis.text.y = element_text(color='black',size=12),
    axis.text.x = element_text(color='black',size=12, angle = 90, hjust = 1, vjust = 0.5))+
  scale_fill_gradientn(colours = c('#5749a0', '#0f7ab0', '#00bbb1',
                                    '#bef0b0', '#fdf4af', '#f9b64b',
                                    '#ec840e', '#ca443d', '#a51a49'))#连续密度颜色设置



#plot2 结合celltype与cluster
p = ggplot(df, aes(features.plot, 
                   interaction(id, celltype),
                   size=pct.exp, 
                   fill=avg.exp.scaled)) + #要想实现线条注释，就要将注释结果联合起来，使用interaction
  geom_point(shape = 21, colour="black", stroke=0.5) +
  theme(
    panel.background = element_blank(),
    panel.border = element_rect(fill = NA),
    panel.grid.major.x = element_line(color = "grey80"),
    panel.grid.major.y = element_line(color = "grey80"),
    axis.title = element_blank(),
    axis.text.y = element_text(color='black',size=12),
    axis.text.x = element_text(color='black',size=12, angle = 90, hjust = 1, vjust = 0.5))+
  scale_fill_gradientn(colours = c('#5749a0', '#0f7ab0', '#00bbb1',
                                   '#bef0b0', '#fdf4af', '#f9b64b',
                                   '#ec840e', '#ca443d', '#a51a49'))+
  guides(y = "axis_nested")




#添加注释\把celltype颜色标记，与UMAP对应一致即可
p+theme(ggh4x.axis.nesttext.y = element_text(colour = c('#E58606', '#5D69B1', '#52BCA3', '#99C945', '#CC61B0', '#24796C', '#DAA51B',
                                                        '#2F8AC4', '#764E9F', '#ED645A', '#CC3A8E')),
        ggh4x.axis.nestline.y = element_line(size=2))


#当然，我们也可以直接标注线条,与UMAP对应一致即可
p+theme(ggh4x.axis.nestline.y = element_line(size=1,
                                             colour = c('#E58606', '#5D69B1', '#52BCA3', '#99C945', '#CC61B0', '#24796C', '#DAA51B',
                                                        '#2F8AC4', '#764E9F', '#ED645A', '#CC3A8E')))
















