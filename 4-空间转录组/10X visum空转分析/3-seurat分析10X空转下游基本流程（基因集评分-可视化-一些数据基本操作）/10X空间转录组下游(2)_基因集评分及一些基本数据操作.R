
#================================================================================
#                         10X空间转录组下游分析（2）
#================================================================================
library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

#================================================================================
#                           1、基因集评分
#================================================================================
#AddModuleScore这些评分都可以
#评分有这么几个作用：
#第一，基因集是marker基因，可以根据评分看celltype
#第二，通路基因集合评分，可以看看通路活性变化
#第三，自定义基因集，例如与某些信号（如炎症、衰老等相关的基因）相关的变化


#这里我们用的是AddModuleScore，其他的Aucell，Ucell，VISION，ssGESEA等等都可以
#和转录组是一样的


#注意，基因集是list
CASgene <- list(c("Trem2","C4b","Lyz2","Gfap","Cd52","Ctss","C1qc","H2-D1",
                  "Gpr17","Hsph1","Ctsz","Hist3h2a"))

#计算评分
Spatial_integrated <- AddModuleScore(object = Spatial_integrated, 
                               features = CASgene, 
                               name = 'CAS')
#plot==figure9
SpatialFeaturePlot(Spatial_integrated, 
                   features = c("CAS1"), 
                   alpha = c(0.1,1),
                   ncol = 3,
                   min.cutoff = 0,
                   max.cutoff = 1)&
  theme_bw()&
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank())


#小提琴图可视化各个区域不同样本评分变化-figure10
VlnPlot(Spatial_integrated, 'CAS1', 
        group.by = 'orig.ident', split.by = 'regionLevel') + facet_grid(~split)+
  scale_fill_manual(values = cols)



#================================================================================
#           2、marker基因作图（一些和scRNA一样的常规操作）
#================================================================================
#特征（marker）基因可视化
#-----plot marker genes average expression heatmap
#figure11
library(dplyr)
library(data.table)

#marker genes
Idents(Spatial_integrated) <- "clusterLevel"
sp_markers <- FindAllMarkers(object = Spatial_integrated, only.pos = TRUE, min.pct = 0.25, 
                          thresh.use = 0.25, verbose = T, assay = 'SCT')

#挑选每个cluster top3.
'%!in%' <- function(x,y) {!('%in%'(x,y))}
sp_markers_top_3 <- sp_markers %>% 
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC>0 & p_val_adj<0.05 & gene %!in% grep('^Rpl|^Rps|^Mt-', sp_markers$gene, value=T)) %>%
  top_n(n=3, wt=avg_log2FC)

#求每个cluster的平均值进行展示
sp_markers_top_3_avg <- AverageExpression(Spatial_integrated, assays='SCT', return.seurat=T)
cols= c("#EDB931","#eb6841","#cc2a36","#00a0b0","#7A989A", "#849271", "#CF9546", "#C67052", "#C1AE8D",
        "#3F6F76", "#C65840", "#62496F", "#69B7CE","#91323A", "#3A4960", "#6D7345", "#D7C969",
        "#C1395E", "#AEC17B", "#E07B42", "#89A7C2", "#F0CA50","#a53e1f", "#457277", "#8f657d", "#8dcee2",
        "#E69253", "#EDB931", "#E4502E", "#4378A0", "#272A2A","#3F6148", "#A4804C", "#4B5F80", "#DBD3A4")

DoHeatmap(sp_markers_top_3_avg, 
          features=sp_markers_top_3$gene, 
          size=3, 
          angle=90,
          group.bar.height=0.01, 
          group.colors=cols, 
          disp.min = -2, 
          disp.max = 2, 
          draw.lines=F) + 
  scale_fill_gradientn(colours = rev(brewer.pal(10, 'RdBu')))+
  theme(text = element_text(size = 8, color='black'))


#================================================================================
#                           3、一些数据基本操作
#================================================================================
#提取组织spot坐标（如果你想自己作图的话）

#可以使用GetTissueCoordinates函数,我这里是合并数据，所以需要用到image参数
#提取哪个splice，image填写对应的名称即可
#得到的其实是一个坐标信息
Mid1_coordinates <- GetTissueCoordinates(object = Spatial_integrated,image = 'Mid1')
plot(Mid1_coordinates$imagerow, Mid1_coordinates$imagecol)

#需要添加注释信息，那么就需要从metadata提取
spatial_meta <- Spatial_integrated@meta.data
Mid1_meta <- spatial_meta[rownames(Mid1_coordinates),]

#这里我只添加celltype注释进行演示，其他各种信息都可添加
Mid1_coordinates$celltype <- Mid1_meta$clusterLevel


#然后就可以用ggplot作图了
library(ggplot2)
ggplot(Mid1_coordinates, aes(imagerow,imagecol))+
  geom_point(aes(color=celltype))





