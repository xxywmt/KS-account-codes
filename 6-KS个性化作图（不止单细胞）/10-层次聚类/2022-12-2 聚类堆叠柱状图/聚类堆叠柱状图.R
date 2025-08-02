#对metadata数据进行组重命名
mouse_data@meta.data[mouse_data@meta.data == '10X_ntph_F'] = 'Female'
mouse_data@meta.data[mouse_data@meta.data == '10X_ntph_M'] = 'Male'
table(mouse_data$orig.ident)

#细胞比例
table(Idents(mouse_data), mouse_data$orig.ident)
Cellratio <- prop.table(table(mouse_data$orig.ident, Idents(mouse_data)), margin = 2)
Cellratio <- as.data.frame(Cellratio)
write.csv(Cellratio, file = "Cellratio.csv")
#--------------------------------------------------------------------------------------


col_cluster <- setNames(c("#AEC7E8","#FFBB78","#9467BD","#7200DA",
                          "#17BECF","#FF7F0E","#C49C94","#2CA02C"),
                        c('PMN(0)','PMN(1)',"PMN(2)","PMN(3)",
                          "PMN(4)","PMN(5)","PMN(6)","PMN(7)"))#设置细胞对应颜色

#--------------------------------------------------------------------------------------
#转化为宽数据
library(tidyr)
wide_ratio <- spread(Cellratio, Var2,Freq)
rownames(wide_ratio) <- wide_ratio[,1]
wide_ratio <- wide_ratio[,-1]

#计算距离并进行聚类
library(ggtree)
dis_bray <- vegan::vegdist(t(wide_ratio), method = 'bray')#计算样本之间的聚类
tree <- hclust(dis_bray, method = 'average')#使用hclust进行聚类
tree

#绘制聚类图
p <- ggtree(tree) +  #聚类树
  geom_tippoint(size = 2, color=col_cluster) +  #不要节点的时候设置为0， color设置颜色，这里不同的组使用不同的颜色
  xlim_tree(0.1)+#树的长度
  geom_tiplab(hjust = -0.5, color=col_cluster)#设置树端文字和颜色

#--------------------------------------------------------------------------------------
#设置聚类树的分组
cluster_tree<-list(cluster1=c("PMN(2)","PMN(3)","PMN(5)"),
                cluster2=c("PMN(4)","PMN(7)"),
                cluster3=c("PMN(1)","PMN(0)","PMN(6)"))#根据上面的聚类结果设置分组，存储为list
library(treeio)
tree1 <- as.phylo(tree)#将hclust组的tree对象转化为phylo
tree2<-groupOTU(tree1,cluster_tree)#将分组添加到tree

p1 <- ggtree(tree2, #聚类树
             aes(color=group), #分组颜色
             size=1.5) +  #树枝大小
  geom_tippoint(aes(shape=group), size = 3, #节点形状和大小
                color=col_cluster,#节点颜色
                show.legend = FALSE) + 
  xlim_tree(0.08)+#树的长度
  geom_tiplab(hjust = -0.5, color='black', size=4)+#文字大小，位置
  guides(color ="none")+#不要legend
  theme_tree2()+#加上刻度
  scale_color_manual(values = c('black', "orange",'#CC3333', 'red'))#分组颜色设置

#--------------------------------------------------------------------------------------
#用来做聚类的宽数据转为长数据作图
wide_ratio$orig.ident <- factor(rownames(wide_ratio), levels = rev(rownames(wide_ratio)))
long_ratio <- reshape2::melt(wide_ratio, id = 'orig.ident')
long_ratio <- long_ratio[c(2, 3, 1)]#必须将样本名放在第一列


library(ggplot2)
p2 <- p1+geom_facet(panel = ' ', #分面不设置标题
                    data = long_ratio, 
                    geom = geom_bar, 
                    mapping = aes(x = 100 * value,#转化为百分制，不转化也可以
                                  fill = orig.ident),#填充为分组
                    color = 'black',
                    orientation = 'y', #y对齐
                    width = 0.8, #柱子宽度
                    stat = 'identity') +
  scale_fill_manual(values = c('#df237b','#11926a'))+#填充颜色设置
  theme(strip.background = element_rect(color = "white", fill = "white"),
        panel.grid = element_blank(),
        strip.text = element_blank())+ #分面图不设置标题，去除边框和灰色底纹
  guides(fill=guide_legend(title = "sex"))#修改分组legend标题


p2





