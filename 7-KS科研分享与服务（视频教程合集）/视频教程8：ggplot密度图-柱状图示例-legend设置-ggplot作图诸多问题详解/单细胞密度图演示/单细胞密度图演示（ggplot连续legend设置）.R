setwd('D:\\KS项目\\公众号文章\\单细胞密度图')

library(Seurat)
library(ggplot2)
library(dplyr)
library(ggpointdensity) 


#提取坐标数据，用于ggplot作图
data <- cbind(Embeddings(object=sce_cca[['umap']]),
              FetchData(sce_cca,c("celltype","orig.ident")))

#plot
ggplot(data = data, mapping = aes(x = umap_1,y = umap_2)) + 
  geom_pointdensity(adjust=6) + #密度图
  geom_density_2d(bins = 5, colour="black")+#增加等高线
  facet_wrap(~orig.ident, scales = 'free_y')+#分面图
  # scale_color_gradientn(colours = c('#5749a0', '#0f7ab0', '#00bbb1',
  #                                   '#bef0b0', '#fdf4af', '#f9b64b',
  #                                   '#ec840e', '#ca443d', '#a51a49'))+
  theme_bw()+#主题设置
  theme(
    # plot.title = element_text(size=12, face="bold.italic", hjust = 0),
    axis.text=element_blank(),
    axis.ticks = element_blank(),
    axis.title=element_blank(),
    legend.text = element_text(size =10),
    aspect.ratio=1,
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    strip.text.x = element_text(size=12, color = "black",
                                vjust = 0.5,margin = margin(b = 3,t=3)), #分面文字设置
    strip.background = element_blank(),#分面背景
    plot.margin=unit(c(1, 1, 1, 1),'cm'),#图形边缘
    legend.margin = margin(-0.2,-0.2,0,0,'cm'),#legend边缘
    legend.key.height = unit(1,'cm'),#lehend高度
    legend.key.width = unit(0.4,'cm'))+#legend宽度
  scale_color_gradientn(colours = c('#5749a0', '#0f7ab0', '#00bbb1',
                                    '#bef0b0', '#fdf4af', '#f9b64b',
                                    '#ec840e', '#ca443d', '#a51a49'), #连续形legend颜色设置
                        guide = guide_colorbar(frame.colour = "black", #legend边框
                                               ticks.colour = NA),#legend刻度
                        name = "Density",#legend标题
                        labels = c('low',"high"),#legnd 标签
                        breaks = c(100,700)) #标签对应得位置




#--------------------------------------------------------------------


# exp <- VlnPlot(sce_cca, features = "Ttn", group.by = 'orig.ident')
# exp <- exp[[1]]$data
# 
# exp$x <- ifelse(exp$ident=="WT",0,1)
# 
# 
# library(ggbeeswarm)
# library(viridis)
# 
# ggplot(data = exp, mapping = aes(x = x,y = Ttn)) + 
#   geom_pointdensity(position = position_beeswarm())+
#   scale_color_viridis()+
#   theme_classic()+
#   labs(x=" ",
#        y=expression('Col11a1'))+ 
#   theme(axis.title.y = element_text(colour = 'black',size = 16),
#         axis.text = element_text(colour = 'black',size = 14),
#         axis.line = element_line(size = 1),
#         legend.title = element_text(size = 14),
#         legend.text = element_text(size = 14))


#--------------------------------------------------------------------

library(ggplot2)

p = FeaturePlot(sce_cca, features = c("Pparg","Pax7", "Pdgfra","Ttn"))

# df1 <- p[[1]]$data
# df2 <- p[[2]]$data
# df3 <- p[[3]]$data
# df4 <- p[[4]]$data

plotlist <- list()
gene_plot <- c("Pparg", "Myh11", "Mrc1", "Ttn")

for (i in 1:4) {
  
  df <-  p[[i]]$data
  colnames(df)[4] <- "gene"
  
  
  pp = ggplot(data = df, mapping = aes(x = umap_1,y = umap_2)) + 
    geom_point(aes(color=gene), size=0.8)+
    theme_bw()+#主题设置
    theme(
      plot.title = element_text(size=12, face="bold.italic", hjust = 0),
      axis.text=element_blank(),
      axis.ticks = element_blank(),
      axis.title=element_blank(),
      aspect.ratio=1,
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      # plot.margin=unit(c(1, 1, 1, 1),'cm'),#图形边缘
      legend.text = element_text(size =10),
      legend.margin = margin(-0.2,-0.2,0,-0.3,'cm'),#legend边缘
      legend.key.height = unit(1,'cm'),#lehend高度
      legend.key.width = unit(0.2,'cm'))+#legend宽度
    scale_color_gradientn(colours = c('#5749a0', '#0f7ab0', '#00bbb1',
                                      '#bef0b0', '#fdf4af', '#f9b64b',
                                      '#ec840e', '#ca443d', '#a51a49'), #连续形legend颜色设置
                         guide = guide_colorbar(frame.colour = "black", #legend边框
                                                ticks.colour = NA),#legend刻度
                          name = NULL,#legend标题
                          labels = c('low',"high"),#legnd 标签
                          breaks = c(0,max(df$gene)))+ #标签对应得位置
    ggtitle(gene_plot[i])
  
  
  
  plotlist[[i]] <- pp
  
}


library(cowplot)
plot_grid(plotlist[[1]],plotlist[[2]],plotlist[[3]],
          plotlist[[4]],ncol=2)#ncol=2表示图片排为几列







###演示3 等高线密度图--marker基因表达量

# df1 <- p[[4]]$data
# 
# 
# ggplot(data = df, mapping = aes(x = umap_1,y = umap_2)) + 
#   geom_pointdensity(aes(color=gene), size=0.8)+
#   theme_bw()+#主题设置
#   theme(
#     plot.title = element_text(size=12, face="bold.italic", hjust = 0),
#     axis.text=element_blank(),
#     axis.ticks = element_blank(),
#     axis.title=element_blank(),
#     aspect.ratio=1,
#     panel.grid.major = element_blank(),
#     panel.grid.minor = element_blank(),
#     # plot.margin=unit(c(1, 1, 1, 1),'cm'),#图形边缘
#     legend.text = element_text(size =10),
#     legend.margin = margin(-0.2,-0.2,0,-0.3,'cm'),#legend边缘
#     legend.key.height = unit(1,'cm'),#lehend高度
#     legend.key.width = unit(0.2,'cm'))+#legend宽度
#   scale_color_gradientn(colours = c('#5749a0', '#0f7ab0', '#00bbb1',
#                                              '#bef0b0', '#fdf4af', '#f9b64b',
#                                              '#ec840e', '#ca443d', '#a51a49'), #连续形legend颜色设置
#                                              guide = guide_colorbar(frame.colour = "black", #legend边框
#                                                                     ticks.colour = NA),#legend刻度
#                         name = NULL,#legend标题
#                         labels = c('low',"high"),#legnd 标签
#                         breaks = c(0,max(df$gene)))+ #标签对应得位置
#   ggtitle(gene_plot[i])












