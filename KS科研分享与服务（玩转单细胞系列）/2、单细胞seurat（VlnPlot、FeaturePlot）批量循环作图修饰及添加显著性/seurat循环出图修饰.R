library(Seurat)
library(ggplot2)
setwd("D:/KS项目/公众号文章/seurat循环作图")
genes <- c("S100a8","Zfhx3","Numb","Ltf",
           "S100a9","Trps1", "Cd52","Anxa1",
           "Neat1","Ly6g", "Tnf","Il1b")


VlnPlot(mouse_data, 
        cols = c("limegreen", "navy"),#修改颜色
        pt.size = 0,
        group.by = "sex",
        features = genes, 
        ncol = 4, 
        log = FALSE)+theme(axis.title.x = element_blank(),
                           panel.border = element_rect(fill=NA,color="black"),
                           axis.title.y = element_text(color = 'black', size = 12))#主题修饰


#================================================================
plots_violins <- VlnPlot(mouse_data, 
                         cols = c("limegreen", "navy"),
                         pt.size = 0,
                         group.by = "sex",
                         features = genes, 
                         ncol = 4, 
                         log = FALSE,
                         combine = FALSE)#设置combine参数为F，单独做图，后续循环添加

#等于是先将每个单独的图储存在list，最后一个一个修饰
for(i in 1:length(plots_violins)) {
  plots_violins[[i]] <- plots_violins[[i]] + theme(axis.title.x = element_blank(),
                                                    panel.border = element_rect(fill=NA,color="black"),
                                                    axis.title.y = element_text(color = 'black', size = 12),
                                                   legend.position = 'none')
}

CombinePlots(plots_violins)#CombinePlots组合图形




#进行别的修饰，添加box

for(i in 1:length(plots_violins)) {
  plots_violins[[i]] <- plots_violins[[i]] + geom_boxplot(width=0.1, fill="white", outlier.shape = NA) + theme(legend.position = 'none')
}

CombinePlots(plots_violins)


#================================================================
#以上的方法也同样适用于 FeaturePlot函数


#================================================================
#直接添加显著性不咋行，我们用ggplot作图添加一样的
plist <- list()
for(i in 1:length(plots_violins)) {
  data  <- plots_violins[[i]]$data
  colnames(data) <- c('gene', 'ident')
  p <- ggplot(data, aes(ident, gene, fill=ident))+
    geom_violin()+theme(axis.title.x = element_blank(),
                        panel.border = element_rect(fill=NA,color="black"),
                        axis.title.y = element_text(color = 'black', size = 12),
                        legend.position = 'none',
                        panel.grid.major = element_blank(),
                        panel.grid.minor = element_blank(),
                        panel.background = element_blank())+
    scale_fill_manual(values = c("limegreen", "navy"))+
    labs(y='Expression')+
    stat_compare_means(comparisons = my_comparisons)
  plist[[i]] <- p
}

CombinePlots(plist, ncol = 4)

