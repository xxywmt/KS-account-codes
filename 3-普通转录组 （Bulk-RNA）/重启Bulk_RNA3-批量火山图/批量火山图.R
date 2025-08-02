#===============================================================================
#                          批量火山图
#===============================================================================
#上一步我们通过函数进行了多组的差异比较分析
names(DEGs)
# [1] "Fbrain_vs_Fhom"   "Fbrain_vs_Mbrain" "Fbrain_vs_Mhom"   "Fhom_vs_Mbrain"  
# [5] "Fhom_vs_Mhom"     "Mbrain_vs_Mhom" 

#接下来就是对差异结果的可视化，对选定的组进行可视化。
#假设一次需要展示多个组的差异结果，就需要将火山图跑多次
#且不论多麻烦，光是文件读取和修改中很容易出错。
#这里我们提供一个循环的做法，参照这个循环，感兴趣的小伙伴可以将其封装为函数
#修改好规定的参数和主题，就可以一直使用了。

#因为结果中有些NA值，我们先把这些值去除,这里我们选取4各组进行分析
Fbrain_vs_Fhom <- na.omit(DEGs$Fbrain_vs_Fhom)
Fbrain_vs_Mbrain<- na.omit(DEGs$Fbrain_vs_Mbrain)
Fbrain_vs_Mhom<- na.omit(DEGs$Fbrain_vs_Mhom)
Fhom_vs_Mbrain<- na.omit(DEGs$Fhom_vs_Mbrain)

#开始准备作图，把需要展示的组放在一个list
DEGs_list <- list(Fbrain_vs_Fhom,Fbrain_vs_Mbrain,
                  Fbrain_vs_Mhom,Fhom_vs_Mbrain)
Vlno_list <- list()#用来储存火山图

library(ggplot2)
library(Seurat)

groups <- c("Fbrain_vs_Fhom",
            "Fbrain_vs_Mbrain",
            "Fbrain_vs_Mhom",
            "Fhom_vs_Mbrain")#图的标题，顺序与差异list一致

#一键作图
for (i in 1:4){
  
  data <- DEGs_list[[i]]
  #设置上下调
  data$group = 'ns'
  data$group[which((data$pvalue<=0.05)&(data$log2FoldChange>=1))]='up'
  data$group[which((data$pvalue<=0.05)&(data$log2FoldChange<= -1))]='down'
  #标记的基因我选择上下调各15个
  data$label = ''
  data <- data[order(data$pvalue),]
  up <- head(rownames(data)[which(data$group=="up")], 15)
  down <- head(rownames(data)[which(data$group=="down")], 15)
  top15 <- c(as.character(up), as.character(down))
  data$label[match(top15,rownames(data))] <- top15
  
  #作图
  p <- ggplot(data, aes(x=log2FoldChange, y=-log10(pvalue))) +
    geom_hline(aes(yintercept=1.3), color = "#999999", linetype="dashed", linewidth=1) +
    geom_vline(aes(xintercept=0), color = "#999999", linetype="dashed", linewidth=1) + 
    geom_point()+
    geom_point(data = data[data$pvalue <0.05&(data$log2FoldChange >1),], stroke = 0.5, size=2, shape=16, color="firebrick") + 
    geom_point(data = data[data$pvalue <0.05&(data$log2FoldChange < -1),], stroke = 0.5, size=2, shape=16,color="dodgerblue") + 
    labs(x = "Log2 fold change",y = "-Log10(pvalue)") + 
    theme_classic() + 
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) +
    theme(axis.title =element_text(size = 12),
          axis.text =element_text(size = 12, color = "black"),
          plot.title =element_text(hjust = 0.5, size = 12)) +
    theme(legend.position = "none")+
    geom_text_repel(aes(label= `label`), color="black", size=3, fontface="italic",
                    arrow = arrow(ends="first", length = unit(0.01, "npc")), box.padding = 0.2,
                    point.padding = 0.3, segment.color = 'black', segment.size = 0.3, force = 1, 
                    max.iter = 3e3, max.overlaps = 300)+
    ggtitle(groups[i])
  
  Vlno_list[[i]] <- p
  
}

#组合图片
CombinePlots(Vlno_list, ncol = 2)


