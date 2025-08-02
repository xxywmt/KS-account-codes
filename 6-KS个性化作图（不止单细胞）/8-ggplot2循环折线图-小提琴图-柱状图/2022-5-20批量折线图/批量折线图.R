setwd("F:/生物信息学/批量折线图")
lc <- read.csv("批量折线图.csv", header=T, row.names=1)
lc$group <- as.factor(lc$group)
library(reshape2)
lc_plot <- melt(lc)

CCL2 <- subset(lc_plot, variable=='CCL2')

library(forcats)
CCL2$group <- as.factor(CCL2$group)
CCL2$group <- fct_inorder(CCL2$group)


CCL2$group <- as.numeric(CCL2$group)


ggplot(CCL2,aes(x = group,y =value))+
  stat_summary(fun.data = "mean_se",geom = "errorbar",width=0.1,cex=1)+
  stat_summary(geom = 'point',fun='mean',aes(fill=as.factor(group)),
               size=4,pch=21)+
  stat_summary(fun="mean",geom="line", cex=1)+
  scale_fill_manual(values = c("#3C5488B2","#00A087B2", 
                               "#F39B7FB2","#91D1C2B2", 
                               "#8491B4B2", "#DC0000B2", 
                               "#7E6148B2","darkolivegreen1", 
                               "lightskyblue", "darkgreen"))+
  theme_bw()+
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black",size = 1),
        axis.text.x=element_text(vjust=1, hjust = 1, size = 10, color = "black"),
        axis.text.y = element_text(size = 10, color = "black"),
        legend.position="none",
        plot.title = element_text(size=12,hjust =0.1))+
  scale_x_continuous(breaks = 1:10,
                     labels = unique(CCL2$group))+
  labs(x = "", y="")+
  ggtitle("CCL2")




################################################################

setwd("F:/生物信息学/批量折线图")
lc <- read.csv("批量折线图.csv", header=T, row.names=1)
lc$group <- as.factor(lc$group)
library(reshape2)


gene <- c("CCL2","CCL4","CD8","CD4" )
gene <- as.vector(gene)


plist<-list()
for (i in 1:length(gene)){
  
  exp <- lc[,c(gene[i],'group')]
  lc_plot <- melt(exp)
  lc_plot$group <- as.numeric(lc_plot$group)
  
  p1 <- ggplot(lc_plot,aes(x = group,y =value))+
    stat_summary(fun.data = "mean_se",geom = "errorbar",width=0.1,cex=1)+
    stat_summary(geom = 'point',fun='mean',aes(fill=as.factor(group)),
                 size=4,pch=21)+
    stat_summary(fun="mean",geom="line", cex=1)+
    scale_fill_manual(values = c("#3C5488B2","#00A087B2", 
                                 "#F39B7FB2","#91D1C2B2", 
                                 "#8491B4B2", "#DC0000B2", 
                                 "#7E6148B2","darkolivegreen1", 
                                 "lightskyblue", "darkgreen"))+
    theme_bw()+
    theme(panel.grid.major=element_blank(),
          panel.grid.minor=element_blank(),
          panel.border = element_blank(),
          axis.line = element_line(colour = "black",size = 1),
          axis.text.x=element_text(vjust=1, hjust = 1, size = 10, color = "black"),
          axis.text.y = element_text(size = 10, color = "black"),
          legend.position="none",
          plot.title = element_text(size=12,hjust =0.1))+
    scale_x_continuous(breaks = 1:10,
                       labels = unique(CCL2$group))+
    labs(x = "", y="")+
    ggtitle(gene[i])
  
  
  plist[[i]]<- p1
}


library(cowplot)
plot_grid(plist[[1]],plist[[2]],plist[[3]],
          plist[[4]],ncol=2)



