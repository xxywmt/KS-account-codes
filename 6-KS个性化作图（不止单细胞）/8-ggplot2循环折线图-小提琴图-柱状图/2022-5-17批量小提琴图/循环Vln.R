

setwd("E:/生物信息学")
Exp <- read.csv("Exp.csv",header=T,row.names=1)#读入源文件
Exp <- log2(Exp+1) #因为是FPKM数据，标准化一下


#加载样本信息
info <- read.csv("info.csv",header=T)
Exp_plot<- Exp[info$Sample,]
Exp_plot$group=info$Type
Exp_plot$group <- factor(Exp_plot$group,levels=c("Asymptomatic","Mild","Severe","Critical"))

library(reshape2)
Exp_plot <- melt(Exp_plot)#转化为长数据


#好看的一组颜色
color=c( "#3C5488B2","#00A087B2", 
         "#F39B7FB2","#91D1C2B2", 
         "#8491B4B2", "#DC0000B2", 
         "#7E6148B2","yellow", 
         "darkolivegreen1", "lightskyblue", 
         "darkgreen", "deeppink", "khaki2", 
         "firebrick", "brown1", "darkorange1", 
         "cyan1", "royalblue4", "darksalmon", 
         "darkgoldenrod1", "darkseagreen", "darkorchid")



#====================================================================================
#====================================================================================

###########   method1-----------------------------------------

CXCL8 <- subset(Exp_plot, variable=="CXCL8")#提取CXCL8的数据

aver_CXCL8 <- aggregate(.~group, data = CXCL8, FUN = mean)#计算平均值
average_data <- t(apply(aver_CXCL8[,2:ncol(aver_CXCL8)], 2, function(x) as.numeric(x)))
colnames(average_data) <- aver_CXCL8[,1]
average_data <- as.data.frame(average_data)
average_data <- average_data[-1,]


ggplot(data=CXCL8, aes(x=group, y=value))+
  geom_violin(aes(fill=group), size=1)+#小提琴图
  geom_boxplot(width=0.1)+#箱线图
  geom_point(data=CXCL8,aes(x=group, y=value),size=1)+#点图
  scale_fill_manual(values = c( "#3C5488B2","#00A087B2", 
                                "#F39B7FB2","#91D1C2B2"))+#修改填充颜色
  theme(axis.text.x = element_blank())+labs(x="",y='')+#修改坐标标题
  theme_bw()+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text =element_text(size = 12, color = "black"),
        legend.position="none")+
  geom_segment(aes(x=1,y=as.numeric(average_data$Asymptomatic),xend=2,yend=as.numeric(average_data$Mild)),size=1, color='black')+
  geom_segment(aes(x=2,y=as.numeric(average_data$Mild),xend=3,yend=as.numeric(average_data$Severe)),size=1, color='black')+
  geom_segment(aes(x=3,y=as.numeric(average_data$Severe),xend=4,yend=as.numeric(average_data$Critical)),size=1, color='black')


##########-------method1  循环


setwd("E:/生物信息学")
Exp <- read.csv("Exp.csv",header=T,row.names=1)#读入源文件
Exp <- log2(Exp+1) #因为是FPKM数据，标准化一下


#加载样本信息
info <- read.csv("info.csv",header=T)
Exp_plot<- Exp[info$Sample,]
Exp_plot$group=info$Type
Exp_plot$group <- factor(Exp_plot$group,levels=c("Asymptomatic","Mild","Severe","Critical"))

library(reshape2)
#Exp_plot <- melt(Exp_plot)
gene <- c("CXCL8","CXCR1","CXCR2","IL1R2","IL1R1","TLR4","TLR6","MMP8")
gene <- as.vector(gene)


#计算平均值
aver_list <- list()
for (i in 1:length(gene)) {
  exp <- reshape2::melt(Exp_plot[, c(gene[i], "group")])
  aver_exp_plot <- aggregate(.~group, data = exp, FUN = mean)
  average_data <- t(apply(aver_exp_plot[,2:ncol(aver_exp_plot)], 2, function(x) as.numeric(x)))
  colnames(average_data) <- aver_exp_plot[,1]
  average_data <- as.data.frame(average_data)
  average_data <- average_data[-1,]
  
  aver_list[[i]] <- average_data
}




plist<-list()#创建一个空列表，用来存储循环的产出
for (i in 1:length(gene)){
  
  exp <- reshape2::melt(Exp_plot[, c(gene[i], "group")])
  
  plot_vi <- ggplot(data = exp, aes(x=group, y=value))+
    geom_violin(aes(fill = group), size=1)+
    geom_boxplot(width=0.1)+
    geom_point(data = exp,aes(x=group, y=value),size=1)+
    scale_fill_manual(values = c( "#3C5488B2","#00A087B2", 
                                  "#F39B7FB2","#91D1C2B2"))+
    theme(axis.text.x = element_blank())+labs(x="",y='',)+
    theme_bw()+
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.text.x=element_blank(),
          axis.text =element_text(size = 12, color = "black"),
          legend.position="none",
          plot.title = element_text(hjust = 0.5,size=12,face="italic"))+
    ggtitle(gene[i])
  plist[[i]]<- plot_vi
}






p3 <- plist[[3]] +
    geom_segment(aes(x=1,y=as.numeric(aver_list[[3]]$Asymptomatic),xend=2,yend=as.numeric(aver_list[[3]]$Mild)),size=1, color='black')+
    geom_segment(aes(x=2,y=as.numeric(aver_list[[3]]$Mild),xend=3,yend=as.numeric(aver_list[[3]]$Severe)),size=1, color='black')+
    geom_segment(aes(x=3,y=as.numeric(aver_list[[3]]$Severe),xend=4,yend=as.numeric(aver_list[[3]]$Critical)),size=1, color='black')



###################################
for (i in 1:8) {
  p <- plist[[i]]+
    geom_segment(aes(x=1,y=as.numeric(aver_list[[i]]$Asymptomatic),xend=2,yend=as.numeric(aver_list[[i]]$Mild)),size=1, color='black')+
    geom_segment(aes(x=2,y=as.numeric(aver_list[[i]]$Mild),xend=3,yend=as.numeric(aver_list[[i]]$Severe)),size=1, color='black')+
    geom_segment(aes(x=3,y=as.numeric(aver_list[[i]]$Severe),xend=4,yend=as.numeric(aver_list[[i]]$Critical)),size=1, color='black')
  
  print(p)
}
################################







#====================================================================================
#====================================================================================
#====================================================================================
#====================================================================================
###########   method2-----------------------------------------

CXCL8$group <- as.numeric(CXCL8$group)
ggplot(data=CXCL8, aes(x=group, y=value))+
  geom_violin(aes(fill=as.factor(group)), size=1)+
  geom_boxplot(aes(fill=as.factor(group)), width=0.1)+
  stat_summary(fun.data = "mean_se",geom = "errorbar",width=0.1,cex=1)+
  stat_summary(geom = 'point',fun='mean',size=4,pch=16)+
  stat_summary(fun="mean",geom="line", cex=1)+
  geom_point(data=CXCL8,aes(x=group, y=value),size=1)+
  scale_fill_manual(values = c( "#3C5488B2","#00A087B2", 
                                "#F39B7FB2","#91D1C2B2"))+
  theme(axis.text.x = element_blank())+labs(x="",y='', title = "CXCL8")+
  theme_bw()+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.x=element_blank(),
        axis.text =element_text(size = 12, color = "black"),
        legend.position="none",
        plot.title = element_text(hjust = 0.5,size=12,face="italic"))



######method2---循环
library(reshape2)
gene <- c("CXCL8","CXCR1","CXCR2","IL1R2","IL1R1","TLR4","TLR6","MMP8")
gene <- as.vector(gene)

plist<-list()#创建一个空列表，用来存储循环的产出
for (i in 1:length(gene)){
  
  exp <- reshape2::melt(Exp_plot[, c(gene[i], "group")])
  exp$group <- as.numeric(exp$group)
  
  plot_vi <- ggplot(data=exp, aes(x=group, y=value))+
    geom_violin(aes(fill=as.factor(group)), size=1)+
    geom_boxplot(aes(fill=as.factor(group)), width=0.1)+
    stat_summary(fun.data = "mean_se",geom = "errorbar",width=0.1,cex=1)+
    stat_summary(geom = 'point',fun='mean',size=4,pch=16)+
    stat_summary(fun="mean",geom="line", cex=1)+
    geom_point(data=CXCL8,aes(x=group, y=value),size=1)+
    scale_fill_manual(values = c( "#3C5488B2","#00A087B2", 
                                  "#F39B7FB2","#91D1C2B2"))+
    theme(axis.text.x = element_blank())+labs(x="",y='')+
    theme_bw()+
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.text.x=element_blank(),
          axis.text =element_text(size = 12, color = "black"),
          legend.position="none",
          plot.title = element_text(hjust = 0.5,size=12,face="italic"))+
    ggtitle(gene[i])
  
  plist[[i]]<- plot_vi
}



library(cowplot)
plot_grid(plist[[1]],plist[[2]],plist[[3]],
          plist[[4]],plist[[5]],plist[[6]],
          plist[[7]],plist[[8]],ncol=4)




#--------------------------------------------------------------------------------------






























