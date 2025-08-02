setwd("E:/生物信息学/复现Cell回归加置信区间")

######################线性拟合##############################====================
A <- read.csv("回归置信.csv", header = T,row.names = 1)

#1、ggscatter函数
library(ggpubr)

colors = c('#e8351e',
           '#0f8096',
           '#852f88')#设定颜色
plist <- list()
for (i in 1:3){
  p <- ggscatter(A,x="KRAS_VAF",y=names(A[i+1]),#每次提取第二列之后的列作图
            add = "reg.line",#表示添加回归线
            conf.int = T,#添加置信区间
            color = colors[i])+
    labs(y = names(A[i+1]))+#y轴title
    stat_cor(label.x = 0.2, label.y = 0)#显示R系数和p值。
  plist[[i]] <- p
}

library(cowplot)
plot_grid(plist[[1]], plist[[2]], plist[[3]], ncol = 3)


##2、ggplot-------------------

library(ggplot2)
install.packages("Hmisc")
library(Hmisc)
#计算相关系数和p
cor <- rcorr(A$KRAS_VAF, A$stromal_histology_estimate, type = "pearson")
pvalue <- round(cor$P[1,2],3)
corvalue <- round(cor$r[1,2],2)


ggplot(A, aes(x=KRAS_VAF, y=stromal_histology_estimate))+
  geom_point(color="#e8351e", size=3) + #设置点大小和颜色
  stat_smooth(method=lm,fill="#e8351e", color="#e8351e")+#设置回归线颜色
  theme_bw()+
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black",size = 1),
        axis.text.x=element_text(vjust=1, hjust = 1, size = 12, color = "black"),
        axis.text.y = element_text(size = 12, color = "black"),
        axis.title = element_text(size = 15, colour = 'black'))+
  annotate("text", label = paste0('R=', corvalue, ', P=', pvalue), x = 0.2, y = 0.1)
  

###多组归回展示----------------------
#melt()函数将宽格式转化为长格式
library(reshape2)
data_long_A<-melt(A, id.vars = c("KRAS_VAF"), #需保留的不参与聚合的变量列名
                  measure.vars = 2:4,#选择需要转化的列
                  variable.name = c('sample'),#聚合变量的新列名
                  value.name = 'value')#聚合值的新列名

#计算相关系数和P
a <- vector()
b <- vector()
c <- vector()
for (i in 2:ncol(A)) {
  cor <- rcorr(A$KRAS_VAF, A[,i], type = "pearson")
  pvalue <- round(cor$P[1,2],5)
  corvalue <- round(cor$r[1,2],2)
  
  a[[i]] <- pvalue
  b[[i]] <- corvalue
  c[[i]] <- paste0('R=', b[i], ', P=', a[i])
}

cor_data <- data.frame(a,b,c)
cor_data <- cor_data[-1,]
rownames(cor_data) <- colnames(A[, 2:4])
colnames(cor_data) <- c("pvalue", "corvalue", 'labe')

cor_data$y <- c(-0.1, 1, 4.5)#y坐标


#作图
ggplot(data_long_A,aes(KRAS_VAF,value))+
  geom_point(size = 3,aes(color = sample,fill = sample))+
  geom_smooth(aes(color = sample,fill = sample),method = "lm",level = 0.95,formula = y~x,linetype = 2,alpha = 0.2)+
  scale_color_manual(values = c('#e8351e',
                                '#0f8096',
                                '#852f88'))+
  geom_text(data = cor_data,
            aes(0.3,y,label = labe),
            size = 4,
            color = c('#e8351e',
                      '#0f8096',
                      '#852f88'))+
  theme_bw()+
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black",size = 1),
        axis.text.x=element_text(vjust=1, hjust = 1, size = 12, color = "black"),
        axis.text.y = element_text(size = 12, color = "black"),
        axis.title = element_text(size = 15, colour = 'black'))


######################曲线拟合##############################==========================

library(ggplot2)
ggplot(A, aes(x=KRAS_VAF, y=neoplastic_cellularity_histology_estimate)) + 
  geom_point(color='#852f88', size=3)+
  geom_smooth(method = "loess",level = 0.95,formula = y~x, color='#852f88') +
  ggpubr::stat_cor(method = "spearman", 
                   aes(label = paste(..rr.label.., ..p.label.., sep = "~")),
                   color = "black", geom = "label", label.x = 0.2, label.y = 0) + #这里可以直接添加R、P，可以应用到上边的ggplot线性归回
  theme_bw()+
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black",size = 1),
        axis.text.x=element_text(vjust=1, hjust = 1, size = 12, color = "black"),
        axis.text.y = element_text(size = 12, color = "black"),
        axis.title = element_text(size = 15, colour = 'black'))




######################折线图添加置信区间##############################============================

B <- read.csv("折线图置信区间.csv", header=T)
line_list <- list()
color= c('#e8351e',
         '#0f8096',
         '#852f88',
         "#00A087B2")#定义颜色

gene <- c("CXCL8","CXCR1","CXCR2","IL1R2")

for (i in 1:length(gene)) {
  
  exp <- B[, c(gene[i], "group")]#提取数据
  colnames(exp) <- c("value","group")
  
  p <- ggplot(exp,aes(x = group,y = value, fill=color[i]))+
    stat_summary(fun.data="mean_cl_boot", geom="ribbon",
                 alpha=0.5)+#置信区间
    stat_summary(fun="mean",geom="line", cex=2, color=color[i])+#平均值计算，添加折线
    labs(x='', y='Expression')+
    theme_bw()+
    theme(panel.grid.major=element_blank(),
          panel.grid.minor=element_blank(),
          axis.text= element_text(size = 12, color = "black"),
          axis.title = element_text(size = 15, colour = 'black'),
          plot.title = element_text(hjust = 0.5,size=12,face="italic"))+
    ggtitle(gene[i])+
    guides(fill='none')
  
  line_list[[i]] <- p
  
}


library(cowplot)
plot_grid(line_list[[1]], line_list[[2]],
          line_list[[3]],line_list[[4]], ncol = 2)

 
  
write.csv(B, file = '折线图置信.csv')  
setwd("F:/生物信息学/复现Cell回归加置信区间")

