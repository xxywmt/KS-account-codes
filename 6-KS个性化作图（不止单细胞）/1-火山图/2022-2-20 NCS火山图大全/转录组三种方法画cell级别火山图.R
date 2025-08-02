#cell 火山图
setwd("E:/生物信息学/转录组火山图")
df <- read.csv("DEGs_trans.csv",row.names = 1) #导入数据，第一列作为行名
plot(df$log2FoldChange, -log10(df$padj), 
     col="#00000033", pch=19,cex=2.5,
     xlab=paste("log2 (fold change)"),
     ylab="-log10 (P_value)")+title("DEGs")


#筛选上下调
up <- subset(df, df$padj < 0.01 & df$log2FoldChange > 5)
down <- subset(df, df$padj < 0.01 & df$log2FoldChange < as.numeric(-5))
#绘制上下调
points(up$log2FoldChange, -log10(up$padj), col=1, bg = brewer.pal(9, "YlOrRd")[6], pch=21, cex=2.5)
points(down$log2FoldChange, -log10(down$padj), col = 1, bg = brewer.pal(11,"RdBu")[9], pch = 21,cex=2.5)
#加上阈值线
abline(h=-log10(0.01),v=c(-5,5),lty=2,lwd=1)


text(-5.301223,-log10(3.260000e-64),"OGFOD2")

##################################################################
library(ggpubr)
library(ggthemes)
df$group = 'ns'#添加一组
df$group[which((df$p_val <0.01)&(df$log2.fold.change.>0.25))]='Up'#上调基因
df$group[which((df$p_val <0.01)&(df$log2.fold.change.< -0.25))]='Down'#下调基因
df$label ='' #标记，用于后续显示基因名称
df <- df[order(df$p_val),]#排序
up <- head(df$X[which(df$group =='Up')],10)#挑选up10
down <- head(df$X[which(df$group =='Down')],10)#挑选down10
top10 <- c(as.character(up), as.character(down))
df$label[match(top10, df$X)] <- top10 #将up，down基因名添加在label这一列

df$padj <-  -log10(df$padj)#将P转化为-logp
ggscatter(df,
          x= 'log2FoldChange',
          y= 'padj',
          color = 'group',
          palette = c("#2f5688", "#BBBBBB","#CC0000"),
          size = 2,#点大小
          label = df$label,
          font.label = 10,#label字体大小
          repel = T,
          xlab="log2 (fold change)",
          ylab="-log10 (P_value)")+ theme_base()+
  geom_hline(yintercept = 1.30, linetype="dashed")+  #添加y轴线
  geom_vline(xintercept= c(-5,5), linetype="dashed")#添加x轴线

##############################################################


library(ggplot2)
# 新增一列用于存储label信息，将需要显示的label列出即可：
df$label <- c(rownames(df)[1:10],rep(NA,(nrow(df)-10)))
library(ggplot2)
df$padj <-  -log10(df$padj)#将P转化为-logp
ggplot(df,aes(log2FoldChange, padj))+
  geom_hline(yintercept = 1.30, linetype="dashed", color = "#999999")+  #添加y轴线
  geom_vline(xintercept= c(-1,1), linetype="dashed", color = "#999999")+
  geom_point(aes(size=padj, color= padj))+
  scale_color_gradientn(values = seq(0,1,0.2),
                        colors = c("#39489f","#39bbec","#f9ed36","#f38466","#b81f25"))+
  scale_size_continuous(range = c(1,3))+
  theme_bw()+
  theme(panel.grid = element_blank())



ggplot(df,aes(log2FoldChange, padj),repel=T)+
  geom_hline(yintercept = 1.30, linetype="dashed", color = "#999999")+  #添加y轴线
  geom_vline(xintercept= c(-1,1), linetype="dashed", color = "#999999")+
  geom_point(aes(size=padj, color= padj))+
  scale_color_gradientn(values = seq(0,1,0.2),
                        colors = c("#39489f","#39bbec","#f9ed36","#f38466","#b81f25"))+
  scale_size_continuous(range = c(1,3))+
  theme_bw()+
  theme(panel.grid = element_blank(),
        legend.position = c(0.01,0.7),
        legend.justification = c(0,1))+
  guides(col = guide_colourbar(title = "-Log10_P-value"),
         size = "none")+
  geom_text(aes(label=label, color = padj), size = 3, vjust = 1.5, hjust=1)+
  xlab("log2 (fold change)")+
  ylab("-log10 (P_value)")



df <- df[order(df$log2FoldChange),]#排序
# 新增一列用于存储label信息，将需要显示的label列出即可：
df$label <- c(rownames(df)[1:10],rep(NA,(nrow(df)-10)))

library(ggrepel)
ggplot(df,aes(log2FoldChange, padj))+
  geom_hline(yintercept = 1.30, linetype="dashed", color = "#999999")+  #添加y轴线
  geom_vline(xintercept= c(-1,1), linetype="dashed", color = "#999999")+
  geom_point(aes(size=padj, color= padj))+
  scale_color_gradientn(values = seq(0,1,0.2),
                        colors = c("#39489f","#39bbec","#f9ed36","#f38466","#b81f25"))+
  scale_size_continuous(range = c(2,4))+
  theme_bw()+
  theme(panel.grid = element_blank(),
        legend.position = c(0.01,0.7),
        legend.justification = c(0,1))+
  guides(col = guide_colourbar(title = "-Log10_P-value"),
         size = "none")+
  geom_text_repel(aes(label=label, color = padj), size = 3, vjust = 1.5, hjust=1)+
  xlab("log2 (fold change)")+
  ylab("-log10 (P_value)")








