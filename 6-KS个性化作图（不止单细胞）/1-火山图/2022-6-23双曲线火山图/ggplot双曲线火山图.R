setwd("D:/KS项目/双曲线火山图")
df <- read.csv("双曲线山火图.csv",header = T)


#双曲线构建
a = seq(0.001,5,0.001)#产生5000个0.001开头的0.001为等差的数列
y=1/(a) + (-log10(0.05))#0.05为自定义显著性,基本双曲线函数位移函数
#做对称曲线
cur = rbind(
  a1= data.frame(x= a+0.8, y=y-0.2),#0.8为自定义logFC
  a2= data.frame(x=-(a+0.8), y=y-0.2)
)



#画图
library(ggplot2)
library(ggrepel)
ggplot(df, aes(x=LOGFC, y=-log10(Padj))) +
  geom_point(shape=22, 
             size=3, 
             color="grey50")+
  labs(x = "Log2 fold change",y = "-Log10(Padj)", title = "") + 
  theme_classic(base_size = 14) +
  theme(legend.position = "none",
        axis.text =element_text(size = 14, color = "black"))+
  geom_line(aes(x=x,y=y), cur, 
            color="grey50",
            size=1.5,alpha=0.5)+
  ylim(1,4)+
  xlim(-5,5)

#曲线阈值
df$diff <- ifelse(
  df$LOGFC>=0,
  (1/(df$LOGFC-0.8))+(-log10(0.05)-0.2),
  (1/(-df$LOGFC-0.8))+(-log10(0.05)-0.2)
)

#作图
ggplot(df, aes(x=LOGFC, y=-log10(Padj))) +
  geom_point(shape=22, 
             size=3, 
             color="grey50")+
  geom_point(data = df[df$LOGFC >= 0.8 & -log10(df$Padj)>= df$diff, ], 
             stroke = 0.5, size=3, 
             shape=22, fill="red",
             alpha =0.4)+
  geom_point(data = df[df$LOGFC <= -0.8 & -log10(df$Padj)>= df$diff, ], 
             stroke = 0.5, size=3, 
             shape=22, fill="blue",
             alpha =0.4)+
  labs(x = "Log2 fold change",y = "-Log10(Padj)", title = "") + 
  theme_classic(base_size = 14) +
  theme(legend.position = "none",
        axis.text =element_text(size = 14, color = "black"))+
  geom_line(aes(x=x,y=y), cur, 
            color="grey50",
            size=1.5,alpha=0.5)+
  ylim(1,4)+
  xlim(-5,5)


#标记基因
dataup <- df[df$LOGFC >= 0.8 & -log10(df$Padj)>= df$diff, ]
datadown <- df[df$LOGFC <= -0.8 & -log10(df$Padj)>= df$diff, ]



ggplot(df, aes(x=LOGFC, y=-log10(Padj))) +
  geom_point(data=df[abs(df$LOGFC) < 0.8 | -log10(df$Padj)< df$diff, ],
             shape=22, 
             size=3, 
             color="grey50")+
  geom_point(data = df[df$LOGFC >= 0.8 & -log10(df$Padj)>= df$diff, ], 
             stroke = 0.5, size=dataup$LOGFC, 
             shape=22, fill="red",
             alpha =0.4)+
  geom_point(data = df[df$LOGFC >= 0.8 & -log10(df$Padj)>= df$diff, ], 
             stroke = 0.5, size=dataup$LOGFC, 
             shape=22, color='red')+
  geom_point(data = df[df$LOGFC <= -0.8 & -log10(df$Padj)>= df$diff, ], 
             stroke = 0.5, size=abs(datadown$LOGFC), 
             shape=22, fill="blue",
             alpha =0.4)+
  geom_point(data = df[df$LOGFC <= -0.8 & -log10(df$Padj)>= df$diff, ], 
             stroke = 0.5, size=abs(datadown$LOGFC), 
             shape=22, fill="blue",
             alpha =0.4)+
  labs(x = "Log2 fold change",y = "-Log10(Padj)", title = "") + 
  theme_classic(base_size = 14) +
  theme(legend.position = "none",
        axis.text =element_text(size = 14, color = "black"))+
  geom_line(aes(x=x,y=y), cur, 
            color="grey50",
            size=1.5,alpha=0.5)+
  ylim(1,4)+
  xlim(-5,5)+
  geom_text_repel(data=dataup, aes(label=gene), color="black", size=4, fontface="italic", #标签设置，颜色、大小、字体、指示箭头设置
                  arrow = arrow(ends="first", length = unit(0.01, "npc")), box.padding = 0.2,
                  point.padding = 0.3, segment.color = 'black', segment.size = 0.3, force = 1, max.iter = 3e3)+
  geom_text_repel(data=datadown, aes(label=gene), color="black", size=4, fontface="italic", #标签设置，颜色、大小、字体、指示箭头设置
                  arrow = arrow(ends="first", length = unit(0.01, "npc")), box.padding = 0.2,
                  point.padding = 0.3, segment.color = 'black', segment.size = 0.3, force = 1, max.iter = 3e3)







