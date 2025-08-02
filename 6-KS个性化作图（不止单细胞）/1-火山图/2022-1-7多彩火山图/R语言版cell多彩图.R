setwd("E:/生物信息学/CELL多彩火山图/R语言版")
library(ggplot2)
A <- read.csv("A.csv",header = T)

#ggplot2画散点图
ggplot(data=A, aes(x=avg_log2FC, y=P)) + geom_point()



ggplot(data=A, aes(x=avg_log2FC, y=P)) + geom_point()+
  theme(panel.background =element_blank())+
  theme(axis.line=element_line(colour="black", size = 0.5))+
  labs(y="-log10(Padj)", x = "Log2FC")





A$pathway <- factor(A$pathway)
ggplot(data=A, aes(x=avg_log2FC, y=P,color=pathway)) + geom_point()+
  theme(panel.background =element_blank())+
  theme(axis.line=element_line(colour="black", size = 0.5))+
  labs(y="-log10(Padj)", x = "Log2FC")+
  scale_colour_manual(name ="other", values =c("grey","orange","red","purple","green"))





ggplot(data=A, aes(x=avg_log2FC, y=P,color=pathway)) + geom_point()+
  theme(panel.background =element_blank())+
  theme(axis.line=element_line(colour="black", size = 0.5))+
  labs(y="-log10(Padj)", x = "Log2FC")+
  scale_colour_manual(name ="other", values =c("grey","orange","red","purple","green"))+
  annotate("text", label = "Control", x = -0.5, y = 32)+
  annotate("text", label = "Tset", x = 1.5, y = 30)+
  annotate("text", label = "完美", x = 0, y = 20)




