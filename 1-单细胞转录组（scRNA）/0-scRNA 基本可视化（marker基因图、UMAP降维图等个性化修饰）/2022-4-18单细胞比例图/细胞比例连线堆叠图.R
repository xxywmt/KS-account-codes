table(sce$orig.ident)#查看各组细胞数
prop.table(table(Idents(sce)))
table(Idents(sce), sce$orig.ident)#各组不同细胞群细胞数
Cellratio <- prop.table(table(Idents(sce), sce$orig.ident), margin = 2)#计算各组样本不同细胞群比例
Cellratio <- as.data.frame(Cellratio)

allcolour=c("#DC143C","#0000FF","#20B2AA","#FFA500","#9370DB","#98FB98","#F08080","#1E90FF","#7CFC00","#FFFF00",
            "#808000","#FF00FF","#FA8072","#7B68EE","#9400D3","#800080","#A0522D","#D2B48C","#D2691E","#87CEEB","#40E0D0","#5F9EA0",
            "#FF1493","#0000CD","#008B8B","#FFE4B5","#8A2BE2","#228B22","#E9967A","#4682B4","#32CD32","#F0E68C","#FFFFE0","#EE82EE",
            "#FF6347","#6A5ACD","#9932CC","#8B008B","#8B4513","#DEB887")
library(ggplot2)
ggplot(Cellratio) + 
  geom_bar(aes(x =Var2, y= Freq, fill = Var1),stat = "identity",width = 0.7,size = 0.5,colour = '#222222')+ 
  theme_classic() +
  labs(x='Sample',y = 'Ratio')+
  scale_fill_manual(values = allcolour)+
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"))




library(tidyr)
cell <- spread(data=Cellratio,key=sample,value=ratio) 
rownames(cell) <- cell[,1]
cell <- cell[,-1]
cell <- arrange(cell,cell[,1],cell[,2],cell[,3],
                cell[,4],cell[,5],cell[,6])





#计算y轴累计节点值
BM1 <-  cumsum(cell[,1])
BM2 <-  cumsum(cell[,2])
BM3 <-  cumsum(cell[,3])
GM1 <-  cumsum(cell[,4])
GM2 <-  cumsum(cell[,5])
GM3 <-  cumsum(cell[,6])
#构建连接线数据
variable <- rev(unique(Cellratio$celltype))
link <- data.frame(variable = variable,
                   BM1=BM1,
                   BM2=BM2,
                   BM3=BM3,
                   GM1=GM1,
                   GM2=GM2,
                   GM3=GM3)
link <- link[-5,]







allcolour=c("#DC143C","#0000FF","#20B2AA","#FFA500","#9370DB","#98FB98","#F08080","#1E90FF","#7CFC00","#FFFF00",
            "#808000","#FF00FF","#FA8072","#7B68EE","#9400D3","#800080","#A0522D","#D2B48C","#D2691E","#87CEEB","#40E0D0","#5F9EA0",
            "#FF1493","#0000CD","#008B8B","#FFE4B5","#8A2BE2","#228B22","#E9967A","#4682B4","#32CD32","#F0E68C","#FFFFE0","#EE82EE",
            "#FF6347","#6A5ACD","#9932CC","#8B008B","#8B4513","#DEB887")
library(ggplot2)
p <- ggplot(Cellratio) + 
  geom_bar(aes(x =sample, y= ratio, fill = celltype),stat = "identity",width = 0.7,size = 0.5,colour = '#222222')+ 
  theme_classic() +
  labs(x='Sample',y = 'Ratio')+
  scale_fill_manual(values = allcolour)+
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"))

p + geom_segment(data = link,
                 aes(x = 1.35,xend = 1.65,y = BM1,yend = BM2),
                 size = 1 ,color = 'black') +
  geom_segment(data = link,
               aes(x = 2.35,xend = 2.65,y = BM2,yend = BM3),
               size = 1 ,color = 'black') +
  geom_segment(data = link,
               aes(x = 3.35,xend = 3.65,y = BM3,yend = GM1),
               size = 1 ,color = 'black') +
  geom_segment(data = link,
               aes(x = 4.35,xend = 4.65,y = GM1,yend = GM2),
               size = 1 ,color = 'black')+
  geom_segment(data = link,
               aes(x = 5.35,xend = 5.65,y = GM2,yend = GM3),
               size = 1 ,color = 'black')














