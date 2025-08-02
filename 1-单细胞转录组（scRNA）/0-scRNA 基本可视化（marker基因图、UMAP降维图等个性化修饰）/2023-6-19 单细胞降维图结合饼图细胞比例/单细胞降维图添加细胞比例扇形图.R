setwd('D:/KS项目/公众号文章/单细胞聚类图上添加扇形细胞比例')
#提取坐标
uterus <- readRDS("D:/KS项目/公众号文章/uterus.rds")
df <- uterus@reductions$tsne@cell.embeddings%>% 
  as.data.frame() %>%
  cbind(cell_type = uterus@meta.data$celltype)
colnames(df)
# [1] "tSNE_1"    "tSNE_2"    "cell_type"

library(ggplot2)
library(dittoSeq)
library(ggrastr)
library(tidydr)
library(scatterpie)
#ggplot作图
ggplot(df, aes(x= tSNE_1 , y = tSNE_2 ,fill = cell_type))+
  geom_point_rast(size = 2,colour="grey40",shape=21) +
  scale_color_manual(values = dittoColors())+ 
  theme_dr()+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())


#细胞比例--用于做扇形图
Cellratio <- prop.table(table(uterus$orig.ident,Idents(uterus)), margin = 2)#计算各组样本不同细胞群比例
Cellratio <- as.data.frame(Cellratio)
#转为款数据
library(tidyr)
freq <-spread(Cellratio, Var1, Freq)
colnames(freq)[1] <- 'celltype'
freq <- freq[sort(freq$celltype),]


#取每种细胞在坐标轴的中心位置，用于添加扇形
label <- df %>%group_by(cell_type) %>%
  summarise(tSNE_1 = median(tSNE_1),
            tSNE_2 = median(tSNE_2))%>%
  as.data.frame()
rownames(label) <- label$cell_type
label <- label[c(5,3,7,6,1,2,4), ]#排序与freq一致


#计算每个细胞群的细胞数量，用细胞数量表是饼图大小
cell_number <- as.data.frame(table(uterus$celltype))
cell_number <- cell_number[c(5,3,7,6,1,2,4), ]#排序与freq一致
colnames(cell_number)[2]<-'cellnumber'
cell_number$cellnumber <- log2(cell_number$cellnumber)/3#相对多少，最好调整到3左右，不然扇形图太大也不好



#合并坐标和细胞比例数据
data = cbind(freq,label[,c(2:3)], cell_number[,c(2)])
colnames(data)[7]<- 'cellnumber'

#添加气泡图
ggplot()+
  geom_point_rast(data=df, aes(x= tSNE_1 , y = tSNE_2 ,color = cell_type),size = 1,shape=16) +
  scale_color_manual(values = alpha(dittoColors(),0.5))+ 
  theme_dr()+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())+
  geom_scatterpie(data=data,
                  aes(x=tSNE_1,y=tSNE_2,#气泡图坐标
                      group=celltype,#分组
                      r=cellnumber),#扇形图半径
                  cols=names(freq)[2:4])+#做扇形图数据
  scale_fill_manual(values = c("red", "#F0E442", "#B14380"),name='group')#修改扇形图填充颜色



#扇形图上添加比例---呵呵
ggplot()+
  geom_point_rast(data=df, aes(x= tSNE_1 , y = tSNE_2 ,color = cell_type),size = 1,shape=16) +
  scale_color_manual(values = alpha(dittoColors(),0.3))+ #设置下透明度
  theme_dr()+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())+
  geom_scatterpie(data=data,
                  aes(x=tSNE_1,y=tSNE_2,#气泡图坐标
                      group=celltype,#分组
                      r=cellnumber),#扇形图半径
                  cols=names(freq)[2:4])+#做扇形图数据
  geom_text(data=data, aes(x =tSNE_1-3, y = tSNE_2+5, 
                label = paste0(formatC(HC*100, digits = 3), "%")),
            nudge_y = 0.07, nudge_x = -0.25, size = 3)+#添加的坐标需要自己根据实际情况调节
  geom_text(data=data, aes(x =tSNE_1, y = tSNE_2-5, 
                           label = paste0(formatC(EEC*100, digits = 3), "%")),
            nudge_y = 0.07, nudge_x = -0.25, size = 3,)+
  geom_text(data=data, aes(x =tSNE_1+5, y = tSNE_2+5, 
                           label = paste0(formatC(AEH*100, digits = 3), "%")),
            nudge_y = 0.07, nudge_x = -0.25, size = 3)+
  scale_fill_manual(values = c("red", "#F0E442", "#B14380"),name='group')#修改扇形图填充颜色

 




