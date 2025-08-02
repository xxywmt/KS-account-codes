library(Seurat)
library(ggplot2)
library(dplyr)
# setwd("D:/KS项目/公众号文章/堆叠柱状图显示比例")

Ratio <- mouse_data@meta.data %>%group_by(sex,celltype) %>%
  count() %>%
  group_by(sex) %>%
  mutate(Freq = n/sum(n)*100)
#基础知识补充，针对小白，大佬略过
#先提取出需要计算比例的列，分组和细胞
#将数据传递给count函数计数
#group-by定义是按照什么分组的
#最后传递给mutate计算相关比例

ggplot(Ratio, aes(x = sex, y = Freq, fill = celltype))+
  geom_col()+
  geom_text(aes(label = paste(round(Freq, 1),"%")), #柱状图显示比例也很简单，使用geom_text函数，它的出镜率也是很高了
            position = position_stack(vjust = 0.5))+
  theme_classic()+
  scale_fill_manual(values = c("#FB8072", "#1965B0", "#7BAFDE", "#882E72","#B17BA6", 
                              "#FF7F00", "#FDB462", "#E7298A", "#E78AC3","#33A02C", 
                              "#B2DF8A", "#55A1B1", "#8DD3C7", "#A6761D","#E6AB02"))




#换一下分组，就可以得到其他分组柱状图，自己折腾下就明白了
Ratio <- mouse_data@meta.data %>%group_by(sex,celltype) %>%
  count() %>%
  group_by(celltype) %>%
  mutate(Freq = n/sum(n)*100)


ggplot(Ratio, aes(x = celltype, y = Freq, fill = sex))+
  geom_col()+
  geom_text(aes(label = paste(round(Freq, 1),"%")),
            position = position_stack(vjust = 0.5))+
  theme_classic()+
  scale_fill_manual(values = c("#FB8072", "#1965B0", "#7BAFDE", "#882E72","#B17BA6", 
                               "#FF7F00", "#FDB462", "#E7298A", "#E78AC3","#33A02C", 
                               "#B2DF8A", "#55A1B1", "#8DD3C7", "#A6761D","#E6AB02"))

