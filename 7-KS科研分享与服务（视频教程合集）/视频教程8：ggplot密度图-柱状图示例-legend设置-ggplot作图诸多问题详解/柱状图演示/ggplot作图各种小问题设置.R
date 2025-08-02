
setwd('D:\\KS项目\\公众号文章\\ggplot作图视频教程-柱状图-颜色提取-散点点设置-legend设置')

pairCol1 <- c("#BBB7B6","#F3A7C5")
pairCol2 <- c("#DCDFE4","#ACA2C7")
pairCol3 <- c("#0E5FC8","#B64E89")
pairCol4 <- c("#D2CDD3","#940E0F")
pairCol5 <- c("#0C1842","#7B614A")
pairCol6 <- c("#83A197","#BBB0DA")



library(ggplot2)
library(ggpubr)





df <- read.csv("df.csv",header = T)
#数据转化
library(tidyr)
df1 <-gather(df, group, exp, 1:2)#宽数据转长数据


###plot


p = ggplot(df1, aes(fill=group, y=exp, x=group))+
  geom_bar(position=position_dodge(),#组内柱子间距为0
           stat="summary",
           width=0.8,#宽度
           colour = "black",#柱子边框
           size=1)+ #bar图
  theme_classic(base_size = 12)+#theme主题，设置基本文字大小
  labs(title = "Ccl2", y="Relative expression", x = "")+#标题设置
  theme(axis.title.y = element_text(size = 15,color = 'black',face='italic'),
        axis.text.x = element_text(size = 12, color="black"),
        plot.title = element_text(hjust = 0.5,size = 15,color = 'black',face='italic'),
        legend.title = element_text(size = 12,color = 'black',face='italic'))+
  geom_jitter(data = df1, aes(y = exp),
              size = 3, shape = 16,
              color="#91393B",
              stroke = 0.15, show.legend = FALSE, 
              position = position_jitterdodge(jitter.height=0.5,
                                              jitter.width = 0.1,
                                              dodge.width = 0.8))+ #添加抖动散点
  stat_summary(fun.data = 'mean_se', 
               geom = "errorbar", 
               colour = "black",
               width = 0.08,
               lwd=1,
               position=position_dodge(0.7))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) +
  scale_x_discrete(expand = c(0,0.5))+
  stat_compare_means(method = "t.test",comparisons=list(c("HC", "Pan")),
                     label="p.signif",tip.length=0,bracket.size=1,
                     size=5)

  #ggtitle("Expression\n of Ccl2")
  #ggtitle(str_wrap(Expression\n of Ccl2,15))



p1 = p+theme(legend.position = 'none')


#修改颜色
barplotList <- list()
cols <- list(pairCol1,pairCol2,pairCol3,pairCol4,pairCol5,pairCol6)
for (i in 1:6) {
  
  pp <- p1+scale_fill_manual(values = cols[[i]],
                             limits=c("Pan","HC"))
  
  barplotList[[i]] <- pp
}




plot_grid(barplotList[[1]],barplotList[[2]],barplotList[[3]],
          barplotList[[4]],barplotList[[5]],barplotList[[6]],ncol=3)







