setwd("E:/生物信息学/ggplot火山图")
#write.csv(DEG, file="DEG.csv")
df <- read.csv("DEG.csv",header = T)
#[1] "feature"    "cluster"    "p_val"      "avg_log2FC" "pct.1"      "pct.2"      "p_val_adj" 


#挑选要显示的基因
gene_list <- read.csv("gen_list.csv",header = T)#要显示的基因名列表
gene <- as.character(gene_list$gene)#转为向量
rownames(df) <- df$feature#将feature作为df的行
gene_plot <- df[gene, ]#挑选包含gene的行


#画图
library(ggplot2)
library(ggrepel)
ggplot(df, aes(x=avg_log2FC, y=-log10(p_val_adj))) +
  geom_hline(aes(yintercept=1.3), color = "#999999", linetype="dashed", size=1) +#添加横线
  geom_vline(aes(xintercept=0), color = "#999999", linetype="dashed", size=1) + #添加纵线
  geom_point(data = df[df$p_val_adj <0.01&(df$avg_log2FC >0.5),], stroke = 0.5, size=2, shape=16, color="red",alpha =0.4) + #将指定上调基因颜色定为红色，设置透明
  geom_point(data = df[df$p_val_adj <0.01&(df$avg_log2FC < -0.5),], stroke = 0.5, size=2, shape=16,color="blue",alpha =0.4) + #将指定上调基因颜色定为蓝色，设置透明
  geom_point(data = df[rownames(df) %in% rownames(gene_plot),], stroke = 0.5, size=4, shape=16,color="olivedrab3") + #要显示基因名的点设置突出颜色，点设置稍微大点
  labs(x = "Log2 fold change",y = "-Log10(P-value)", title = "") + #标题横纵轴名称
  theme_bw() + #下面就是ggplot主题修饰
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.border = element_rect(size=1, colour = "black")) +
  theme(axis.title =element_text(size = 14),axis.text =element_text(size = 8, color = "black"),
        plot.title =element_text(hjust = 0.5, size = 16)) +
  theme(legend.position = "none") + #不要放置legend
  geom_text_repel(data=gene_plot, aes(label=feature), color="black", size=4, fontface="italic", #标签设置，颜色、大小、字体、指示箭头设置
                  arrow = arrow(ends="first", length = unit(0.01, "npc")), box.padding = 0.2,
                  point.padding = 0.3, segment.color = 'black', segment.size = 0.3, force = 1, max.iter = 3e3)



