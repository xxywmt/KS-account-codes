
###火山图
#===================================================================================
#                                获取差异基因（单细胞& Bulk RNA)
#-----------------------------------------------------------------------------------

#单细胞
library(Seurat)
table(sce$celltype)
table(sce$orig.ident)

CEC_sce <- subset(sce, celltype=='CEC')

DEGs_sce1 <- FindMarkers(CEC_sce,
                        group.by = "orig.ident",
                        ident.1 = "AEH",
                        ident.2 = "HC",
                        logfc.threshold = 0.5,
                        min.pct = 0.5)


DEGs_sce <- FindMarkers(CEC_sce,
                        group.by = "orig.ident",
                        ident.1 = "AEH",
                        ident.2 = "HC",
                        logfc.threshold = 0.5,
                        min.pct = 0.5, slot = "count")



#bulk RNA
setwd("D:\\KS项目\\公众号文章\\VIP视频3\\bulk")
files = list.files('./')

data_matrix <- lapply(files, function(file){
  
  read.table(file, header = T, sep = '\t')
  
})

names(data_matrix) <- files

for(i in 1:length(data_matrix)){
  
  data_matrix[[i]] <- data_matrix[[i]][, c(1,5)]
  
}


bulk_data <- do.call("cbind", data_matrix)
rownames(bulk_data) <- data_matrix[[1]]$gene_id


bulk_data <- bulk_data[, -seq(1,28,by=2)]
colnames(bulk_data) <- substr(files, 1, nchar(files)-4)


rownames(bulk_data) <- gsub("\\.\\d*","",rownames(bulk_data))



bulk_data1 <- as.data.frame(lapply(bulk_data, function(x) as.integer(x)))
rownames(bulk_data1) = rownames(bulk_data)
 

###ID --- gene symbol
library(clusterProfiler)
library(org.Mm.eg.db)

gene.df <- bitr(rownames(bulk_data1),
                fromType = "ENSEMBL",
                toType = "SYMBOL",
                OrgDb = org.Mm.eg.db)


gene.df <- gene.df[!duplicated(gene.df$SYMBOL),]
bulk_data1 <- bulk_data1[gene.df$ENSEMBL,]

rownames(bulk_data1) <- gene.df$SYMBOL


### bulk DEGs
colnames(bulk_data1)

meta = data.frame("con" = c("con1","con2","con3",NA),
                  "nav" = c("nav1","nav2","nav3","nav4"),
                  "R" = c("R1","R2","R3",NA),
                  "sh" = c("sh1","sh2" ,"sh3","sh4"))

meta <- replace(meta, is.na(meta),"")


###加载多组差异分析函数
source("./DEseq_multi_group.R")
library(DESeq2)
all_DEGs <- DEseq_multi_group(bulk_data1, meta)


for(i in 1:length(all_DEGs)){
  
  all_DEGs[[i]] <- na.omit(all_DEGs[[i]])
  
}


#===================================================================================
#                                基本图形绘制（火山图）
#-----------------------------------------------------------------------------------
#原理解析（很简单）
plot(x=seq(-10,10), y=c(seq(10,1), seq(1,11)))


df <- all_DEGs[[1]]
plot(df$log2FoldChange, -log10(df$padj), 
     col="#00000033", pch=19,cex=1.5,
     xlab=paste("log2 (fold change)"),
     ylab="-log10 (P_value)")+title("DEGs")


#筛选上下调
up <- subset(df, df$padj < 0.05 & df$log2FoldChange > 1)
down <- subset(df, df$padj < 0.05 & df$log2FoldChange < as.numeric(-1))
#绘制上下调
points(up$log2FoldChange, -log10(up$padj),bg = "red", pch=21, cex=1.5)
points(down$log2FoldChange, -log10(down$padj), bg = "blue", pch = 21,cex=1.5)
#加上阈值线
abline(h=-log10(0.05),v=c(-1,1),lty=2,lwd=1)


labels_gene <- rbind(up[c(1:5),], down[c(1:5),])

for (i in 1:nrow(labels_gene)) {

  text(labels_gene$log2FoldChange[i],
       -log10(labels_gene$padj[i]),rownames(labels_gene)[i])

}


#--------------------------------------------------------------------------------


library(ggpubr)
library(ggthemes)

df = DEGs_sce
df$group = 'ns'#添加一组
df$group[which((df$p_val_adj <0.05)&(df$avg_log2FC >0.25))]='Up'#上调基因
df$group[which((df$p_val_adj <0.05)&(df$avg_log2FC< -0.25))]='Down'#下调基因


df$label ='' #标记，用于后续显示基因名称
df <- df[order(df$p_val_adj),]#排序
up <- head(rownames(df)[which(df$group =='Up')],10)#挑选up10
down <- head(rownames(df)[which(df$group =='Down')],10)#挑选down10

top10 <- c(up, down) 
df$label[match(top10, rownames(df))] <- top10 #将up，down基因名添加在label这一列

df$p_val_adj <-  -log10(df$p_val_adj)#将P转化为-logp
ggscatter(df,
          x= 'avg_log2FC',
          y= 'p_val_adj',
          color = 'group',
          palette = c("#00B0F0", "#BBBBBB","#EE0000"),
          size = 2,#点大小
          label = df$label,
          font.label = 10,#label字体大小
          repel = T,
          xlab="log2 (fold change)",
          ylab="-log10 (P_value)")+ theme_base()+
  geom_hline(yintercept = 1.30, linetype="dashed")+  #添加y轴线
  geom_vline(xintercept= c(-0.25,0.25), linetype="dashed")#添加x轴线



#--------------------------------------------------------------------------------
library(EnhancedVolcano)
df = DEGs_sce

cols <- ifelse(
  df$avg_log2FC < -0.25 & df$p_val_adj <= 0.05, "#00B0F0",
  ifelse(df$avg_log2FC > 0.25 & df$p_val_adj <=0.05, "#EE0000",'grey80'))

cols[is.na(cols)] <- 'grey80'
names(cols)[cols == '#EE0000'] <- 'Up'
names(cols)[cols == 'grey80'] <- 'nosig'
names(cols)[cols == "#00B0F0"] <- 'down'
  
  
EnhancedVolcano(df,
                lab = rownames(df),
                selectLab = top10,
                legendPosition = 'none',
                x = 'avg_log2FC',
                y = 'p_val_adj',
                subtitle = NULL,
                title = "AEH vs HC",
                axisLabSize = 12,
                FCcutoff = 0.25, 
                pCutoff = 0.05,
                labSize = 4,
                colCustom = cols,
                colAlpha = 0.8,
                gridlines.major = F, 
                gridlines.minor = F,
                border = 'partial', 
                borderWidth = 0.5, 
                borderColour = 'black')


#--------------------------------------------------------------------------------

library(ggplot2)
data = all_DEGs[[6]]

# ggplot(data, aes(x=log2FoldChange, y=-log10(pvalue))) +
#   geom_point()
#   
#   
#   geom_hline(aes(yintercept=1.3), color = "#999999", linetype="dashed", linewidth=1) +
#   geom_vline(aes(xintercept=0), color = "#999999", linetype="dashed", linewidth=1) +
#   geom_point()+
#   geom_point(data = data[data$pvalue <0.05&(data$log2FoldChange >1),], stroke = 0.5, size=2, shape=16, color="firebrick") +
#   geom_point(data = data[data$pvalue <0.05&(data$log2FoldChange < -1),], stroke = 0.5, size=2, shape=16,color="dodgerblue") +
#   labs(x = "Log2 fold change",y = "-Log10(pvalue)") +
#   theme_classic() +
#   theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) +
#   theme(axis.title =element_text(size = 12),
#         axis.text =element_text(size = 12, color = "black"),
#         plot.title =element_text(hjust = 0.5, size = 12)) +
#   theme(legend.position = "none")+
#   geom_text_repel(aes(label= `label`), color="black", size=3, fontface="italic",
#                   arrow = arrow(ends="first", length = unit(0.01, "npc")), box.padding = 0.2,
#                   point.padding = 0.3, segment.color = 'black', segment.size = 0.3, force = 1,
#                   max.iter = 3e3, max.overlaps = 300)+
#   ggtitle(groups[i])



#--------------------------------------------------------------------------------

#开始准备作图，把需要展示的组放在一个list
Vlno_list <- list()#用来储存火山图

library(ggplot2)


groups <- names(all_DEGs)

#一键作图
for (i in 1:length(groups)){
  
  data <- all_DEGs[[i]]
  #设置上下调
  data$group = 'ns'
  data$group[which((data$pvalue<=0.05)&(data$log2FoldChange>=1))]='up'
  data$group[which((data$pvalue<=0.05)&(data$log2FoldChange<= -1))]='down'
  #标记的基因我选择上下调各15个
  data$label = ''
  data <- data[order(data$pvalue),]
  up <- head(rownames(data)[which(data$group=="up")], 15)
  down <- head(rownames(data)[which(data$group=="down")], 15)
  top15 <- c(as.character(up), as.character(down))
  data$label[match(top15,rownames(data))] <- top15
  
  #作图
  p <- ggplot(data, aes(x=log2FoldChange, y=-log10(pvalue))) +
    geom_hline(aes(yintercept=1.3), color = "#999999", linetype="dashed", linewidth=1) +
    geom_vline(aes(xintercept=0), color = "#999999", linetype="dashed", linewidth=1) + 
    geom_point_rast()+
    geom_point_rast(data = data[data$pvalue <0.05&(data$log2FoldChange >1),], stroke = 0.5, size=2, shape=16, color="firebrick") + 
    geom_point_rast(data = data[data$pvalue <0.05&(data$log2FoldChange < -1),], stroke = 0.5, size=2, shape=16,color="dodgerblue") + 
    labs(x = "Log2 fold change",y = "-Log10(pvalue)") + 
    theme_classic() + 
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) +
    theme(axis.title =element_text(size = 12),
          axis.text =element_text(size = 12, color = "black"),
          plot.title =element_text(hjust = 0.5, size = 12)) +
    theme(legend.position = "none")+
    geom_text_repel(aes(label= `label`), color="black", size=3, fontface="italic",
                    arrow = arrow(ends="first", length = unit(0.01, "npc")), box.padding = 0.2,
                    point.padding = 0.3, segment.color = 'black', segment.size = 0.3, force = 1, 
                    max.iter = 3e3, max.overlaps = Inf)+
    ggtitle(groups[i])
  
  Vlno_list[[i]] <- p
  
}

#组合图片
library(cowplot)
plot_grid(Vlno_list[[1]],Vlno_list[[2]],Vlno_list[[3]],
          Vlno_list[[4]],Vlno_list[[5]],Vlno_list[[6]],ncol=3)#

#-------------------------------------------------------------------------------

library(dplyr)
library(ggplot2)
library(ggrastr)
library(ggrepel)

#添加分组
for(i in seq_along(all_DEGs)){
  
  all_DEGs[[i]]$gene <- rownames(all_DEGs[[i]])
  all_DEGs[[i]]$group <- names(all_DEGs)[i]
  
}


#合并基因
cell_type_DEGs <- do.call("rbind",all_DEGs)
#对数据进行设置，区分显著与非显著
cell_DEs <- mutate(cell_type_DEGs, sig = ifelse(pvalue <= 0.05 & log2FoldChange > 1 | pvalue < 0.05 & log2FoldChange < -1, "Sig", "NS"))

#定义细胞颜色
cols <- data.frame(group=unique(cell_DEs$group),
                   color = c('#33FFFF','#FF3333','#006699', '#990066','#FFCCCC','#663300'))
                                      
cell_DEs <- full_join(cell_DEs, cols, by = "group")
cell_DEs <-group_by(cell_DEs, group)

#挑选top10基因展示
sigs<-dplyr::filter(cell_DEs, sig == "Sig")
top_5<-sigs %>% group_by(group) %>% slice_max(order_by = log2FoldChange, n = 5)
bot_5<-sigs %>% group_by(group) %>% slice_min(order_by = log2FoldChange, n = 5)
five<-dplyr::full_join(top_5, bot_5)

#设置group顺序
cell_DEs$group<-factor(cell_DEs$group, levels = names(all_DEGs))
cell_DEs_sig<-dplyr::filter(cell_DEs, sig!= "NS")
col_for_plot<-cell_DEs_sig$color

ggplot(cell_DEs, aes(x = group, y = log2FoldChange)) +
  geom_jitter_rast(data=cell_DEs[cell_DEs$sig == "NS",],
                   color="grey",
                   width = 0.2, 
                   height = 0.0, 
                   alpha = .25, 
                   shape = 16) +
  geom_jitter_rast(data=cell_DEs[cell_DEs$sig != "NS",],
                   color=col_for_plot,
                   width = 0.2, 
                   height = 0.0, 
                   shape = 16) + 
  theme_bw() +
  theme(axis.text.x = element_text(color = 'black',size = 10), 
        legend.position = "none", 
        axis.line = element_line(colour = "black"),
        panel.border = element_blank(),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        axis.title.x = element_blank(), 
        axis.title.y = element_blank(), 
        axis.text.y = element_text(color = 'black', size = 8))+ 
  geom_text_repel(data = five,label = five$gene, 
                  fontface = "italic", size = 2,
                  max.overlaps = Inf) +
  ggtitle("Test vs Control DEGs")



#只做显著的---------------------------------------------------------------------

# cell_DEs <- mutate(cell_type_DEGs, sig = ifelse(pvalue <= 0.05 & log2FoldChange > 1 | pvalue < 0.05 & log2FoldChange < -1, "Sig", "NS"))
cell_DEs <- subset(cell_DEs, sig=='Sig')

#定义细胞颜色
cols <- data.frame(group=unique(cell_DEs$group),
                   color = c('#33FFFF','#FF3333','#006699', '#990066','#FFCCCC','#663300'))

cell_DEs <- full_join(cell_DEs, cols, by = "group")
cell_DEs <-group_by(cell_DEs, group)



#设置group顺序
cell_DEs$group<-factor(cell_DEs$group, levels = names(all_DEGs))
cell_DEs_sig<-dplyr::filter(cell_DEs, sig!= "NS")
col_for_plot<-cell_DEs_sig$color

###
cell_DEs$logp <- ""
cell_DEs$logp = ifelse(cell_DEs$log2FoldChange>0, -log10(cell_DEs$pvalue),
       log10(cell_DEs$pvalue))


#挑选top10基因展示
sigs<-dplyr::filter(cell_DEs, sig == "Sig")
top_5<-sigs %>% group_by(group) %>% slice_max(order_by = log2FoldChange, n = 5)
bot_5<-sigs %>% group_by(group) %>% slice_min(order_by = log2FoldChange, n = 5)
five<-dplyr::full_join(top_5, bot_5)


ggplot(cell_DEs, aes(x = logp, y = log2FoldChange)) +
  geom_point_rast(color=cell_DEs$color.y) +
  geom_vline(xintercept=0, lty=2)+
  geom_hline(yintercept=0, lty=2)+
  theme_bw() +
  theme(axis.text.x = element_text(color = 'black',size = 10),
        legend.position = "none",
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(color = 'black', size = 8),
        strip.background = element_rect(colour = NA, fill = NA))+
  facet_wrap(~group,ncol = 6)+ 
  geom_text_repel(data = five,label = five$gene, 
                  fontface = "italic", size = 3,
                  max.overlaps = Inf)+
  labs(x="LogP",y='log2FoldChange')


#-------------------------------------------------------------------------------
#其他个性化火山图1
setwd("D:\\KS项目\\公众号文章\\VIP视频3")
#挑选要显示的基因
gene_plot <- read.csv("df1_plot.csv",header = T, row.names = 1)#要显示的基因名列表

# genes <- c("A", "B", "C")
# gene_plot  = df[genes, ]


#画图
library(ggplot2)
library(ggrepel)
df = DEGs_sce
p = ggplot(df, aes(x=avg_log2FC, y=-log10(p_val_adj))) +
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
  geom_text_repel(data=gene_plot, aes(label=rownames(gene_plot)), color="black", size=3, fontface="italic", #标签设置，颜色、大小、字体、指示箭头设置
                  arrow = arrow(ends="first", length = unit(0.01, "npc")), box.padding = 0.2,
                  point.padding = 0.3, segment.color = 'black', segment.size = 0.3, force = 1, max.iter = 3e3,
                  max.overlaps = Inf)
  # geom_segment(aes(x = 1, y = 260,xend = 4.5,yend = 260),
  #              arrow = arrow(length = unit(0.07, "inch")),size = 1,
  #              color = "grey20")




# 使用cowplot的ggdraw和draw_plot函数来组合图形和其他元素
ggdraw(xlim = c(0, 1), ylim = c(0,1.1))+  # 设置绘图区域的界限
  draw_plot(p,x = 0, y =0) +  # 添加主图（热图）
  draw_line(x = c(0.55,0.75), 
            y = c(0.98,0.98),
            lineend = "round",
            size =1, col = "grey30",  # 添加箭头
            arrow=arrow(angle = 15, 
                        length = unit(0.1,"inches"),
                        type = "closed"))+
  draw_line(x = c(0.25,0.45), 
            y = c(0.98,0.98),
            lineend = "round",
            size =1, col = "grey30",  # 添加箭头
            arrow=arrow(angle = 15, 
                        length = unit(0.1,"inches"),
                        type = "closed",
                        ends="first"))+
  draw_text(text = "Tset Up-DEGs", size = 12,
            x = 0.88, y = 0.98,
            color="black",fontface = "italic")+
  draw_text(text = "CTL Up-DEGs", size = 12,
            x = 0.15, y = 0.98,
            color="black",fontface = "italic")



#-------------------------------------------------------------------------------
#其他个性化火山图2

library(ggplot2)
df = all_DEGs[[6]]
df$logp <-  -log10(df$padj)#将P转化为-logp

gene_plot <- read.csv("gene_plot.csv",header = T, row.names = 1)#要显示的基因名列表


ggplot(df,aes(log2FoldChange, logp))+
  geom_hline(yintercept = 1.30, linetype="dashed", color = "grey50", size=1)+  #添加y轴线
  geom_vline(xintercept= c(-1,1), linetype="dashed", color = "grey50", size=1)+
  geom_point(aes(size=logp, color= padj))+
  scale_color_gradientn(colors = rev(viridis(256)))+
  # scale_size_continuous(range = c(1,3))+
  theme_classic()+
  theme(panel.grid = element_blank(),
        axis.line = element_line(linewidth=1),
        axis.title = element_text(size=12))+
  guides(col = guide_colourbar(title = "-Log10_P-value"))+
  xlab("log2 (fold change)")+
  ylab("-log10 (padj)")+
  geom_text_repel(data=gene_plot, aes(label=rownames(gene_plot)), color="black", size=4, fontface="italic", #标签设置，颜色、大小、字体、指示箭头设置
                  arrow = arrow(ends="first", length = unit(0.01, "npc")), box.padding = 0.2,
                  point.padding = 0.3, segment.color = 'black', segment.size = 0.3, force = 1, max.iter = 3e3,
                  max.overlaps = Inf)


#-------------------------------------------------------------------------------
#其他个性化火山图3-倾斜

#单细胞
library(Seurat)
CEC_sce <- subset(sce, celltype=='CEC')
Idents(CEC_sce) <- "orig.ident"
avg.exp <- as.data.frame(log1p(AverageExpression(CEC_sce, verbose = FALSE)$RNA))
avg.exp$gene <- rownames(avg.exp)


avg.exp.sc <- avg.exp[rownames(DEGs_sce),]
exp <- cbind(DEGs_sce, avg.exp.sc)


exp_plot <- read.csv("exp_plot.csv", header = T, row.names = 1)


library(ggplot2)
p1 <- ggplot(exp, aes(HC, AEH)) + 
  geom_point(size=2, shape=16,color="grey")+
  geom_point(data = exp[exp$p_val_adj <0.01&(exp$avg_log2FC >0.5),], stroke = 0.5, size=2, shape=16, color="firebrick") + #将指定上调基因颜色定为红色，设置透明
  geom_point(data = exp[exp$p_val_adj <0.01&(exp$avg_log2FC < -0.5),], stroke = 0.5, size=2, shape=16,color="dodgerblue") + #将指定上调基因颜色定为蓝色，设置透明
  ggtitle("CEC cells")+
  theme_bw() + #下面就是ggplot主题修饰
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.border = element_rect(size=1, colour = "black")) +
  theme(axis.title =element_text(size = 14),axis.text =element_text(size = 10, color = "black"),
        plot.title =element_text(hjust = 0.5, size = 16))
  # geom_text_repel(data=exp_plot, aes(label=exp_plot$gene), color="black", size=4, fontface="italic", #标签设置，颜色、大小、字体、指示箭头设置
  #                 arrow = arrow(ends="first", length = unit(0.01, "npc")), box.padding = 0.2,
  #                 point.padding = 0.3, segment.color = 'black', segment.size = 0.3, force = 1, max.iter = 3e3,
  #                 max.overlaps = Inf)
  # 


LabelPoints(plot = p1, 
            points = exp_plot$gene, 
            repel = TRUE,
            xnudge=0.2,
            ynudge=0.4)



#bulk倾斜
FPKM <- read.csv('Bulk_FPKM.csv', header = T, row.names = 1)
df <- all_DEGs[[6]]

FPKM <- FPKM[,-c(1:7)]
FPKM <- FPKM+1
FPKM$R_avg <- log2(rowMeans(FPKM[,c(1:3)]))  
FPKM$sh_avg <- log2(rowMeans(FPKM[,c(4:7)]))  

FPKM <- FPKM[df$gene, ]
df$R_avg <- FPKM$R_avg 
df$sh_avg <- FPKM$sh_avg 


gene_plot <- read.csv("gene_plot.csv", header = T, row.names = 1)
gene_plot <- df[gene_plot$gene,]

#画图
library(ggplot2)
library(ggrepel)

ggplot(df, aes(x=sh_avg, y=R_avg)) +
  geom_point(stroke = 0.5, size=2, shape=16, color="grey",alpha =0.4)+
  geom_point(data = df[df$padj <0.05&(df$log2FoldChange >1),], stroke = 0.5, size=2, shape=16, color="red",alpha =0.4) + #将指定上调基因颜色定为红色，设置透明
  geom_point(data = df[df$padj <0.05&(df$log2FoldChange < -1),], stroke = 0.5, size=2, shape=16,color="blue",alpha =0.4) + #将指定上调基因颜色定为蓝色，设置透明
  geom_point(data = df[rownames(df) %in% rownames(gene_plot),], stroke = 0.5, size=4, shape=16,color="olivedrab3") + #要显示基因名的点设置突出颜色，点设置稍微大点
  labs(x = "sh_avg",y = "R_avg", title = "") + #标题横纵轴名称
  theme_bw() + #下面就是ggplot主题修饰
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.border = element_rect(size=1, colour = "black")) +
  theme(axis.title =element_text(size = 14),axis.text =element_text(size = 8, color = "black"),
        plot.title =element_text(hjust = 0.5, size = 16)) +
  theme(legend.position = "none") + #不要放置legend
  geom_text_repel(data=gene_plot, aes(label=gene), color="black", size=4, fontface="italic", #标签设置，颜色、大小、字体、指示箭头设置
                  arrow = arrow(ends="first", length = unit(0.01, "npc")), box.padding = 0.2,
                  point.padding = 0.3, segment.color = 'black', segment.size = 0.3, force = 1, max.iter = 3e3)


#-------------------------------------------------------------------------------
#其他个性化火山图4-分面

setwd("D:\\KS项目\\公众号文章\\VIP视频3\\双曲线")
df <- read.csv("双曲线山火图.csv",header = T)

#画图
library(ggplot2)
library(ggrepel)
ggplot(df, aes(x=LOGFC, y=-log10(Padj))) +
  geom_point(shape=16, size=2, color="grey10")+
  geom_point_rast(data = df[df$Padj <0.05&(df$LOGFC >1),], stroke = 0.5, size=2, shape=16, color="firebrick") + 
  geom_point_rast(data = df[df$Padj <0.05&(df$LOGFC < -1),], stroke = 0.5, size=2, shape=16,color="dodgerblue")+
  labs(x = "Log2 fold change",y = "-Log10(Padj)", title = "") + 
  theme_classic(base_size = 14) +
  theme(legend.position = "none",
        axis.text =element_text(size = 14, color = "black"))


gene_label <- read.csv("genes_label.csv", header = T)



ggplot(df, aes(x=LOGFC, y=-log10(Padj))) +
  geom_rect(aes(xmin=-Inf,
                xmax=-0.25,
                ymin=1,
                ymax=Inf),
            fill=alpha("grey80",0.2),color='grey90')+
  # geom_rect(aes(xmin=-1,
  #               xmax=1,
  #               ymin=1,
  #               ymax=Inf),
  #           fill='blanchedalmond',color='grey90')+
  geom_rect(aes(xmin=1,
                xmax=Inf,
                ymin=1,
                ymax=Inf),
            fill="grey80",color='grey90')+
  geom_point(shape=16, size=2, color="grey10")+
  geom_point_rast(data = df[df$Padj <0.05&(df$LOGFC >1),], stroke = 0.5, size=2, shape=16, color="firebrick") + 
  geom_point_rast(data = df[df$Padj <0.05&(df$LOGFC < -1),], stroke = 0.5, size=2, shape=16,color="dodgerblue")+
  labs(x = "Log2 fold change",y = "-Log10(Padj)", title = "") + 
  theme_classic(base_size = 14) +
  theme(legend.position = "none",
        axis.text =element_text(size = 14, color = "black"))+
  geom_text_repel(data=gene_label, aes(label=gene), color="black", size=3, fontface="bold", 
                  point.padding = 0.3, segment.color = 'black', segment.size = 0.3, force = 1, max.iter = 3e3)





#-------------------------------------------------------------------------------
#其他个性化火山图5-双曲线

df <- read.csv("双曲线山火图.csv",header = T)


#双曲线构建
a = seq(0.001,5,0.001)
y=1/(a) + (-log10(0.05))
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
             stroke = 0.5, size=datadown$LOGFC, 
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



#---lable排列整齐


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
  xlim(-6,6)+
  geom_text_repel(data=dataup, aes(label=gene), color="black", size=4, fontface="italic", #标签设置，颜色、大小、字体、指示箭头设置
                  point.padding = 0.3, segment.color = 'black', segment.size = 1, force = 1, max.iter = 3e3,
                  segment.linetype=3,
                  segment.alpha = 0.5,
                  nudge_x = 6 - dataup$LOGFC, 
                  direction = "y", 
                  hjust = 0)+
  geom_text_repel(data=datadown, aes(label=gene), color="black", size=4, fontface="italic", #标签设置，颜色、大小、字体、指示箭头设置
                  point.padding = 0.3, segment.color = 'black', segment.size = 1, force = 1, max.iter = 3e3,
                  segment.linetype=3,
                  segment.alpha = 0.5,
                  nudge_x = -6 - datadown$LOGFC, 
                  direction = "y", 
                  hjust = 0)








