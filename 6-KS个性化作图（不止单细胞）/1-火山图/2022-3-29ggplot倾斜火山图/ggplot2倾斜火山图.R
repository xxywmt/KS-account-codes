
df <- find_diff_genes(dataset = sce, 
                      clusters = as.character(0),
                      comparison = c("group", "CTCL", "Normal"),
                      logfc.threshold = 0,   
                      min.cells.group = 1)   

#####################################################################################################
Idents(scRNAdata) <- "seurat_clusters"
sce <- subset(scRNAdata, idents = "0")
Idents(sce) <- "group"
avg.exp <- as.data.frame(log1p(AverageExpression(sce, verbose = FALSE)$RNA))
avg.exp$gene <- rownames(avg.exp)


sc <- df$feature
sc <- as.character(sc)
avg.exp.sc <- avg.exp[sc, ]

exp <- cbind(df, avg.exp.sc)
# 标签
genes.to.label = c("SPRR1B", "KRT17","AKR1B10","HLA-DRA","KRT5",   "NAPRT",  "CARHSP1" ,
                   "CXCL1",  "GPX1",   "TCN1", "GUK1",   "ETHE1",  "H2AFJ" , 
                   "RPL41", "RPL39", "TM4SF1", "RPS10",
                   "IRF6",   "KLF6",   "FOS",    "KLF4",   "MT1X",   "HES1",   "SERPINB2")




library(ggplot2)
p1 <- ggplot(exp, aes(CTCL, Normal)) + 
  geom_point(size=2, shape=16,color="grey")+
  geom_point(data = exp[exp$p_val_adj <0.01&(exp$avg_log2FC >1),], stroke = 0.5, size=2, shape=16, color="firebrick") + #将指定上调基因颜色定为红色，设置透明
  geom_point(data = exp[exp$p_val_adj <0.01&(exp$avg_log2FC < -1),], stroke = 0.5, size=2, shape=16,color="dodgerblue") + #将指定上调基因颜色定为蓝色，设置透明
  ggtitle("CD4+ T cell")+
  theme_bw() + #下面就是ggplot主题修饰
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.border = element_rect(size=1, colour = "black")) +
  theme(axis.title =element_text(size = 14),axis.text =element_text(size = 10, color = "black"),
        plot.title =element_text(hjust = 0.5, size = 16))

LabelPoints(plot = p1, 
            points = genes.to.label, 
            repel = TRUE,
            xnudge=0.2,
            ynudge=0.4)

plot(x=c(1,2,3,4,5,6,7),y=c(2,1,3,4,5,6,2),
     labels(x="A"))

