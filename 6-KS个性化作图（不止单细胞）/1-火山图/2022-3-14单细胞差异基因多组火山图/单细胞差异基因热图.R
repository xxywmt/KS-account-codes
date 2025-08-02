#----------------------差异基因分析及可视化-------------------------------
DimPlot(object = Macrodata,label = T,pt.size = 1)+
  labs(x = "UMAP1", y = "UMAP2",title = 'celltype') + 
  theme(legend.position = c(14,0),
        legend.justification = c(0,1),
        panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))
#DEGs
Immune <- subset(Macrodata, celltype=="Immune")
diff_Immune <- FindMarkers(Immune, min.pct = 0.25, 
                           logfc.threshold = 0.25,
                           group.by = "group",
                           ident.1 ="GM",
                           ident.2="BM")


BiocManager::install('EnhancedVolcano')
library(EnhancedVolcano)
EnhancedVolcano(diff_Fibroblast,
                lab = rownames(diff_Fibroblast),
                x = 'avg_log2FC',
                y = 'p_val_adj',
                pCutoff = 0.05,
                FCcutoff = 0.5,
                pointSize = 3.0,
                labSize = 6.0,
                title = 'diff_Fibroblast')

#Endothelial  Fibroblast      Immune  Epithelial       Other 


diff_Immune$celltype <- "Immune"
diff_cell<-rbind(diff_Endothelial,diff_Epithelial,diff_Fibroblast,diff_Immune)
diff_cell$GENE <- rownames(diff_cell)
head(diff_cell)

#显著性
diff_cell$label <- ifelse(diff_cell$p_val_adj<0.01,"adjust P-val<0.01","adjust P-val>=0.01")
top10_Epithelial <- filter(diff_cell,celltype=="Epithelial") %>% 
  distinct(GENE,.keep_all = T) %>% 
  top_n(10,abs(avg_log2FC))

top10 <- rbind(top10_Endothelial,top10_Epithelial,top10_Fibroblast,top10_Immune)
diff_cell$size <- case_when(!(diff_cell$GENE %in% top10$GENE)~ 1,
                            diff_cell$GENE %in% top10$GENE ~ 2)

#提取非Top10的基因表格；
dt <- filter(diff_cell,size==1)
head(dt)


p <- ggplot()+
  geom_jitter(data = dt,
              aes(x = celltype, y = avg_log2FC, color = label),
              size = 0.85,
              width =0.4)+
  geom_jitter(data = top10,
              aes(x = celltype, y = avg_log2FC, color = label),
              size = 1,
              width =0.4)


#根据图p中log2FC区间确定背景柱长度：
dfbar<-data.frame(x=c("Endothelial","Epithelial","Fibroblast","Immune"),
                  y=c(4.5,4,3.8,3.8))
dfbar1<-data.frame(x=c("Endothelial","Epithelial","Fibroblast","Immune"),
                   y=c(-6,-5.5,-5.5,-5))
#绘制背景柱：
p1 <- ggplot()+
  geom_col(data = dfbar,
           mapping = aes(x = x,y = y),
           fill = "#dcdcdc",alpha = 0.6)+
  geom_col(data = dfbar1,
           mapping = aes(x = x,y = y),
           fill = "#dcdcdc",alpha = 0.6)



p2 <- ggplot()+
  geom_col(data = dfbar,
           mapping = aes(x = x,y = y),
           fill = "#dcdcdc",alpha = 0.6)+
  geom_col(data = dfbar1,
           mapping = aes(x = x,y = y),
           fill = "#dcdcdc",alpha = 0.6)+
  geom_jitter(data = dt,
              aes(x = celltype, y = avg_log2FC, color = label),
              size = 0.85,
              width =0.4)+
  geom_jitter(data = top10,
              aes(x = celltype, y = avg_log2FC, color = label),
              size = 1,
              width =0.4)


#添加X轴的cluster色块标签：
dfcol<-data.frame(x=c("Endothelial","Epithelial","Fibroblast","Immune"),
                  y=0,
                  label=c("Endothelial","Epithelial","Fibroblast","Immune"))
mycol <- c("#E64B357F","#00A0877F","#3Hallmarker4887F","#F39B7F7F")
p3 <- p2 + geom_tile(data = dfcol,
                     aes(x=x,y=y),
                     height=0.8,
                     color = "black",
                     fill = mycol,
                     alpha = 0.6,
                     show.legend = F)
p3


library(ggrepel)
#给每个Cluster差异表达前Top10基因加上标签：
p4 <- p2 + geom_tile(data = dfcol,
                     aes(x=x,y=y),
                     height=0.8,
                     color = "black",
                     fill = mycol,
                     alpha = 0.6,
                     show.legend = F)+
  geom_text_repel(
    data=top10,
    aes(x=celltype,y=avg_log2FC,label=GENE),
    size =3,
    arrow = arrow(length = unit(0.008, "npc"),
                  type = "open", ends = "last")
  )
p4




p5 <- p4 +
  scale_color_manual(name=NULL,
                     values = c("red","black"))
p5



p6 <- p5+
  labs(x="celltype",y="avg_log2FC")+
  geom_text(data=dfcol,
            aes(x=x,y=y,label=label),
            size =3,
            color ="white")
p6



p7 <- p4 +
  scale_color_manual(name=NULL,
                     values = c("red","grey"))+
  labs(x="celltype",y="avg_log2FC")+
  geom_text(data=dfcol,
            aes(x=x,y=y,label=label),
            size =4,
            color ="white")+
  theme_minimal()+
  theme(
    axis.title = element_text(size = 12,
                              color = "black",
                              face = "bold"),
    axis.line.y = element_line(color = "black",
                               size = 0.8),
    axis.line.x = element_blank(),
    axis.text.x = element_blank(),
    panel.grid = element_blank(),
    legend.position = "top",
    legend.direction = "vertical",
    legend.justification = c(1,0),
    legend.text = element_text(size = 12)
  )
p7