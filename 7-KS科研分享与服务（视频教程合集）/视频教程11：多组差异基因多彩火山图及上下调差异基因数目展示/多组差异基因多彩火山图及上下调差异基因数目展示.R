library(Seurat)
library(ggplot2)

table(human_data$celltype)
human_data <- subset(human_data, celltype=="Mast", invert=T)
human_data$sex <- sample(c("M", "F"), nrow(human_data), replace = TRUE)

table(human_data$sex, human_data$group)
# BM  GM
# F 609 350
# M 600 358
table(human_data$sex, human_data$celltype)
# Macrophage T cell mDC Neutrophil Mast
# F        565    163 130        101    0
# M        569    183 115         91    0



celltypes <- c("Macrophage","T cell","mDC","Neutrophil")
#分别提取两组数据
F_data <- subset(human_data, sex=="F")
M_data <- subset(human_data, sex=="M")

#=========================================================================================
# Female组的celltype差异基因以及作图
#=========================================================================================
#不同性别celltype差异基因
table(F_data$group)
# BM  GM 
# 609 350

DEGs_F <- list()

for (i in 1:length(celltypes)) {
  
  sce <- subset(F_data, celltype==celltypes[i])
  degs <- FindMarkers(sce, group.by="group",
                      ident.1="GM",ident.2="BM",
                      logfc.threshold = 0.25, min.pct=0.25)
  degs$celltype <- celltypes[i]
  degs$gene <- rownames(degs)
  DEGs_F[[i]] <- degs
}

DEGs_F_all <- do.call(rbind, DEGs_F)
DEGs_F_all$logP <- -log10(DEGs_F_all$p_val_adj)

# DEGs_F_all <- DEGs_F_all[which(DEGs_F_all$p_val_adj<=0.05 & avg_log2FC>=0.5),]

DEGs_F_all$group <- "no"
DEGs_F_all$group <- ifelse(DEGs_F_all$avg_log2FC>0,"up","down")




###plot

###Volcano plot
library(ggrastr)
library(ggrepel)
p1 = ggplot(DEGs_F_all, aes(x=avg_log2FC, y=logP)) +
  geom_point_rast(aes(color=celltype))+
  scale_color_manual(values = c("#1F8A42","#272F6F","#EF7E30","firebrick"))+
  # geom_point_rast(data = subset(DEGs_F_all, celltype=='Macrophage'), stroke = 0.5, size=2, shape=16, color="#1F8A42") +
  # geom_point_rast(data = subset(DEGs_F_all, celltype=='T cell'), stroke = 0.5, size=2, shape=16, color="firebrick")+
  # geom_point_rast(data = subset(DEGs_F_all, celltype=='mDC'), stroke = 0.5, size=2, shape=16, color="#272F6F")+
  # geom_point_rast(data = subset(DEGs_F_all, celltype=='Neutrophil'), stroke = 0.5, size=2, shape=16, color="#EF7E30")+
  labs(x = "Log2(fold change)",y = "-Log10(padj)") +
  theme_classic() +
  theme(axis.title =element_text(size = 12),
        axis.text =element_text(size = 12, color = "black"),
        plot.title =element_text(hjust = 0.5, size = 12)) +
  geom_text_repel(data = DEGs_F_all[c("FXYD5","RPS17","PON2","IGFBP7","BARX1"),],
                  aes(label= gene), color="black", size=3, fontface="italic")



###DEGs number bar

F_degs_num <- table(DEGs_F_all$celltype, DEGs_F_all$group) %>% as.data.frame()
F_degs_num$Group <- paste0(F_degs_num$Var1,F_degs_num$Var2)
F_degs_num$num <- ifelse(F_degs_num$Var2=="up",F_degs_num$Freq, -1*F_degs_num$Freq)

p2 = ggplot(F_degs_num, aes(x = Group, y = num, fill=Var1)) + 
  geom_bar(stat = "identity")+
  geom_text(aes(label = Freq), vjust = -0.5, size=3)+
  theme_classic()+
  theme(axis.title.x = element_blank(),
        legend.position = "none",
        axis.text.x = element_blank(),
        axis.line.x = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5, size=12))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.2)))+
  labs(y="Number of DEGs")+
  scale_fill_manual(values = c("#1F8A42","#272F6F","#EF7E30","firebrick"))+
  ggtitle("Female")



library(deeptime)
ggarrange2(p2, p1,nrow = 2,heights=c(0.4,1))


#=========================================================================================
# Male组的celltype差异基因以及作图
#=========================================================================================
#将上面的步骤再来一遍

DEGs_M <- list()

for (i in 1:length(celltypes)) {
  
  sce <- subset(M_data, celltype==celltypes[i])
  degs <- FindMarkers(sce, group.by="group",
                      ident.1="GM",ident.2="BM",
                      logfc.threshold = 0.25, min.pct=0.25)
  degs$celltype <- celltypes[i]
  degs$gene <- rownames(degs)
  DEGs_M[[i]] <- degs
}

DEGs_M_all <- do.call(rbind, DEGs_M)
DEGs_M_all$logP <- -log10(DEGs_M_all$p_val_adj)
DEGs_M_all$group <- "no"
DEGs_M_all$group <- ifelse(DEGs_M_all$avg_log2FC>0,"up","down")



###plot

###Volcano plot
library(ggrastr)
library(ggrepel)
p3 = ggplot(DEGs_M_all, aes(x=avg_log2FC, y=logP)) +
  scale_color_manual(values = c("#1F8A42","#272F6F","#EF7E30","firebrick"))+
  # geom_point_rast(data = subset(DEGs_M_all, celltype=='Macrophage'), stroke = 0.5, size=2, shape=16, color="#1F8A42") +
  # geom_point_rast(data = subset(DEGs_M_all, celltype=='T cell'), stroke = 0.5, size=2, shape=16, color="firebrick")+
  # geom_point_rast(data = subset(DEGs_M_all, celltype=='mDC'), stroke = 0.5, size=2, shape=16, color="#272F6F")+
  # geom_point_rast(data = subset(DEGs_M_all, celltype=='Neutrophil'), stroke = 0.5, size=2, shape=16, color="#EF7E30")+
  labs(x = "Log2(fold change)",y = "-Log10(padj)") +
  theme_classic() +
  theme(axis.title =element_text(size = 12),
        axis.text =element_text(size = 12, color = "black"),
        plot.title =element_text(hjust = 0.5, size = 12)) +
  geom_text_repel(data = DEGs_M_all[c("FXYD5","RPS17","PON2","IGFBP7","BARX1"),],
                  aes(label= gene), color="black", size=3, fontface="italic")

###DEGs number bar

M_degs_num <- table(DEGs_M_all$celltype, DEGs_M_all$group) %>% as.data.frame()
M_degs_num$Group <- paste0(M_degs_num$Var1,M_degs_num$Var2)
M_degs_num$num <- ifelse(M_degs_num$Var2=="up",M_degs_num$Freq, -1*M_degs_num$Freq)

p4 = ggplot(M_degs_num, aes(x = Group, y = num, fill=Var1)) + 
  geom_bar(stat = "identity")+
  geom_text(aes(label = Freq), vjust = -0.5, size=3)+
  theme_classic()+
  theme(axis.title.x = element_blank(),
        legend.position = "none",
        axis.text.x = element_blank(),
        axis.line.x = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5, size=12))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.2)))+
  labs(y="Number of DEGs")+
  scale_fill_manual(values = c("#1F8A42","#272F6F","#EF7E30","firebrick"))+
  ggtitle("Male")



library(deeptime)
ggarrange2(p4, p3,nrow = 2,heights=c(0.4,1))
