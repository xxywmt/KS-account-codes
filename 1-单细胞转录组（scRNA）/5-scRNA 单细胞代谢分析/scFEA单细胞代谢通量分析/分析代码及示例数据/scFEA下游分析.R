
setwd("/home/tq_ziv/data_analysis/scFEA/")
load("~/data_analysis/scFEA/adj_scRNA.RData")

#=========================scFEA downstream analysis===========================
#-----------------------------------------------------------------------------
#1、热图展示celltype每组中的代谢flux差异

library(Seurat)
library(dplyr)


adj_flux <- read.csv("./scFEA/output/adj_flux.csv",row.names = 1)
rownames(adj_flux) <- gsub("\\.", "-", rownames(adj_flux))

#cell注释
adj_scRNA$group_cells <- paste0(adj_scRNA$orig.ident,"_",adj_scRNA$celltype)
cell_anno <- data.frame(cellid=rownames(adj_scRNA@meta.data),
                        group_cells=adj_scRNA$group_cells)

cell_anno <- cell_anno[order(cell_anno$group_cells),]
adj_flux <- adj_flux[cell_anno$cellid,]


#计算每组的代谢通量平均值
df_averages <- adj_flux %>%
  group_by(group = cell_anno$group_cells) %>%
  summarise_all(mean, na.rm = TRUE) %>%
  select(-group)

rownames(df_averages) <- unique(cell_anno$group_cells)
df_averages <- t(df_averages)%>% as.data.frame()


#挑选感兴趣的celltype可视化热图

df_flux <- df_averages[,c("HC_scRNA_Fib","AA_scRNA_Fib","SD_scRNA_Fib",
                          "HC_scRNA_Endo","AA_scRNA_Endo","SD_scRNA_Endo",
                          "HC_scRNA_APCs","AA_scRNA_APCs","SD_scRNA_APCs",
                          "HC_scRNA_Tcell","AA_scRNA_Tcell","SD_scRNA_Tcell",
                          "HC_scRNA_LY","AA_scRNA_LY","SD_scRNA_LY",
                          "HC_scRNA_Ker","AA_scRNA_Ker","SD_scRNA_Ker")]


colnames(df_flux) <- c("HC_Fib","AA_Fib","SD_Fib",
                       "HC_Endo","AA_Endo","SD_Endo",
                       "HC_APCs","AA_APCs","SD_APCs",
                       "HC_Tcell","AA_Tcell","SD_Tcell",
                       "HC_LY","AA_LY","SD_LY",
                       "HC_Ker","AA_Ker","SD_Ker")



#删掉标准差为0的行
df_flux = df_flux[apply(df_flux, 1, function(x) sd(x)!=0),]


library(pheatmap)
df_flux[is.na(df_flux)] <- 0

pheatmap::pheatmap(df_flux, cluster_cols = F, cluster_rows = T,
                   show_rownames = F, scale = "row",
                   colorRampPalette(c("#2166AC",'#478ABF','#90C0DC', "white",'#EF8C65','#CF4F45',"#B2182B"))(100),
                   border=F,heatmap_legend_param = list(title="Flux"),
                   fontsize_col=8,
                   treeheight_row=20)


#做一下注释----------------------------------------------------------------------
#列注释
annotation_col = data.frame(
  celltype = c(rep("Fib",3),rep("Endo",3),rep("APCs",3),rep("Tcell",3),rep("LY",3),rep("Ker",3)),
  sample = c(rep(c("HC","AA","SD"), 6)))
row.names(annotation_col) <- colnames(df_flux)



#Module注释
human_moduleInfo <- read.csv("scFEA.human.moduleinfo.csv", header = T, row.names = 1)

#行注释
annotation_row = human_moduleInfo[rownames(df_flux),]
annotation_row  = as.data.frame(annotation_row[,c("SM_anno")])
rownames(annotation_row) = rownames(df_flux)
colnames(annotation_row) = c("SM_anno")


#注释color
cellcolor <- c('#66C5CC', '#F6CF71', '#F89C74', '#DCB0F2', '#87C55F','#FE88B1')
names(cellcolor) <- c("Fib","Endo","APCs","Tcell","LY","Ker")

groupcolor <- c('#e0f3db','#ccebc5','#a8ddb5')
names(groupcolor) <- c("HC","AA","SD")

modulecolor <- c("#20B2AA","#FFA500","#9370DB","#98FB98","#F08080","#1E90FF","#FFFF00",
                          "#808000","#FF00FF","#FA8072","#800080","#87CEEB","#40E0D0","#5F9EA0",
                          "#008B8B","#FFE4B5","#228B22","#4682B4","#32CD32","#F0E68C","#FFFFE0",
                          "#FF6347")
                          
names(modulecolor) <- unique(annotation_row$SM_anno)

ann_colors <- list(celltype=cellcolor, sample= groupcolor, SM_anno=modulecolor) #颜色设置


#plot
pheatmap::pheatmap(df_flux, scale = "row",show_rownames = F,#不显示行名
                   show_colnames = T,#不显示列名
                   cluster_cols = F, cluster_rows = T,
                   col = colorRampPalette(c("#2166AC",'#478ABF','#90C0DC', "white",'#EF8C65','#CF4F45',"#B2182B"))(100),
                   annotation_col = annotation_col, #列注释信息
                   annotation_row = annotation_row,#行注释信息
                   annotation_names_row = F,#不显示行注释信息
                   annotation_names_col = F ,#不显示列注释信息
                   column_title = NULL,#不显示列标题
                   row_title = NULL,
                   fontsize_col=8,
                   treeheight_row=20,
                   heatmap_legend_param = list(title="Flux"),
                   annotation_colors = ann_colors)


#标注感兴趣的module----------------------------------------------------------------------
#我们标注module和代谢产物
colnames(human_moduleInfo)
human_moduleInfo$module_name <- paste0(human_moduleInfo$Module_id,": ",
                                       human_moduleInfo$Compound_IN_name,
                                       "_", human_moduleInfo$Compound_OUT_name)
# write.csv(human_moduleInfo, file = 'scFEA_human_moduleInfo.csv')

select_moduleInfo = human_moduleInfo[rownames(df_flux),]

#替换flux的行名
df_flux_new <- df_flux
rownames(df_flux_new) <- select_moduleInfo$module_name

#注释的名字也要变
row.names(annotation_col) <- colnames(df_flux_new)
rownames(annotation_row) = rownames(df_flux_new)


#指示关键或者感兴趣的module
modules <- c("M_96: Valine_in_Valine",
             "M_97: Isoleucine_in_Isoleucine",
             "M_84: Threonine_in_Threonine",
             "M_95: phenylalanine_in_phenylalanine",
             "M_14: Pyruvate_Oxaloacetate",
             "M_63: Arginine_Ornithine",
             "M_9: 2OG_Succinyl-CoA",
             "M_106: Glucose_Glucose-6-phosphate",
             "M_24: Glutathione_Glycine + Cysteine",
             "M_87: Pyrimidine_in_Pyrimidine",
             "M_49: Glutamate_GABA",
             "M_41: Aspartate_B-Alanine",
             "M_68: Proline_Glyoxylate + pyruvate",
             "M_37: Aspartate_Aspartate-OUT",
             "M_44: B-Alanine_Acetyl-CoA",
             "M_161: dCDP_dCTP",
             "M_162: dUMP_Deoxyuridine",
             "M_50: GABA_Succinate",
             "M_107: Glucose-6-phosphate_UDP-N-acetylglucosamine",
             "M_109: Glucose-1-phosphate_UDP-glucuronic acid")


# pdf("./3-anno-celltypeFlux.pdf", width = 10, height = 10)
ht1 = pheatmap::pheatmap(df_flux_new, scale = "row",show_rownames = T,#不显示行名
                         show_colnames = T,#不显示列名
                         cluster_cols = F, cluster_rows = T,
                         col = colorRampPalette(c("#2166AC",'#478ABF','#90C0DC', "white",'#EF8C65','#CF4F45',"#B2182B"))(100),
                         annotation_col = annotation_col, #列注释信息
                         annotation_row = annotation_row,#行注释信息
                         annotation_names_row = F,#不显示行注释信息
                         annotation_names_col = F ,#不显示列注释信息
                         column_title = NULL,#不显示列标题
                         row_title = NULL,
                         fontsize_col=8,
                         treeheight_row=20,
                         heatmap_legend_param = list(title="Flux"),
                         annotation_colors = ann_colors)

add.flag(ht1, kept.labels = modules, repel.degree = 0.05)



#-----------------------------------------------------------------------------
#2、读入flux文件，添加到seurat

adj_flux <- read.csv("./scFEA/output/adj_flux.csv",row.names = 1)
rownames(adj_flux) <- gsub("\\.", "-", rownames(adj_flux))

#这里相当于将一个flux矩阵构建seurat，每个代谢module就是研究对象
predFlux <- t(data.matrix(adj_flux))
adj_scRNA[["FLUX"]] <- CreateAssayObject(counts = predFlux)

#官方将metabolic flux进行了降维聚类
#我认为这个操作毫无意义，一共170个左右的module
#相似的聚类没什么作用
DefaultAssay(adj_scRNA) <- 'FLUX'


#所有，我们不如直接看看关注的代谢module在不同处理之间的差异
library(ggplot2)
FeaturePlot(adj_scRNA, features = "M-23", split.by = "orig.ident",pt.size = 0.1, min.cutoff = 0) &
  theme_bw()&
  theme(legend.margin = margin(-0.2,-0.2,0,-0.3,'cm'),#legend边缘
        legend.key.height = unit(1,'cm'),#lehend高度
        legend.key.width = unit(0.2,'cm'))&
  scale_color_gradientn(colours = c('#5749a0', '#0f7ab0', '#00bbb1',
                                             '#bef0b0', '#fdf4af', '#f9b64b',
                                             '#ec840e', '#ca443d', '#a51a49'), #连续形legend颜色设置
                                             guide = guide_colorbar(frame.colour = "black", #legend边框
                                                                    ticks.colour = NA))

#也可以使用气泡图展示
#例如我们展示Fib的flux

Fib <- subset(adj_scRNA, celltype=="Fib")

#Dotplot作图、调整顺序
Idents(Fib) <- "orig.ident"
cluster.order <- c("HC_scRNA","AA_scRNA","SD_scRNA")
Idents(Fib) <- factor(Idents(Fib), levels= cluster.order)

#随意指定的marker，只为作图，没有参考意义
Module <- c("M-41","M-9","M-14",
            "M-87","M-95","M-63",
            "M-107","M-109","M-106",
            "M-162","M-50")

DotPlot(Fib, features = Module,cols = c("RdYlBu")) + 
  geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
  guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) + 
  RotatedAxis() +
  theme(
    panel.background = element_blank(),
    panel.border = element_rect(fill = NA),
    panel.grid.major.x = element_line(color = "grey80"),
    panel.grid.major.y = element_line(color = "grey80"),
    axis.title = element_blank())+
  coord_flip()


#修改下module标签注释，显示代谢物
human_moduleInfo <- read.csv("scFEA.human.moduleinfo.csv", header = T, row.names = 1)
#这里需要注意一下，在creatseuratobj的时候，代谢Moudle的名字“-”变成了“_”。
#注意这个变化
Fib_module <- human_moduleInfo[c("M_41","M_9","M_14",
                                 "M_87","M_95","M_63",
                                 "M_107","M_109","M_106",
                                 "M_162","M_50"),]

Fib_module$M_name <- paste0(Fib_module$Module_id, ": ",Fib_module$Compound_IN_name,"_",Fib_module$Compound_OUT_name)

#plot
DotPlot(Fib, features = Module,cols = c("RdYlBu")) + 
  geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
  guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) + 
  RotatedAxis() +
  theme(
    panel.background = element_blank(),
    panel.border = element_rect(fill = NA),
    panel.grid.major.x = element_line(color = "grey80"),
    panel.grid.major.y = element_line(color = "grey80"),
    axis.title = element_blank())+
  scale_x_discrete(labels=Fib_module$M_name)+#修改标签
  scale_y_discrete(labels=c("HC","AA","SD"))+
  coord_flip()



#3、差异分析（火山图展示）
#我们关注每种celltype中，不同组的代谢通量差异
#我们选择感兴趣的celltype进行分析展示即可
#我这里因为有三组，我示例只分析SD和HC之间的差异
#既然是seurat的形式，那么就可以使用FindMarkers进行差异分析了

DEG_FLUX <- list()

Idents(adj_scRNA) = 'celltype'
cells <- c("Endo","Ker","Fib","Musc")

for (i in 1:length(cells)){
  
  obj = subset(adj_scRNA, idents = cells[i])
  Idents(obj)='orig.ident'
  
  # 差异分析
  
  module_deg = FindMarkers(obj, ident.1="SD_scRNA", 
                           ident.2="HC_scRNA",
                           test.use = "LR",
                           min.cells.group = 1,
                           min.cells.feature = 1,
                           min.pct = 0,
                           logfc.threshold = 0)
  
  #设置一下module name，使其于注释对应
  rownames(module_deg) <-  gsub("-", "_", rownames(module_deg))
  module_deg$MN <- rownames(module_deg)
  
  module_deg <- module_deg[human_moduleInfo$Module_id, ]
  module_deg <- cbind(module_deg, human_moduleInfo)
  
  DEG_FLUX[[i]] <- module_deg
  names(DEG_FLUX)[i] <- cells[i]
  
}


#修改下in-out产物之间的连接线，使其好辩认
#我们用箭头连接字符，"\u2192"表示→
Endo <- DEG_FLUX[[1]]
Endo$M_name <- paste(Endo$Compound_IN_name,"\u2192",Endo$Compound_OUT_name)

Ker <- DEG_FLUX[[2]]
Ker$M_name <- paste(Ker$Compound_IN_name,"\u2192",Ker$Compound_OUT_name)

Fib <- DEG_FLUX[[3]]
Fib$M_name <- paste(Fib$Compound_IN_name,"\u2192",Fib$Compound_OUT_name)

Musc <- DEG_FLUX[[4]]
Musc$M_name <- paste(Musc$Compound_IN_name,"\u2192",Musc$Compound_OUT_name)


#Volcano plot

DEG_FLUX <- list(Endo,Ker,Fib,Musc)
names(DEG_FLUX) <- c("Endo","Ker","Fib","Musc")

#代谢flux添加细胞及分组信息
adj_flux$celltype <- adj_scRNA$celltype
adj_flux$group <- adj_scRNA$orig.ident


# 计算Cohen's d函数
cohens_d <- function(x, y) {
  pooled_std <- sqrt(((length(x)-1) * var(x) + (length(y)-1) * var(y)) / (length(x) + length(y) - 2))
  return ((mean(x) - mean(y)) / pooled_std)
}


#计算cohens_d
#Cohen's d 的值可以用来衡量两组数据之间的效应量大小。通常情况下,Cohen's d 的值约为 0.2 表示小效应,约为 0.5 表示中等效应,约为 0.8 表示大效应

for (i in 1:length(DEG_FLUX)) {
  #提取celltype flux
  cells_flux <- adj_flux[adj_flux$celltype == names(DEG_FLUX)[i], ]
  cells_SD <- rownames(cells_flux)[cells_flux$group == "SD_scRNA"]
  cells_HC <- rownames(cells_flux)[cells_flux$group == "HC_scRNA"]
  
  df <- as.data.frame(t(cells_flux))
  df <- df[-c(169,170),]
  
  df_SD <- df[,cells_SD]
  df_HC <- df[,cells_HC]
  
  
  for (flux_id in rownames(DEG_FLUX[[i]])) {
    A <- as.numeric(df_SD[flux_id, ])
    B <- as.numeric(df_HC[flux_id, ])
    c_d <- cohens_d(A, B)
    DEG_FLUX[[i]][flux_id, 'cohens_d'] <- c_d
  }
  
}


#作图就和普通火山图一样，只不过将横坐标调整为计算的cohens_d
#我们可以这样展示自己的结果
#展示关注的代谢通路，然后在图中标注显著的代谢module

#plot
#画图
library(ggplot2)
library(ggrepel)
library(cowplot)

p = ggplot(DEG_FLUX[[4]], aes(x=cohens_d, y=-log10(p_val_adj))) +
  geom_hline(aes(yintercept=1.3), color = "#999999", linetype="dashed", size=1) +#添加横线
  geom_vline(aes(xintercept=0), color = "#999999", linetype="dashed", size=1) + #添加纵线
  geom_point(size=2,color="grey80")+
  geom_point(data = DEG_FLUX[[4]][DEG_FLUX[[4]]$SM_anno=="Glycolysis_TCA_cycle",], stroke = 0.5, size=2, shape=16, color="#B51F29") + #将指定上调基因颜色定为红色，设置透明
  labs(x = "Cohen's D",y = "-Log10(P-value)", title = "") + #标题横纵轴名称
  theme_bw() + #下面就是ggplot主题修饰
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.border = element_rect(size=1, colour = "black"),
        axis.title =element_text(size = 14),axis.text =element_text(size = 8, color = "black"),
        plot.title =element_text(hjust = 0.5, size = 12)) +
  theme(plot.margin=unit(c(0, 1, 2, 1),'cm'))+
  geom_text_repel(data=DEG_FLUX[[4]][DEG_FLUX[[4]]$SM_anno=="Glycolysis_TCA_cycle" & DEG_FLUX[[4]]$p_val_adj<=0.05 & abs(DEG_FLUX[[4]]$cohens_d)>0.2, ], 
                  aes(label=M_name), color="black", size=4, 
                  arrow = arrow(ends="first", length = unit(0.01, "npc")), box.padding = 0.2,
                  point.padding = 0.3, segment.color = 'black', segment.size = 0.3, force = 1, max.iter = 3e3,
                  max.overlaps = Inf)+
  ggtitle("Fib SD vs HC\nGlycolysis_TCA_cycle")



# 使用cowplot的ggdraw和draw_plot函数来组合图形和其他元素
ggdraw(xlim = c(0, 1), ylim = c(0,1.1))+  # 设置绘图区域的界限
  draw_plot(p,x = 0, y =0) +  
  draw_line(x = c(0.55,0.75), 
            y = c(0.1,0.1),
            lineend = "round",
            size =1, col = "#B51F29",  # 添加箭头
            arrow=arrow(angle = 15, 
                        length = unit(0.1,"inches"),
                        type = "closed"))+
  draw_line(x = c(0.25,0.45), 
            y = c(0.1,0.1),
            lineend = "round",
            size =1, col = "#006699",  # 添加箭头
            arrow=arrow(angle = 15, 
                        length = unit(0.1,"inches"),
                        type = "closed",
                        ends="first"))+
  draw_text(text = "Activate in SD", size = 12,
            x = 0.88, y = 0.1,
            color="black",fontface = "italic")+
  draw_text(text = "Activate in HC", size = 12,
            x = 0.15, y = 0.1,
            color="black",fontface = "italic")





