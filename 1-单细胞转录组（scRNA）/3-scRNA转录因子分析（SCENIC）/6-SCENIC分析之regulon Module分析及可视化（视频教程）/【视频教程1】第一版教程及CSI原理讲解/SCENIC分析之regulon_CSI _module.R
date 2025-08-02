setwd('D:/KS项目/公众号文章/Regulon module分析及可视化(CSI)')

#===============================================================================
# 1、input data
#===============================================================================
#CSI的计算基于SCENIC分析regulon auc评分结果
#所以你的input data有两种来源

#第一：还记得pyscenic分析第三步分析是怎么写的吗？
```
pyscenic aucell --num_workers 6 \
--output auc.csv \
sce.loom \
regulons.csv

```
#假设你最后一步output写的不是loom文件，而是auc.csv,那么你就会得到一个auc矩阵
#我这里演示的数据就是这样来的，我们直接读入即可
regulon <- read.csv("auc.csv", header = T, row.names = 1, check.names = F)

#第二：然而考虑到实际情况，我们最后肯定分析导出的是loom文件
#那么我们就需要导出auc结果，之前的pySCENIC我们已经演示过

#加载分析包
library(SCopeLoomR)
library(AUCell)
library(SCENIC)

sce_SCENIC <- open_loom("SCENIC.loom")
regulonAUC <- get_regulons_AUC(sce_SCENIC, column.attr.name='RegulonsAUC')
data <- regulonAUC@assays@data$AUC
data <- t(data)
rm(sce_SCENIC, regulonAUC, data)

#===============================================================================
# 2、calculate CSI
#===============================================================================
#这里计算CSI和热图module聚类可视化我们直接包装在一个函数中
#参数解释如下：
#regulon：前面得到的regulon auc矩阵
#CSI_threshold：CSI评分需要cut的阈值
#module_k：需要聚类的module数
#module_color：注释module color，默认为F，里面内置了配色
#Heatmap_col：热图颜色，默认为NULL，内置了配色
#legend_parm：legend label设置，有数字和字符两种可选形式


CSI_matrix_cal <- function(regulon,
                           CSI_threshold,
                           module_k,
                           module_color=F,
                           Heatmap_col=NULL,
                           legend_parm = c("number","character")){
  
  #calculate CSI
  
  Mcor<-cor(regulon)
  n<-nrow(Mcor)

  CSI<-matrix(nrow=n,ncol=n)
  
  for (i in 1:n){
    for(j in 1:n){
      
      if(i==j) {
        
        CSI[i,j] <- 1
        
      } else{
        
        nodeA <- names(which(Mcor[i,]>= Mcor[i,j]-0.05))
        nodeB <- names(which(Mcor[,j]>= Mcor[i,j]-0.05))
        CSI[i,j]<- 1-((length(unique(c(nodeA,nodeB))))/n)
          
      }
      
    }
    
  }
  
  rownames(CSI)<-colnames(regulon)
  colnames(CSI)<-colnames(regulon)
  
  CSI_matrix <- as.data.frame(CSI)
  write.csv(CSI_matrix, file = './CSI_matrix.csv')
  
  
  #Heatmap-draw
  require(ComplexHeatmap)
  require(pheatmap)
  
  CSI[CSI <= CSI_threshold]=0
  
  
  if(is.null(Heatmap_col)){
    
    col<-colorRampPalette(c("#FAF9DA","#28245F"))(100)
    
  }else{
    
    col = Heatmap_col
    
  }
  
  
  x=pheatmap::pheatmap(CSI,
                       color=col,
                       clustering_method = "ward.D2",
                       show_rownames=FALSE,
                       show_colnames = FALSE,
                       cutree_rows = module_k,
                       cutree_cols = module_k)
  
  
  annotation_row <- data.frame(Cluster=factor(cutree(x$tree_row, module_k)))
  annotation_col <- data.frame(Cluster=factor(cutree(x$tree_col, module_k)))
  
  row_order <- annotation_row
  row_order$regulon <- rownames(row_order)
  row_order <- row_order[order(row_order$Cluster),]
  write.csv(row_order, file = "./Module.csv")
  
  
  
  if(module_color==F){
    
    calm = c("#7DD06F", "#844081", "#688EC1", "#C17E73", "#484125", 
            "#6CD3A7", "#597873","#7B6FD0", "#CF4A31", "#D0CD47",
            "#722A2D", "#CBC594", "#D19EC4", "#5A7E36", "#D4477D",
            "#403552", "#76D73C", "#96CED5", "#CE54D1", "#C48736")
                      
    module_num <- c(1:module_k)  
    cluster_color = setNames(calm[1:module_k],module_num) 
    
  }else{
    
    
    module_num <- c(1:module_k)  
    cluster_color = setNames(module_color,module_num) 
    
    
  }
  

  if(legend_parm == "number"){
    
    heatmap_legend_param = list(color_bar = "continuous",
                                legend_direction = "vertical",
                                legend_width = unit(1, "cm"),
                                legend_height = unit(5, "cm"),
                                title = "Connection specificity index (CSI)",
                                title_position="leftcenter-rot",
                                border ="black",
                                at = c(0,0.2,0.4,0.6,0.8,1),
                                labels = c(0,0.2,0.4,0.6,0.8,1),
                                labels_gp = gpar(fontsize = 8,col='black',font = 3))
    
  }
  
  
  if(legend_parm == "character"){
    
    heatmap_legend_param = list(color_bar = "continuous",
                                legend_direction = "vertical",
                                legend_width = unit(1, "cm"),
                                legend_height = unit(5, "cm"),
                                title = "Connection specificity index (CSI)",
                                title_position="leftcenter-rot",
                                border ="black",
                                at = c(0,0.5,1),
                                labels = c("low","mid","high"),
                                labels_gp = gpar(fontsize = 8,col='black',font = 3))
  }
  
  
  

  
  hm = ComplexHeatmap::pheatmap(CSI, #ph$tree_row$order
                          annotation_row=annotation_row,
                          annotation_col=annotation_col,
                          clustering_method = "ward.D2",
                          show_rownames=FALSE,
                          show_colnames = FALSE,
                          color=col,
                          treeheight_row = 20,
                          treeheight_col = 20,
                          annotation_names_col = F,
                          annotation_names_row = F,
                          annotation_legend=F,
                          annotation_colors= list(Cluster = cluster_color),
                          heatmap_legend_param = heatmap_legend_param)
  
  
  
  return(hm)
  
  
}



module_TF <- CSI_matrix_cal(regulon = regulon,
                            CSI_threshold = 0.5,
                            module_k = 6,
                            legend_parm = "number")
module_TF

grid.text("Module2", x=0.34, y=0.8, gp=gpar(fontsize=15, col="#844081", fontface="bold"))
grid.text("Module1", x=0.5, y=0.6, gp=gpar(fontsize=15, col="#7DD06F", fontface="bold"))
grid.text("Module3", x=0.65, y=0.45, gp=gpar(fontsize=15, col="#688EC1", fontface="bold"))
grid.text("Module4", x=0.75, y=0.3, gp=gpar(fontsize=15, col="#C17E73", fontface="bold"))
grid.text("Module6", x=0.85, y=0.2, gp=gpar(fontsize=15, col="#6CD3A7", fontface="bold"))



# Mcor<-cor(regulon)
# Mcor[Mcor <= 0.5]=0
# col<-colorRampPalette(c("#FAF9DA","#28245F"))(100)
# pheatmap::pheatmap(Mcor,
#                    color=col,
#                    clustering_method = "ward.D2",
#                    show_rownames=FALSE,
#                    show_colnames = FALSE,
#                    cutree_rows = 6,
#                    cutree_cols = 6)



#===============================================================================
# 3、图形修饰
#===============================================================================
#label regulon in different module
module <- read.csv("Module.csv", header = T, row.names = 1,check.names = F)
label_reg <- c("BCL6(+)",
               "HOXA10(+)",
               "HOXA13(+)",
               "HOXA2(+)",
               "NR2F1(+)",
               "ETS1(+)",
               "ETV7(+)",
               "FOSB(+)",
               "FOXO3(+)",
               "GATA2(+)",
               "CREB3(+)",
               "DLX5(+)",
               "DLX6(+)",
               "FOS(+)",
               "ELK3(+)",
               "ERG(+)",
               "FLI1(+)",
               "HEY1(+)") 

label_reg <- as.data.frame(label_reg)
CSI <- read.csv("CSI_matrix.csv", header = T,row.names = 1,check.names = F)
pdf('module2.pdf', width=8, height=6)
hm_tf <- module_TF+rowAnnotation(link = anno_mark(at = which(rownames(CSI) %in% label_reg$label_reg), 
                                         labels = label_reg$label_reg, labels_gp = gpar(fontsize = 8)))

hm_tf
grid.text("Module2", x=0.3, y=0.8, gp=gpar(fontsize=15, col="#844081", fontface="bold"))
grid.text("Module1", x=0.4, y=0.6, gp=gpar(fontsize=15, col="#7DD06F", fontface="bold"))
grid.text("Module3", x=0.6, y=0.45, gp=gpar(fontsize=15, col="#688EC1", fontface="bold"))
grid.text("Module4", x=0.7, y=0.3, gp=gpar(fontsize=15, col="#C17E73", fontface="bold"))
grid.text("Module6", x=0.8, y=0.2, gp=gpar(fontsize=15, col="#6CD3A7", fontface="bold"))

draw(hm_tf) 
dev.off()



#添加边框-----------------------------------------------------------------------------
CSI <- read.csv("CSI_matrix.csv", header = T,row.names = 1,check.names = F)
col<-colorRampPalette(c("#FAF9DA","#28245F"))(100)
CSI[CSI <= 0.5]=0
CSI <- as.matrix(CSI)


ComplexHeatmap::pheatmap(CSI, 
                         clustering_method = "ward.D2",
                         show_rownames=FALSE,
                         show_colnames = FALSE,
                         color=col,
                         annotation_names_col = F,
                         annotation_names_row = F,
                         annotation_legend=F,
                         cutree_rows = 6,
                         cutree_cols = 6,
                         layer_fun = function(j, i, x, y, width, height, fill) {
                           v = pindex(CSI, i, j)
                           if(sum(v > 0)/length(v) > 0.4) {
                             grid.rect(gp = gpar(lwd = 3, fill = "transparent", col='orange'))
                           }
                         })


#===============================================================================
# 4、tf-tf network
#===============================================================================
CSI_matrix <- read.csv("CSI_matrix.csv", header = T, row.names = 1,check.names = F)
CSI_net <- CSI_matrix
CSI_net$regulon <- rownames(CSI_net)

library(reshape2)
CSI_net<-melt(CSI_net, id.vars = c("regulon"), #需保留的不参与聚合的变量列名
                  measure.vars = 1:209,#选择需要转化的列
                  variable.name = c('tf'),#聚合变量的新列名
                  value.name = 'CSI')#聚合值的新列名

write.csv(CSI_net, file = "CSI_net.csv")

#network
out<-CSI_net[which(CSI_net[,3]>0.8),]
#module文件
module <- read.csv("Module.csv", header = T, row.names = 1, check.names = F)


library(igraph)
library(ggraph)
library(tidyverse)
library(tidygraph)

graph <- as_tbl_graph(out) %>% 
  mutate(interaction = centrality_degree(mode='out'),
         group=module$Cluster)


module_color = c("#7DD06F", "#844081", "#688EC1", "#C17E73", "#484125", "#6CD3A7")


ggraph(graph, layout = 'kk') + 
  geom_edge_fan(color='grey60',
                show.legend=T) + 
  geom_node_point(aes(size = interaction,fill=factor(group)),shape=21)+ 
  geom_node_text(aes(filter= interaction>5,label=name),size=2.5,repel = T)+
  theme_graph()+
  scale_fill_manual(values = module_color)


#===============================================================================
# 5、Averge module activaty score mapped in TSNE
#===============================================================================
module <- read.csv("Module.csv", header = T, row.names = 1, check.names = F)

#提取每个module regulon
module_reg <- list()
for (i in 1:6) {
  
  module_r <- subset(module, Cluster==i)
  module_r <- module_r$regulon
  
  module_reg[[i]] <- module_r
}

#计算Module 平均auc
Average_mr <- matrix(nrow=nrow(regulon),ncol=6)
rownames(Average_mr) <- rownames(regulon)

for (i in 1:6) {
  
  Average_M <- regulon[,module_reg[[i]]]
  Average_M$module_A <- rowMeans(Average_M)
  Average_mr[,i] <- Average_M$module_A
  
}


colnames(Average_mr) <- c("M1","M2","M3","M4","M5","M6")

library(Seurat)
sce_test <- readRDS("D:/KS项目/公众号文章/pySCENIC更新/sce_test.rds")
reduc.df <- as.data.frame(Embeddings(sce_test@reductions$tsne))#降维坐标
reduc.df <- cbind(reduc.df, Average_mr)

Mosule_ave <- list()
for (i in 1:6) {
  data = reduc.df[,c(1,2,i+2)]
  colnames(data)[3] <- "Module"
  whitePurple = c('#e0ecf4','#bfd3e6','#9ebcda','#8c96c6',
                           '#8c6bb1','#88419d','#810f7c','#4d004b')
  p = ggplot(data, aes(x=tSNE_1, y=tSNE_2))+
    ggrastr::rasterise(geom_point(size=1.5, color="black"), dpi = 200)+
    ggrastr::rasterise(geom_point(size=1, aes(color=Module)), dpi = 200) + 
    theme_classic()+
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.text = element_blank(),
          axis.line = element_blank(),
          axis.title = element_blank(),
          axis.ticks = element_blank(),
          plot.title = element_text(hjust = 0.5, size = 15, face = "bold"))+
    scale_color_gradientn(colours = whitePurple)+
    ggtitle(colnames(Average_mr)[i])
  
  Mosule_ave[[i]] <- p
  
}

Seurat::CombinePlots(Mosule_ave, ncol = 3)







