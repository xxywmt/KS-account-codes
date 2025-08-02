
setwd("/home/ks_ts/Pyscenic/")
dim(sce_data)
table(sce_data$celltype)
#表达矩阵导出

write.csv(t(as.matrix(sce_data@assays$RNA@counts)), file = "sce_exp.csv")


#==============================================================================
#seurat

library(Seurat)
library(Matrix)
seurat_to_adata <- function(object,#seurat对象
                            Dimension=c('UMAP','TSNE'),#降维方式
                            path){#文件保存路径
  seurat_obj <- object
  seurat_obj$barcode <- colnames(seurat_obj)
  if(Dimension=='UMAP'){
    cell.embeddings<- seurat_obj@reductions$umap@cell.embeddings
    seurat_obj$UMAP_1 <- cell.embeddings[,1]
    seurat_obj$UMAP_2 <- cell.embeddings[,2]
  }else{
    
    cell.embeddings<- seurat_obj@reductions$tsne@cell.embeddings
    seurat_obj$TSNE_1 <- cell.embeddings[,1]
    seurat_obj$TSNE_2 <- cell.embeddings[,2]
  }
  #保存metadat
  write.csv(seurat_obj@meta.data, file=paste0(path,'metadata.csv'), quote=F, row.names=F)
  #保存matrix
  counts_matrix <- GetAssayData(seurat_obj, assay='RNA', slot='counts')
  writeMM(counts_matrix, file=paste0(path, 'counts.mtx'))
  #PCA降维信息
  write.csv(seurat_obj@reductions$pca@cell.embeddings, file=paste0(path,'pca.csv'), quote=F,row.names=F)
  
  #保存gene name
  write.table(data.frame('gene'=rownames(counts_matrix)),file=paste0(path,'gene_names.csv'),
              quote=F,row.names=F,col.names=F)
}

#运行
seurat_to_adata(sce_data,Dimension='UMAP',path = './seurat_')


#===========================================================================
#读入数据-----------------------------------------------------------------------
#转录因子二项值数据
binary_mtx <- read.csv('binary_mtx.csv', header = T, row.names = 1, encoding = 'uft8', check.names = F)
head(binary_mtx)
dim(binary_mtx)
# [1] 1917   93
binary_mtx <- as.data.frame(t(binary_mtx))#转置

#读入celltype rss
rss_cellType <- read.csv('rss_cellType.csv', header = T, row.names = 1, encoding = 'uft8', check.names = F)
rss_cellType <- as.data.frame(t(rss_cellType))
rss_cellType$celltype <- ''

#添加一列分组，rss最大的分类为那一类细胞specific TF
for(i in 1:nrow(rss_cellType)){
  a = which.max(rss_cellType[i,])
  rss_cellType$celltype[i] <- colnames(rss_cellType)[a]
}

#按照自己的需求对celltype排序
library(tidyverse)
rss_cellType <- rss_cellType %>% 
  mutate(celltype=fct_relevel(celltype,c("MC1","Tcell","MC2","mDC","Neu","MC3","MC4"))) %>% 
  arrange(celltype)

#添加一列aucscore，即每一行最大的rss值，与celltype对应
rss_cellType$auc_score <- pmax(rss_cellType$Neu,rss_cellType$MC1,rss_cellType$MC2,rss_cellType$mDC,
                               rss_cellType$Tcell,rss_cellType$MC4,rss_cellType$MC3)


#添加TF列
rss_cellType$TF <- rownames(rss_cellType)

#将每一种celltype的auc socre按照从大到小的顺序排列
rss_order <- list()
for(i in unique(rss_cellType$celltype)){
  a=subset(rss_cellType, celltype==i)
  a= a[order(a$auc_score,decreasing = T),]
  rss_order[[i]] <- a
}

rss_cellType1 <- do.call(rbind, rss_order)

#现在我们得到的rss_cellType1，既包含按照我们要求顺序排列的celltype，
#auc socre也是按照从大到小排列，同时也包含TF列，相当于展示的TF顺序



#读入单细胞数据，主要是为了注释-------------------------------------------------
library(Seurat)
#提取meta
meta <- sce_data@meta.data
meta$ID <- rownames(meta)
dim(meta)
# [1] 1917   27

#将metadata分开，主要是为了排序
meta_GM <- subset(meta, group=='GM')
meta_BM <- subset(meta, group=='BM')

#将其按照细胞排序，CON和BPA相反
unique(meta$celltype)
# [1] Neu   MC1   MC2   mDC   Tcell MC4   MC3  
# Levels: MC1 Tcell MC2 mDC Neu MC3 MC4
table(sce_data$celltype)
# MC1 Tcell   MC2   mDC   Neu   MC3   MC4 
# 494   346   308   245   192   176   156 


#重新处理排列一下数据，因为两组左侧和右侧celltype是对称的
#所以让他们的celltype排列相反
meta_GM <- meta_GM %>% 
  mutate(celltype=fct_relevel(celltype,c("MC1","Tcell","MC2","mDC","Neu","MC3","MC4"))) %>% 
  arrange(celltype)


meta_BM <- meta_BM %>% 
  mutate(celltype=fct_relevel(celltype,c("MC4","MC3","Neu","mDC","MC2","Tcell","MC1"))) %>% 
  arrange(celltype)

#对之前的binary_mtx矩阵进行列的排序，按照cell type排列好的顺序
#首先列按照我们meta data的顺序排列
data_plot <- binary_mtx[,c(meta_GM$ID, meta_BM$ID)]
#其次就是行的排序，按照我们以及排列好的TF顺序排列
data_plot <- data_plot[rss_cellType1$TF,]


#用complexheatmap做热图---------------------------------------------------------
library(ComplexHeatmap)

#-------------------------method1：pheatmap-------------------------------------
#列注释，看一下每个组的细胞数
dim(meta_GM)
dim(meta_BM)
annotation_col = data.frame(celltype = c(meta_GM$celltype,meta_BM$celltype),
                            group = rep(c('GM', 'BM'), c(708, 1209)))
row.names(annotation_col) <- colnames(data_plot)


#行注释
table(rss_cellType1$celltype)
# MC1 Tcell   MC2   mDC   Neu   MC3   MC4 
# 34    24     4     9     8    11     3 
#行有两处注释，一个是celltype，一个是auc score
annotation_row = data.frame(
  auc_score =rss_cellType1$auc_score,
  celltype = rss_cellType1$celltype)
row.names(annotation_row) <- rownames(data_plot)


#颜色设置
celltypecolor <- c("#E69F00","#56B4E9","#009E73", "#F0E442","#0072B2","#D55E00","#CC79A7") 
names(celltypecolor) <- unique(meta_GM$celltype)

groupcolor <- c('#85B22E','#993333')
names(groupcolor) <- c('GM', 'BM')

ann_colors <- list( celltype=celltypecolor, group= groupcolor, auc_score=c("white", "#C08372")) #颜色设置

#热图
pdf('binary_SCENIC.pdf', width=8, height=8)
pheatmap(data_plot,
         cluster_rows = F,
         cluster_cols = F,
         color=colorRampPalette(colors = c('#D1D1D1','blue'))(2),
         show_colnames = F,
         border_color = NA,
         show_rownames =F,
         annotation_colors = ann_colors,
         use_raster=F, 
         annotation_col = annotation_col,
         column_split=annotation_col$group,
         annotation_row = annotation_row,
         annotation_names_row =F,
         annotation_names_col =F)
dev.off()

#---------------------------------------------------------------------------
#-------------------------method1：Heatmap-------------------------------------
#构建列注释文件
group = rep(c('GM', 'BM'), c(708, 1209))#分别对应每组细胞数
celltype = c(meta_GM$celltype,meta_BM$celltype)

Group <- data.frame(group, celltype)#创建数据框
top_anno=HeatmapAnnotation(df=Group,
                           border = F,
                           show_annotation_name = F,
                           col = list(group=c('GM'='#85B22E',
                                              'BM'='#993333'),#颜色设置
                                      celltype=c("MC1"="#E69F00",
                                                 "Tcell"="#56B4E9",
                                                 "MC2"="#009E73",
                                                 "mDC"="#F0E442",
                                                 "Neu"="#0072B2",
                                                 "MC3"="#D55E00",
                                                 "MC4"="#CC79A7")))

#构建行注释文件
row_anno <- rss_cellType1[, c(8,9)]#挑选需要注释的列
max(rss_cellType1$auc_score)#看最大的auc score，主要是为了设置颜色范围
col_auc = colorRamp2(c(0, 0.6), c("white", "#C08372"))
left_anno <- rowAnnotation(df=row_anno,
                               border = F,
                               show_annotation_name = F,
                               col = list(celltype=c("MC1"="#E69F00",
                                                     "Tcell"="#56B4E9",
                                                     "MC2"="#009E73",
                                                     "mDC"="#F0E442",
                                                     "Neu"="#0072B2",
                                                     "MC3"="#D55E00",
                                                     "MC4"="#CC79A7"),
                                          auc_score=col_auc))


#作图
p <- Heatmap(as.matrix(data_plot),
        cluster_rows = F,
        cluster_columns = F,
        show_column_names = F,
        show_row_names = F,
        column_title = NULL,
        heatmap_legend_param = list(
          title='Binarized AUC',
          labels=c('1','0'),
          labels_gp = gpar(fontsize = 10),
          border='black'),
        col = colorRampPalette(colors = c('#D1D1D1','blue'))(2),
        top_annotation = top_anno,
        use_raster=F,
        column_split = group,
        left_annotation = left_anno)



#---------------------------------------------------------------------------
#-------------------------ggplot2------------------------------------------
table(rss_cellType$celltype)
# MC1 Tcell   MC2   mDC   Neu   MC3   MC4 
# 34    24     4     9     8    11     3 

#将pheatmap转为ggplot格式
require(ggplotify)
g = as.ggplot(p)

p1 <-ggplot(data.frame(x=c(rep(1, nrow(rss_cellType)), 
                              rep(1.1, nrow(rss_cellType)),
                             rep(1.2, nrow(rss_cellType))),
                  y=rep(1:nrow(rss_cellType), 3)))+
  geom_tile(aes(x = x, y = y),fill="white")+
  geom_text(data = data.frame(x = c(1.1,1.2,1.3),
                              y = c(3,3,3),
                              label = rss_order[["MC4"]]$TF),
            aes(x = x, y = y, label = label), 
            size = 2.5,hjust = 1, color="#CC79A7")+
 geom_text(data = data.frame(x = c(rep(c(1.1,1.2,1.3),3),1.1,1.2),
                              y = c(6,6,6,8,8,8,10,10,10,12,12),
                              label = rss_order[["MC3"]]$TF),
            aes(x = x, y = y, label = label), 
            size = 2.5,hjust = 1, color="#D55E00")+ 
  geom_text(data = data.frame(x = c(rep(c(1.1,1.2,1.3),2),1.1,1.2),
                              y = c(14,14,14,16,16,16,18,18),
                              label = rss_order[["Neu"]]$TF),
            aes(x = x, y = y, label = label), 
            size = 2.5,hjust = 1, color="#0072B2")+ 
  geom_text(data = data.frame(x = c(rep(c(1.1,1.2,1.3),1.3)),
                              y = c(24,24,24,26,26,26,28,28,28),
                              label = rss_order[["mDC"]]$TF),
            aes(x = x, y = y, label = label), 
            size = 2.5,hjust = 1, color="#F0E442")+ 
  geom_text(data = data.frame(x = c(rep(c(1.1,1.2,1.3),1),1.1),
                              y = c(32,32,32,34),
                              label = rss_order[["MC2"]]$TF),
            aes(x = x, y = y, label = label), 
            size = 2.5,hjust = 1, color="#009E73")+ 
  geom_text(data = data.frame(x = c(rep(c(1.1,1.2,1.3),8)),
                              y = c(36,36,36,38,38,38,40,40,40,42,42,42,
                                    44,44,44,46,46,46,48,48,48,50,50,50),
                              label = rss_order[["Tcell"]]$TF),
            aes(x = x, y = y, label = label), 
            size = 2.5,hjust = 1, color="#56B4E9")+ 
  geom_text(data = data.frame(x = c(rep(c(1.1,1.2,1.3),11),1.1),
                              y = c(58,58,58,60,60,60,62,62,62,64,64,
                                    64,68,68,68,70,70,70,72,72,72,74,74,
                                    74,76,76,76,78,78,78,80,80,80,82),
                              label = rss_order[["MC1"]]$TF),
            aes(x = x, y = y, label = label), 
            size = 2.5,hjust = 1, color="#E69F00")+
  theme(legend.position = "none",#删除图例
        axis.text = element_blank(), #删除坐标轴标签
        axis.title = element_blank(),
        panel.grid = element_blank(), #删除背景网格
        panel.background = element_blank(), #删除网格背景
        plot.background = element_blank(),
        axis.ticks = element_blank())+
  scale_x_discrete(expand = c(0,0))+
  scale_y_discrete(expand = c(0,0))


cowplot::plot_grid(p1, g, ncol=2,rel_widths=c(1,4))


