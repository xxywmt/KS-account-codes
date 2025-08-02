

library(Seurat)
uterus <- RunTSNE(uterus,dims = 1:40,dim.embed = 3)

data <- as.data.frame(uterus@reductions$tsne@cell.embeddings)
celltype <- as.data.frame(uterus@meta.data$celltype)
df <- cbind(data, celltype)
colnames(df)[4] <- 'celltype'

#===============================================================================
#                             1\scatterplot3d包
#===============================================================================

library(scatterplot3d)#画3D散点图的包
library(dplyr)
scatterplot3d(df[,1:3])#基本画图，选取三个主成分，分别为x,y,z，三位坐标

unique(df$celltype)
# [1] "Smooth muscle cells"         "Lymphocytes"                
# [3] "Unciliated epithelial cells" "Stromal fibroblasts"        
# [5] "Ciliated epithelial cells"   "Endothelial cells"          
# [7] "Macrophages"  

df = df %>% mutate(colour = case_when(
  df$celltype == "Smooth muscle cells" ~ "#E69F00",
  df$celltype == "Lymphocytes" ~ "#56B4E9",
  df$celltype == "Unciliated epithelial cells" ~ "#009E73",
  df$celltype == "Stromal fibroblasts" ~ "#F0E442",
  df$celltype == "Ciliated epithelial cells" ~ "#0072B2",
  df$celltype == "Endothelial cells" ~ "#D55E00",
  df$celltype == "Macrophages" ~ "#CC79A7"
)) #定义分组并设置颜色



scatterplot3d(df[,1:3],color=df$colour,
              pch = 16,angle=45,
              cex.symbols = 0.5,
              type="p",
              lty.hide=2,lty.grid = 2,
              grid=T, box=FALSE)

legend("right",c("Smooth muscle cells","Lymphocytes",               
                  "Unciliated epithelial cells","Stromal fibroblasts",        
                  "Ciliated epithelial cells","Endothelial cells",         
                  "Macrophages"),
       fill=c("#E69F00","#56B4E9","#009E73","#F0E442","#0072B2","#D55E00","#CC79A7"),
       horiz = F)#添加图例


scatterplot3d(df[,1:3],highlight.3d = TRUE,
              pch = 16,angle=45,
              cex.symbols = 0.5,
              type="p",
              lty.hide=2,lty.grid = 2,
              grid=T, box=FALSE)




#===============================================================================
#                             2\plotly包
#===============================================================================
#参考资料：https://github.com/Dragonmasterx87/Interactive-3D-Plotting-in-Seurat-3.0.0/tree/master
library(plotly)
library(dittoSeq)
library(dplyr)
#聚类图
plot_ly(data = df, #具有坐标和celltype信息的数据
        x = ~tSNE_1, y = ~tSNE_2, z = ~tSNE_3, #分别对应三维坐标
        color = ~celltype, #颜色按照celltype
        colors = dittoColors(),#celltype颜色
        type = "scatter3d", #3d
        mode = "markers", 
        marker = list(size = 1, width=1)# 点大小设置
        ) 




#基因表达图
#提取基因表达数据
PECAM1 <- FetchData(object = uterus, vars = c("tSNE_1", "tSNE_2", "tSNE_3", "Expression"= 'PECAM1'), slot = 'data')
#做表达量渐变色，直接将color设置为表达量即可
plot_ly(data = PECAM1,
        # name = goi,
        x = ~tSNE_1, y = ~tSNE_2, z = ~tSNE_3, 
        color = ~PECAM1, 
        opacity = .5,
        colors = viridis(256), 
        type = "scatter3d", 
        mode = "markers",
        marker = list(size = 1)) %>%layout(title='PECAM1')

