library(Seurat)
library(pheatmap)
Idents(mouse_data)<- mouse_data$celltype
av.exp<- AverageExpression(mouse_data)$RNA
# av.exp<- av.exp[which(row.names(av.exp)%in% features),]

features=names(tail(sort(apply(av.exp, 1, sd)),2000))
av.exp<- av.exp[which(row.names(av.exp)%in% features),]
av.exp <- cor(av.exp, method= "spearman")
pheatmap::pheatmap(av.exp)



#=============================================================================
#合并细胞类型与分组
library(tidyr)
colnames(mouse_data@meta.data)
mouse_data@meta.data <- unite(mouse_data@meta.data, 
                              "sex_celltype", 
                              sex, celltype, 
                              remove = FALSE)


Idents(mouse_data)<- mouse_data$sex_celltype
exp<- AverageExpression(mouse_data)$RNA
features=names(tail(sort(apply(exp, 1, sd)),2000))
exp<- exp[which(row.names(exp)%in% features),]
exp <- cor(exp, method= "spearman")

#行列注释
annotation_col = data.frame(
  celltype = c("PMN(3)","PMN(2)","PMN(1)", "PMN(0)" ,"PMN(5)" ,"PMN(6)", "PMN(4)", "PMN(7)",
               "PMN(2)", "PMN(1)", "PMN(6)", "PMN(3)" ,"PMN(0)" ,"PMN(5)" ,"PMN(4)" ,"PMN(7)"),
  Sex = c(rep("F",8),rep("M",8))
)

row.names(annotation_col) <- colnames(exp)


annotation_row = data.frame(
  celltype = c("PMN(3)","PMN(2)","PMN(1)", "PMN(0)" ,"PMN(5)" ,"PMN(6)", "PMN(4)", "PMN(7)",
               "PMN(2)", "PMN(1)", "PMN(6)", "PMN(3)" ,"PMN(0)" ,"PMN(5)" ,"PMN(4)" ,"PMN(7)"),
  Sex = c(rep("F",8),rep("M",8))
)
row.names(annotation_row) <- rownames(exp)


#做热图
pheatmap::pheatmap(exp, annotation_col = annotation_col,
                   annotation_row = annotation_row, 
                   color = rev(RColorBrewer::brewer.pal(n = 10, name = "RdBu")))










