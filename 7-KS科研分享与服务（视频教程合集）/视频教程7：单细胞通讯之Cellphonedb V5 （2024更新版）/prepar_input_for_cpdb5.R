library(Seurat)


#data1: normalized counts file
#assay提前设置好，我这里示例数据是默认的RNA就不再设置了
# DefaultAssay(scRNA_Y16) <- "RNA"
Normalized_counts <-GetAssayData(scRNA_Y16, layer = 'data')
Normalized_counts <- as.data.frame(Normalized_counts)
#有些基因表达量在所有细胞中都是0，我选择过滤掉，可以减少矩阵大小，而且这些基因也没有作用
# Normalized_counts$mean_exp = rowMeans(Normalized_counts)
# Normalized_counts <- Normalized_counts[which(Normalized_counts$mean_exp >0.001),]
# Normalized_counts <- Normalized_counts[,-ncol(Normalized_counts)]
Normalized_counts=cbind(rownames(Normalized_counts),Normalized_counts)#增加一列
colnames(Normalized_counts)[1]='Gene'#将基因名一列命名


#data2: metadata file (contain cellbarcodes and cell labels)
metadata <-  data.frame(Cell = rownames(scRNA_Y16@meta.data), cell_type = scRNA_Y16$celltype)  
metadata$cell_type=gsub(' ','_',metadata$cell_type)#将空格用_代替
# meta_data[is.na(meta_data)] = "Unkown" #NA或者NULL的celltype用unknow代替
# meta_data[is.null(meta_data)] = "Unkown" #NA或者NULL的celltype用unknow代替

#保存文件
write.table(Normalized_counts, "Normalized_counts.txt",  row.names=F, sep='\t',quote = F)
write.table(metadata, "cellphonedb_meta.txt", row.names=F, sep='\t',quote = F)






