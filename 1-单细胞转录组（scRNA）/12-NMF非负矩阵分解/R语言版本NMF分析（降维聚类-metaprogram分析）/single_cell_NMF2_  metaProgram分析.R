

#-----------------------------------------------------------------------------------

#         NMF单细胞转录组应用2： metaProgram分析

#-----------------------------------------------------------------------------------

# Epi <- uterus[,Idents(uterus) %in% c("Unciliated epithelial cells","Ciliated epithelial cells")]
# DefaultAssay(Epi) <- 'RNA'
# Epi <- NormalizeData(Epi, normalization.method = "LogNormalize", scale.factor = 1e4) 
# Epi <- FindVariableFeatures(Epi, selection.method = 'vst', nfeatures = 3000)
# Epi <- ScaleData(Epi, vars.to.regress = c("S.Score", "G2M.Score","percent.mt", "nCount_RNA"), verbose = T)
# 
# Epi <- RunPCA(Epi, npcs = 40, verbose = FALSE)
# Epi <- RunHarmony(object = Epi,group.by.vars = c('orig.ident'))
# Epi <- RunUMAP(Epi,reduction = "harmony",dims = 1:10)
# Epi <- FindNeighbors(Epi,reduction = 'harmony', dims = 1:10)
# Epi <- FindClusters(Epi,resolution = 0.5, verbose = FALSE)
# 
# DimPlot(Epi, label = T, pt.size = 1)
# DimPlot(Epi, label = T, pt.size = 1, split.by  = 'orig.ident')



#NMF analysis
#单个样本分析：其实是单个sample，我没有这样的数据，这里只是演示
#正常步骤应该是和上面一样，需要跑多个rank迭代后，选择最佳的结果运行nmf
#这里节约时间，不再设置，直接设定固定的值演示
table(Epi$orig.ident)
# AEH  EEC   HC 
# 3323 1036 1660
sample_obj <- SplitObject(Epi, split.by = "orig.ident")

#normalize data:需要注意，NormalizeData也可以使用SCT，这里并没有要求
# data <- SCTransform(data, vars.to.regress = c("percent.mt"), return.only.var.genes = F, verbose = FALSE)

for(i in seq_along(sample_obj)){
  
  sample_obj[[i]] <- NormalizeData(sample_obj[[i]], normalization.method = "LogNormalize", scale.factor = 10000)
  sample_obj[[i]] <- FindVariableFeatures(sample_obj[[i]], selection.method = "vst", nfeatures = 3000)
  sample_obj[[i]] <- ScaleData(object = sample_obj[[i]], vars.to.regress = "percent.mt",do.center = F)
  
}


#需要注意，我为了演示方便，上面用的矩阵其实是VariableFeatures矩阵
#实际情况中，你需要使用all genes
# seu_obj <- Epi
# seu_obj <- NormalizeData(seu_obj, normalization.method = "LogNormalize", scale.factor = 10000)
# all.genes <- rownames(seu_obj)
# seu_obj <- ScaleData(seu_obj, features = all.genes,do.center = F)
# exp_mat = seu_obj@assays$RNA@layers$scale.data



#提取矩阵
data_vm <- list()
for(i in seq_along(sample_obj)){
  
  data_vm[[i]] <- GetAssayData(sample_obj[[i]], assay = "RNA", layer = "scale.data")
  data_vm[[i]][which(data_vm[[i]] < 0)] <- 0
  
}
names(data_vm) <- names(sample_obj)


#nmf analysis
res_samples <- list()
for(i in seq_along(sample_obj)){
  
  #为了演示快速，nrun设置为1
  res_samples[[i]] <-  nmf(data_vm[[i]], rank = 8, nrun = 1, method = "snmf/r", seed = 'nndsvd')
  
}

names(res_samples) <- names(sample_obj)



#提取分解矩阵
# HC.w <- basis(res_samples[[1]])
# HC.H <- coef(res_samples[[1]])
# EEC.w <- basis(res_samples[[2]])
# EEC.H <- coef(res_samples[[2]])
# AEH.w <- basis(res_samples[[3]])
# AEH.H <- coef(res_samples[[3]])



#-----------------------------------------------------------------------------------
#这部分的meta program参考如下的文章，文章提供了部分代码，不全，但是可以用
#参考：https://www.nature.com/articles/s41590-024-02018-1#code-availability

#对于每个sample，每个gene program的features，可以直接选择top30，top50等等
#很多文献中也是直接这样选择的
HC_fs <- extractFeatures(res_samples[[1]], 30) 
HC_signature <- lapply(HC_fs, function(x){return(rownames(res_samples[[1]])[x])})


EEC_fs <- extractFeatures(res_samples[[2]], 30) 
EEC_signature <- lapply(EEC_fs, function(x){return(rownames(res_samples[[2]])[x])})


AEH_fs <- extractFeatures(res_samples[[3]], 30) 
AEH_signature <- lapply(AEH_fs, function(x){return(rownames(res_samples[[3]])[x])})


#重命名
#!!!!!!!重要！！！！！！！
#请注意这里对于每个样本NMF programe的命名，主要是为了后续metaprogarme作图以及注释
#每个样本的NMF programe命名为【样本名称_Program】的形式，切记切记

names(HC_signature) <- paste0("HC_Program", 1:length(HC_signature))
names(EEC_signature) <- paste0("EEC_Program", 1:length(EEC_signature))
names(AEH_signature) <- paste0("AEH_Program", 1:length(AEH_signature))

#合并每个样本的program
All.program.signature <- c(HC_signature, EEC_signature, AEH_signature)
a <- as.data.frame(All.program.signature)

#Jaccard计算任意两个样本programe的相似性
##  ##### Jaccard Index #####
jac <- function(x, y) {
  inter <- intersect(x, y)
  total <- union(x, y)
  similarity <- length(inter)/length(total)
  return(similarity)
}

#得到progarme相似矩阵
Mat <- matrix(0, ncol = ncol(a), nrow = ncol(a))
rownames(Mat) <- colnames(a)
colnames(Mat) <- colnames(a)

for (i in 1:ncol(a)) {
  for (j in 1:ncol(a)) {
    ss <- jac(as.vector(a[,i]), as.vector(a[,j]))
    Mat[i,j] <- ss*100
  }
}

custom_magma <- c(colorRampPalette(c("white", rev(magma(323, begin = 0.15))[1]))(10), rev(magma(323, begin = 0.18)))

Mat[Mat>40] <- 40
pheatmap(as.matrix(Mat), cluster_cols=T, cluster_rows=T, 
         clustering_distance_rows="euclidean", color=custom_magma, 
         fontsize=12,treeheight_row=0,treeheight_col=30, 
         show_rownames=T, 
         show_colnames=F, border_color = "NA")






#-----------------------------------------------------------------------------------
#也有文章对于gene program features的提取有其他方式，自定的函数，而非直接取top
#后续的分析和之前是一样的，在gene programe的处理上稍微不一样
#参考：https://github.com/yanailab/PanCancer/blob/main/seurat_functions_public.R


#function：提取NMF programe gene features
NMFToModules = function(
    res,
    gmin = 5
){
  
  #分别提取NMF结果中的基矩阵和系数矩阵
  scores = basis(res)
  coefs = coefficients(res)
  
  #计算每个基因在每个模块中的排名。ranks_x和ranks_y分别表示基因在行和列方向上的排名。
  ranks_x = t(apply(-t(t(scores) / apply(scores, 2, mean)), 1, rank))
  ranks_y = apply(-t(t(scores) / apply(scores, 2, mean)), 2, rank)
  
  #移除基因数少于gmin的模块
  for (i in 1:ncol(scores)){
    ranks_y[ranks_x[,i] > 1,i] = Inf
  }
  modules = apply(ranks_y, 2, function(m){
    a = sort(m[is.finite(m)])
    a = a[a == 1:length(a)]
    names(a)
  })
  l = sapply(modules, length)
  keep = (l >= gmin)
  scores = scores[, keep]
  coefs = coefs[keep, ]
  
  #重新计算基因在每个模块中的排名，并提取每个模块中的基因。
  ranks_x = t(apply(-t(t(scores) / apply(scores, 2, mean)), 1, rank))
  ranks_y = apply(-t(t(scores) / apply(scores, 2, mean)), 2, rank)
  for (i in 1:ncol(scores)){
    ranks_y[ranks_x[,i] > 1,i] = Inf
  }
  modules = apply(ranks_y, 2, function(m){
    a = sort(m[is.finite(m)])
    a = a[a == 1:length(a)]
    names(a)
  })
  
  names(modules) = sapply(modules, '[', 1)
  names(modules) = paste('m', names(modules), sep = '_')
  names(modules) = gsub('-','_',names(modules))
  
  #函数返回一个列表，其中每个元素代表一个模块，包含该模块中的基因名称
  return(modules)
}


#可以看出来，按照这个函数提取的gene，每一个programe的数量是不一样的
#所以不能直接将所有样本的的programe整理为一个dataframe
HC_Program = NMFToModules(res_samples[[1]], gmin = 5)
EEC_Program = NMFToModules(res_samples[[2]], gmin = 5)
AEH_Program = NMFToModules(res_samples[[3]], gmin = 5)

#重命名
#!!!!!!!重要！！！！！！！
#请注意这里对于每个样本NMF programe的命名，主要是为了后续metaprogarme作图以及注释
#每个样本的NMF programe命名为【样本名称_Program】的形式，切记切记
names(HC_Program) <- paste0("HC_Program", 1:length(HC_Program))
names(EEC_Program) <- paste0("EEC_Program", 1:length(EEC_Program))
names(AEH_Program) <- paste0("AEH_Program", 1:length(AEH_Program))


#合并programe
All.Program <- c(HC_Program, EEC_Program, AEH_Program)

Mat1 <- matrix(0, ncol = length(All.Program), nrow = length(All.Program))
rownames(Mat1) <- names(All.Program)
colnames(Mat1) <- names(All.Program)

for (i in 1:length(All.Program)) {
  for (j in 1:length(All.Program)) {
    ss <- jac(as.vector(All.Program[[i]]), as.vector(All.Program[[j]]))
    Mat1[i,j] <- ss*100
  }
}

Mat1[Mat1>40] <- 40
pheatmap(as.matrix(Mat1), cluster_cols=T, cluster_rows=T, 
         clustering_distance_rows="euclidean", color=custom_magma, 
         fontsize=12,treeheight_row=0,treeheight_col=30, 
         show_rownames=T, 
         show_colnames=F, border_color = "NA")



#我简单对比了一下两者的结果，大的metaprograme是差不多一致的，但是结果不完全相同
#其实按照第一种形式，直接选择top30或者top50的基因用于后续分析，可能有点武断
#完全可以试试第二种形式的函数，select NMF programe来构建metaprogarme


#-----------------------------------------------------------------------------------
#以上我们得到了每个样本NMF programed的相似性矩阵
#接下来我们可以使用聚类发现共表达模块
#这里我们使用的是我们自写的函数，plot经典文献出现的热图
#同时可以添加注释

source('./NMF_metaPgrame_hetamap.R')
setwd('/home/ks_ts/data_analysis/Gene_NMF')
NMF_metaPgrame(Mat_jac = Mat, module_k = 8,rect_color='black')
NMF_metaPgrame(Mat_jac = Mat1, module_k = 8,rect_color='black')


#运行上面的plot函数，我们可以得到每个module的信息
#对应的知道module 基因，进行富集注释

MP_info <- function(Mat_jac,
                    module_k){

  x=pheatmap::pheatmap(Mat_jac,
                       clustering_method = "ward.D2",
                       show_rownames=FALSE,
                       show_colnames = FALSE,
                       cutree_rows = module_k,
                       cutree_cols = module_k)
  
  
  annotation_row <- data.frame(Cluster=factor(cutree(x$tree_row, module_k)))
  annotation_row$sample <- sub("_.*", "", rownames(annotation_row))
  annotation_col <- data.frame(Cluster=factor(cutree(x$tree_col, module_k)))
  
  row_order <- annotation_row
  row_order$regulon <- rownames(row_order)
  row_order <- row_order[order(row_order$Cluster),]
  
  return(row_order)
  
  }



MPs <- MP_info(Mat_jac=Mat1, module_k=8)

#module3
# HC_Program3
# EEC_Program2
# AEH_Program5

MP3_genes <- unique(c(All.Program[['HC_Program3']],
                      All.Program[['EEC_Program2']],
                      All.Program[['AEH_Program5']]))

