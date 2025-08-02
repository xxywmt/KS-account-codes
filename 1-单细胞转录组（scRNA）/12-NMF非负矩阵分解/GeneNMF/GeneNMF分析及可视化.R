#简介：NMF(Non-negative matrix factorization)
#非负矩阵分解（NMF）是一种无监督学习技术，已在信号处理、人脸识别和文本挖掘等多个领域成功应用。
#NMF 在生物信息学中的最新应用表明，它能够从诸如基因表达微阵列这样的高维数据中提取有意义的信息。



setwd('/home/tq_ziv/data_analysis/NMF_singlecell/')
#===============================================================================
#安装加载R包
# install.packages("GeneNMF")
library(remotes)
remotes::install_github("carmonalab/GeneNMF")
library(GeneNMF)#R>=4.3
library(Seurat)
library(ggplot2)
library(UCell)
library(patchwork)
library(Matrix)
library(RcppML)
library(viridis)

#===============================================================================
#GeneNMF用于降维
#NMF类似于PCA，seurat跑降维的时候runPCA，也是一种降维方式，GeneNMF包中runNMF实现
#可以作为下游PCA的替代方案

seu <- FindVariableFeatures(uterus, nfeatures = 3000)
seu <- runNMF(seu, k = 10, assay="RNA")
# seu@reductions[["NMF"]]
# A dimensional reduction object with key NMF_ 
# Number of dimensions: 10 
# Projected dimensional reduction calculated:  FALSE 
# Jackstraw run: FALSE 
# Computed using assay: RNA 

#我们这个数据是已经跑完降维并做好细胞注释的数据，只是跑的是TSNE
#我们可以这里跑以下UMAP，分别用pca和nmf降维，看看效果！
seu <- RunUMAP(seu, reduction = "NMF", dims=1:10, 
               reduction.name = "NMF_UMAP", reduction.key = "nmfUMAP_")



seu <- RunUMAP(seu, reduction = "pca", dims=1:10, 
               reduction.name = "PCA_UMAP", reduction.key = "pcaUMAP_")



library(ggplot2)
DimPlot(seu, reduction = "PCA_UMAP", group.by = "celltype", label=T) + 
  theme(aspect.ratio = 1,
        axis.text = element_blank(),
        axis.title = element_blank(),
        axis.ticks = element_blank()) + ggtitle("PCA UMAP") + NoLegend()



DimPlot(seu, reduction = "NMF_UMAP", group.by = "celltype", label=T) + 
  theme(aspect.ratio = 1,
        axis.text = element_blank(),
        axis.title = element_blank(),
        axis.ticks = element_blank()) + ggtitle("NMF UMAP") + NoLegend()
#===============================================================================
#Consistent NMF programs across multiple samples
#GeneNMF除了在降维上替代PCA之外，还可以识别跨多个样本的一致NMF程序
#这个可以应用于肿瘤和非肿瘤样本。我们可能常见的是应用于肿瘤研究
#癌细胞具有异质性，表达多种基因程序。了解癌细胞转录变异性的主要轴线有助于阐明癌症进展的机制以及癌症治疗成功或失败的原因。
#单细胞 RNA 测序（scRNA-seq）数据对于研究肿瘤内异质性特别有用，因为它们能够识别由在单个肿瘤内癌细胞亚群中共同表达的基因组成的“基因程序”。
#GeneNMF旨在从多个研究中提取癌症细胞中的重复基因程序。该方法受先前将非负矩阵分解（NMF）应用于单细胞 RNA 测序（scRNA-seq）数据工作的启发。
#GeneNMF 将单个数据集的表达矩阵分解为几个可解释的维度，随后计算“元程序”（或 MP），即在多个样本和方法初始化中发现表达的一致基因集。

#提取亚群，重新分群
Epi <- uterus[,Idents(uterus) %in% c("Unciliated epithelial cells","Ciliated epithelial cells")]
DefaultAssay(Epi) <- 'RNA'
Epi <- NormalizeData(Epi, normalization.method = "LogNormalize", scale.factor = 1e4) 
Epi <- FindVariableFeatures(Epi, selection.method = 'vst', nfeatures = 3000)
Epi <- ScaleData(Epi, vars.to.regress = c("S.Score", "G2M.Score","percent.mt", "nCount_RNA"), verbose = T)

Epi <- RunPCA(Epi, npcs = 40, verbose = FALSE)
Epi <- RunHarmony(object = Epi,group.by.vars = c('orig.ident'))
Epi <- RunUMAP(Epi,reduction = "harmony",dims = 1:10)
Epi <- FindNeighbors(Epi,reduction = 'harmony', dims = 1:10)
Epi <- FindClusters(Epi,resolution = 0.5, verbose = FALSE)

DimPlot(Epi, label = T, pt.size = 1)
DimPlot(Epi, label = T, pt.size = 1, split.by  = 'orig.ident')


#-----------------------------------------------------------------------------------
#给定一个Seurat对象列表，在目标NMF分量(k)的范围内，对每个样本单独运行非负矩阵分解。
#k是NMF程序关键的参数，为了获取更加稳定的programs，使用multimf（）函数自动对样本列表和多个k值执行NMF
seu.list <- SplitObject(Epi, split.by = "orig.ident")
geneNMF.programs <- multiNMF(seu.list, assay="RNA", #data assay,RNA的数据就用RNA，SCT的用SCT
                             k=4:10, #这里的k值就是nmf中需要迭代的k，NMF的目标分量数，可以是确定的数值，也可以是向量
                             min.exp = 0.05,#基因平均表达量最低值
                             nfeatures=2000)#高变基因数

#将识别的基因程序合并
geneNMF.metaprograms <- getMetaPrograms(geneNMF.programs,
                                        metric = "cosine",#计算程序之间的两两相似性方式，默认是cosine，可选"jaccard"
                                        weight.explained = 0.5,#使用占NMF权重50%的所有基因来返回program signatures。
                                        nMP=9,#Total number of meta-programs,自行设定合并的meta-programs数目
                                        max.genes=200)#每个programs中包含的最大基因数


#最后得到的结果geneNMF.metaprograms是一个list
#check一些参数
geneNMF.metaprograms$metaprograms.metrics
# sampleCoverage silhouette meanSimilarity numberGenes numberPrograms
# MP1      1.0000000 0.59783160          0.704          67             21
# MP2      1.0000000 0.21113850          0.333          98             24
# MP3      1.0000000 0.15745334          0.341          46             18
# MP4      1.0000000 0.04416608          0.220          73             28
# MP5      0.6666667 0.88466129          0.914          32             12
# MP6      0.6666667 0.66182734          0.724          15             12
# MP7      0.6666667 0.41217887          0.480          35             13
# MP8      0.3333333 0.48668043          0.594          34              8
# MP9      0.3333333 0.33003672          0.437         154             11

# sampleCoverage：在多少比例的样本中检测到MPs
# silhouette/meanSimilarity：一个MPs中的单个程序相对于其他MPs中的程序的相似程度-越高越好
#根据这些结果可去调整getMetaPrograms中的参数以获取理想的结果


#geneNMF.metaprograms包括每个MPS包含的基因，以及基因权重
#plot热图的参数等等


#plot MP heatmap
#默认函数作图
ht <- GeneNMF::plotMetaPrograms(geneNMF.metaprograms,similarity.cutoff = c(0.1,1))


#这个默认作图也挺好的，但是我们在他的基础上修改修饰以下，让它更接近高分文章中的状态
#为了表示对R包作者的尊重，函数还是用这个名称！
plotMetaPrograms <- function(mp.res,
                             similarity.cutoff=c(0,1),
                             scale = "none",
                             downsample = 1000,
                             module_color=F,
                             showtree = TRUE,
                             palette = viridis(100, option="A", direction=-1),
                             annotation_colors = NULL,
                             show_rownames = FALSE,
                             show_colnames = FALSE,
                             ...) {
  
  J <- mp.res[["programs.similarity"]]
  tree <- mp.res[["programs.tree"]]
  cl_members <- mp.res[["programs.clusters"]]
  labs.order <- labels(as.dendrogram(tree))
  
  #downsample, to avoid overloading the graphics
  if (length(cl_members) > downsample) {
    sid.keep <- downsampleMin(cl_members, size = downsample)
    labs.order <- labs.order[labs.order %in% sid.keep]
    
    cl_members <- cl_members[labs.order]
    J <- J[labs.order, labs.order]
    
    #disable 'tree' for downsampled heatmap
    showtree <- FALSE
  }
  
  cl_names <- names(cl_members)
  cl_members[!is.na(cl_members)] <- paste0("MP",cl_members[!is.na(cl_members)])
  names(cl_members) <- cl_names
  
  #Recover order of MP clusters
  cluster.order <- unique(cl_members[labs.order])
  nMP <- length(cluster.order)
  
  #Gaps for heatmap
  diffs <- diff(as.integer(as.factor(cl_members))) 
  gaps <- which(diffs != 0)
  
  #Annotation column
  annotation_col <- as.data.frame(cl_members)
  colnames(annotation_col) <- "Metaprogram"
  annotation_col[["Metaprogram"]] <- factor(cl_members, levels=cluster.order)

  
  
  #Apply trimming to similarity for plotting  
  J[J<similarity.cutoff[1]] <- similarity.cutoff[1]
  J[J>similarity.cutoff[2]] <- similarity.cutoff[2]
  
  if (!showtree) {
    tree <- FALSE
  }
  
  
  #annotation color
  if(module_color==F){
    
    calm = c("#edc951","#eb6841","#cc2a36","#4f372d","#00a0b0",
             "#7A989A", "#849271", "#CF9546", "#C67052", "#C1AE8D",
             "#3F6F76", "#C65840", "#F4CE4B", "#62496F", "#69B7CE",
             "#A4B7E1", "#B8B87A")
    
    module_num <- unique(annotation_col$Metaprogram) 
    cluster_color = setNames(calm[1:nMP],module_num) 
    
    
    
  }else{
    
    
    module_num <- unique(annotation_col$Metaprogram) 
    cluster_color = setNames(module_color,module_num) 
    
    
  }
  
  
  #legend
  heatmap_legend_param = list(color_bar = "continuous",
                              legend_direction = "vertical",
                              legend_width = unit(1, "cm"),
                              legend_height = unit(5, "cm"),
                              title = "Similarity between programs",
                              title_position="leftcenter-rot",
                              border ="black",
                              at = c(0,0.2,0.4,0.6,0.8,1),
                              labels = c(0,0.2,0.4,0.6,0.8,1),
                              labels_gp = gpar(fontsize = 8,col='black',font = 3))
  
  
  hm = ComplexHeatmap::pheatmap(J,
                                scale = scale,
                                annotation_col = annotation_col,
                                show_rownames = show_rownames,
                                show_colnames = show_colnames,
                                color = palette,
                                annotation_names_col = F,
                                annotation_names_row = F,
                                annotation_colors= list(Metaprogram = cluster_color),
                                heatmap_legend_param = heatmap_legend_param,
                                cluster_rows = tree,
                                cluster_cols = tree,
                                show_row_dend =F,
                                show_column_dend  = F,
                                clustering_method = "ward.D2",
                                name = "ht",
                                annotation_legend = F,
                                ...)
 
  draw(hm)
  

  annotation_ord <- annotation_col[labs.order,] %>% as.data.frame()
  colnames(annotation_ord) <- 'cluster'
  ord = annotation_ord$cluster
  dup = (which(!duplicated(ord)) - 1)
  fract = dup / nrow(annotation_ord)
  width =  c(fract[-1], 1) - fract
  
  
  
  decorate_heatmap_body("ht", {
    grid.rect(unit(fract, "native"), 
              unit(1-fract, "native"), 
              unit(width, "native"), 
              unit(width, "native"), 
              hjust = 0, 
              vjust = 1, 
              gp = gpar(col = 'black', lty = 1, lwd = 2, fill=NA))
  })
  
  
  decorate_heatmap_body("ht", {
    grid.rect(unit(0, "native"), 
              unit(1, "native"), 
              unit(1, "native"), 
              unit(1, "native"), 
              hjust = 0, 
              vjust = 1, 
              gp = gpar(col = 'black', lty = 1, lwd = 2, fill=NA))
  })
  
  
  
  decorate_heatmap_body("ht", {
    
    
    grid.text(cluster.order, 
              unit(fract+0.1, "native"), 
              unit(1-fract-0.05, "native"), 
              gp=gpar(fontsize=15, col='black', fontface="bold"))
    
  })

  
  return(hm)
  
  
  
}  

pdf('./aaa.pdf', height = 8,width = 9)
plotMetaPrograms(geneNMF.metaprograms,similarity.cutoff = c(0.1,1),
                 palette = c('white','#bfd3e6','#9ebcda','#8c96c6',
                             '#8c6bb1','#88419d','#810f7c','#4d004b'))
dev.off()

#save data
save(geneNMF.metaprograms, file = 'geneNMF.metaprograms.RData')

#-----------------------------------------------------------------------------------
#Interpretation of gene programs
#获取每个MP的基因
MP_genes <- unlist(geneNMF.metaprograms$metaprograms.genes)
MP <- rep(names(geneNMF.metaprograms$metaprograms.genes), lengths(geneNMF.metaprograms$metaprograms.genes))
MP_genes <- data.frame(gene = MP_genes, MPs = MP)


#这样就可以对MP的基因进行富集分析了，GO，KEGG等等，看看基因程序功能，便于解释
library(clusterProfiler)
Gene_ID <- bitr(MP_genes$gene, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")#构建文件并分析
data  <- merge(Gene_ID,MP_genes,by.x='SYMBOL',by.y='gene')
data_GO <- compareCluster(
  ENTREZID~MPs, 
  data=data, 
  fun="enrichGO", 
  OrgDb="org.Hs.eg.db",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

#出去冗杂terms
data_GO_sim <- simplify(data_GO, 
                        cutoff=0.7, 
                        by="p.adjust", 
                        select_fun=min)


dotplot(data_GO_sim, showCategory=5,font.size = 8)
data_GO_sim_fil <- data_GO_sim@compareClusterResult


#of cource, geneNMF提供了分析函数，可以直接用他的
library(msigdbr)
library(fgsea)
top_p <- lapply(geneNMF.metaprograms$metaprograms.genes, function(program) {
  runGSEA(program, universe=rownames(Epi), category = "C5", subcategory = "GO:BP")
})

save(top_p, file = 'top_p.RData')


#-----------------------------------------------------------------------------------
#得到了MPs的基因特征，可以做基因集分数
mp.genes <- geneNMF.metaprograms$metaprograms.genes
Epi <- AddModuleScore_UCell(Epi, features = mp.genes, ncores=4, name = "")
VlnPlot(Epi, features=names(mp.genes), group.by = "orig.ident",pt.size = 0, ncol=3)
VlnPlot(Epi, features=names(mp.genes), group.by = "seurat_clusters",pt.size = 0, ncol=3)
#从样本角度看，当然我这个数据演示样本没有意义，有些MP在多个样本中活跃，也有在某些样本中突出活跃的MP
#从亚群cluster的角度看，MP与cluster的活跃性显著相关，例如MP1、MP5与cluster2明显相关


# FeaturePlot(Epi, features = "MP1")
# FeaturePlot(Epi, features = names(mp.genes),ncol=3) &
#   scale_color_viridis(option="B") &
#   theme(aspect.ratio = 1, axis.text=element_blank(), axis.ticks=element_blank())

#-----------------------------------------------------------------------------------
#integrated to seurat
#单个细胞现在可以用它们的基因程序得分来表示。
matrix <- Epi@meta.data[,names(mp.genes)]

#dimred <- scale(matrix)
dimred <- as.matrix(matrix)

colnames(dimred) <- paste0("MP_",seq(1, ncol(dimred)))
#New dim reduction
Epi@reductions[["MPsignatures"]] <- new("DimReduc",
                                        cell.embeddings = dimred,
                                        assay.used = "RNA",
                                        key = "MP_",
                                        global = FALSE)
Epi <- RunUMAP(Epi, reduction="MPsignatures", dims=1:length(Epi@reductions[["MPsignatures"]]),
               metric = "euclidean", reduction.name = "umap_MP")

library(viridis)
FeaturePlot(Epi, features = names(mp.genes), reduction = "umap_MP", ncol=4) &
  scale_color_viridis(option="B") &
  theme(aspect.ratio = 1, axis.text=element_blank(), axis.ticks=element_blank())


DimPlot(Epi, reduction = "umap_MP", group.by = "seurat_clusters", label=T) + theme(aspect.ratio = 1,
                                                                               axis.text = element_blank(),
                                                                               axis.title = element_blank(),
                                                                               axis.ticks = element_blank()) + ggtitle("Original cell types") + NoLegend()




