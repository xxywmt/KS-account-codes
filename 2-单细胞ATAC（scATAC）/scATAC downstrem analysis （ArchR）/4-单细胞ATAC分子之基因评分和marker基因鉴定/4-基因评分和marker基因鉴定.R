#==============================6、基因评分和marker基因鉴定======================================

#添加基因活性矩阵，如果在构建arrowfile的时候参数选择ddGeneScoreMatrix=T,那么后续
#就无需构建了。如果没有使用addGeneScoreMatrix函数进行添加即可。
# proj.filter <- addGeneScoreMatrix(proj.filter,matrixName = "ArchRGeneScore",force = T)
#getAvailableMatrices(proj.filter)#查看ArchRproj种有哪些matrix
# [1] "GeneScoreMatrix" "TileMatrix"

#==============================6.1 marker基因鉴定及可视化======================================
#鉴定cluster marker gene
#输出的是一个SummarizedExperiment对象，可以理解为类似matrix的形式
#行数基因，列是样本。
markersGS <- getMarkerFeatures(ArchRProj = proj.filter,
                               useMatrix = "GeneScoreMatrix",
                               groupBy = "Clusters",
                               bias = c("TSSEnrichment", "log10(nFrags)"),
                               testMethod = "wilcoxon")

#使用getMarkers可以筛选特定阈值的marker基因，例如这里我们选择显著的logfc>0.5的基因
markerList <- getMarkers(markersGS, cutOff = "FDR <= 0.05 & Log2FC >= 0.5")
A = as.data.frame(markerList$C1)#查看clusre1的marker基因

# save(markersGS, markerList, file = 'markersGS_atac.RData')


###接下来，我们对感兴趣的基因进行可视化
#使用MAGIC通过平滑邻近细胞的信号来填补基因评分。加入权重。
#使用addImputeWeights函数，后期可视化基因评分时会更好一点
proj.filter <- addImputeWeights(ArchRProj = proj.filter)

# 列举一些需要展示的基因marker，如果在热图中，那就是label出来的基因
#如果是降维图，那么就是看基因的表达。这里操作类似于Seurat中的方式
#基因可以是感兴趣的，也可以展示已知报道的marker
markerGenes  <- c("CUX2", "RORB", "THEMIS", "TLE4","PVALB", "SST", "VIP", "ID2",
                  "MEIS2","UNC5D","FOXP2","LHX6","SOX6","DLX1","DLX2","GAD1",
                  "GFAP","AQP4","SLC1A2","SLC1A3","PDGFRA","OLIG1","OLIG2",
                  "C1QA","CLDN5","TBX18")

###-热图展示-------------------------------------------------------------------------
heatmapGS <- plotMarkerHeatmap(seMarker = markersGS, #前面getMarkerFeatures得到的marker基因
                               cutOff = "FDR <= 0.01 & Log2FC >= 1", #需要展示的marker阈值
                               labelMarkers = markerGenes,#标记的基因
                               binaryClusterRows = TRUE,
                               clusterCols = TRUE,
                               transpose = FALSE)

hm <- ComplexHeatmap::draw(heatmapGS, heatmap_legend_side = "bot", annotation_legend_side = "bot")
plotPDF(hm, name = "GeneScores-Marker-Heatmap", width = 6, height = 10, ArchRProj = proj.filter, addDOC = FALSE)


###-UMAP图展示-------------------------------------------------------------------------
# Marker gene imputation with Magic:
p <- plotEmbedding(ArchRProj = proj.filter, 
                   colorBy = "GeneScoreMatrix", 
                   name = markerGenes, 
                   #pal， 设置颜色
                   embedding = "UMAP",
                   imputeWeights = getImputeWeights(proj.filter), 
                   plotAs="points")

plotPDF(plotList = p, 
        name = "Plot-UMAP-Marker-Genes-W-Imputation.pdf", 
        ArchRProj = proj.filter, 
        addDOC = FALSE, width = 5, height = 5)

#上面的作图是单个marker基因作图，然后单独一个图一个图的保存在pdf
#我们挑选少数几个需要作图的基因组图展示

sc_marker <- c("CUX2", "RORB", "THEMIS", "TLE4",
               "VIP", "ID2", "SST","PVALB",
               "AQP4", "OLIG2","PDGFRA","PTPRC")

p1 <- plotEmbedding(ArchRProj = proj.filter, 
                    colorBy = "GeneScoreMatrix", 
                    name = sc_marker, 
                    embedding = "UMAP",
                    imputeWeights = getImputeWeights(proj.filter))


#循环排列修饰图，和seurat一样使用ggplot主题修饰即可
p2 <- lapply(p1, function(x){
  x + guides(color = FALSE, fill = FALSE) + 
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(
      axis.text.x=element_blank(), 
      axis.ticks.x=element_blank(), 
      axis.text.y=element_blank(), 
      axis.ticks.y=element_blank())+
    scale_fill_viridis_c()
})

do.call(cowplot::plot_grid, c(list(ncol = 4),p2))


###-UMAP图展示-------------------------------------------------------------------------
#使用ArchRBrowser绘制基因Track
#这里我们以一个基因为例，此外，还可以根据官网的网址，在浏览器绘制
p <- plotBrowserTrack(ArchRProj = proj.filter, 
                      groupBy = "Clusters", 
                      geneSymbol = "CUX2", 
                      upstream = 50000,
                      downstream = 50000,
                      tileSize=250,
                      minCells=250)


plotPDF(plotList = p, 
        name = "Plot-Tracks-Marker-Genes.pdf", 
        ArchRProj = proj.filter, 
        addDOC = FALSE, width = 5, height = 5)


#==============================6.2 Cluster注释======================================
#很显然，在scRNA中，我们知道了cluster的marker，根据参考文献或者先验知识
#我们就能够轻松的对细胞进行注释了。ATAC也是一样，我们根据marker的表达注释细胞。
#在这个示例数据中，我们就不演示细胞的注释了，如果判定好细胞类型
#用如下的代码添加注释
clustNames <- list("C1" = "aF",
                   "C2" = "aT", 
                   "C3" = "aK1", 
                   "C4" = "aM1",
                   "C5" = "aVe", 
                   "C6" = "aKc",
                   "C7" = "aM1",
                   "C8" = "aKc",
                   "C9" = "aFb",
                   "C10" = "aKc",
                   "C11" = "aKc",
                   "C12" = "aTc",
                   "C13" = "aMu",
                   "C14" = "aTc",
                   "C15" = "aMe",
                   "C16" = "aMy",
                   "C17" = "aKc",
                   "C18" = "aVe",
                   "C19" = "aL1",
                   "C20" = "aM3",
                   "C21" = "aB1",
                   "C22" = "aKc",
                   "C23" = "aMy",
                   "C24" = "aBc")
proj.filter$clltype <- clustNames[proj.filter$Clusters] %>% unlist()


#或者下面这种形式的代码：
#这个代码还有一个用，那就是修改或者添加分组
coldata<-getCellColData(proj.filter)
coldata[coldata$Clusters=='C5','Cluster_name']='A'
coldata[coldata$Clusters=='C1','Cluster_name']='A'
coldata[coldata$Clusters=='C2','Cluster_name']='A'
coldata[coldata$Clusters=='C4','Cluster_name']='Vens'
coldata[coldata$Clusters=='C3','Cluster_name']='Ats'
coldata[coldata$Clusters=='C11','Cluster_name']='En'
coldata[coldata$Clusters=='C6','Cluster_name']='En'
coldata[coldata$Clusters=='C7','Cluster_name']='End'
coldata[coldata$Clusters=='C8','Cluster_name']='Arm'
coldata[coldata$Clusters=='C9','Cluster_name']='Cap'
coldata[coldata$Clusters=='C10','Cluster_name']='Ve'
coldata[coldata$Clusters=='C21','Cluster_name']='Ne'
coldata[coldata$Clusters=='C12','Cluster_name']='Ca'
coldata[coldata$Clusters=='C13','Cluster_name']='En'
coldata[coldata$Clusters=='C14','Cluster_name']='Ea'
coldata[coldata$Clusters=='C22','Cluster_name']='Ene'
coldata[coldata$Clusters=='C20','Cluster_name']='Ea'
coldata[coldata$Clusters=='C23','Cluster_name']='Va'
coldata[coldata$Clusters=='C17','Cluster_name']='Pe' 
coldata[coldata$Clusters=='C18','Cluster_name']='vS'
coldata[coldata$Clusters=='C15','Cluster_name']='Ca'
coldata[coldata$Clusters=='C16','Cluster_name']='Ca'
coldata[coldata$Clusters=='C19','Cluster_name']='Unm'
coldata[coldata$Clusters=='C23','Cluster_name']='Ca'
coldata[coldata$Clusters=='C24','Cluster_name']='Unm'

proj.filter$Cluster_name<-coldata$Cluster_name