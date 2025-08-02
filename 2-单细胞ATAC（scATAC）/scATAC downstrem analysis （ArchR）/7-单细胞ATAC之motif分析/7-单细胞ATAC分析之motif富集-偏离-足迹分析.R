#==============================9、scATAC motif分析======================================
###motif富集----------------------------------------------------------------------------------
#addMotifAnnotations
#第一次添加运可能行会出现如下报错：
# Error in .requirePackage("chromVARmotifs", installInfo = "devtools::install_github(\"GreenleafLab/chromVARmotifs\")") : 
#   Required package : chromVARmotifs is not installed/found!
#   Package Can Be Installed : devtools::install_github("GreenleafLab/chromVARmotifs")
#按照提示安装相应的包即可

devtools::install_github("GreenleafLab/chromVARmotifs")
library(chromVARmotifs)
#将motif的注释信息proj对象
sc <- addMotifAnnotations(ArchRProj = sc, motifSet = "cisbp", name = "Motif", force = TRUE)


#Identify Motif Enrichments
enrichMotifs <- peakAnnoEnrichment(seMarker = markerPeaks,
                                   ArchRProj = sc,
                                   peakAnnotation = "Motif",
                                   cutOff = "FDR <= 0.05 & Log2FC >= 1")

#重命名motifs，改变一下它的形式
rownames(enrichMotifs)[1:5]
# [1] "TFAP2B_1" "TFAP2D_2" "TFAP2C_3" "TFAP2E_4" "TFAP2A_5"
#将TF后缀去除
rownames(enrichMotifs) <- lapply(rownames(enrichMotifs), function(x) strsplit(x, "_")[[1]][1]) %>% unlist()
rownames(enrichMotifs)[1:5]
# [1] "TFAP2B" "TFAP2D" "TFAP2C" "TFAP2E" "TFAP2A"

#热图展示不同细胞组富集的TF,plotEnrichHeatmap函数n参数表示展示每个组多少个TF
heatmapEM <- plotEnrichHeatmap(enrichMotifs, n=5, transpose=TRUE, cutOff=cut_group)
draw(heatmapEM, heatmap_legend_side="bot", annotation_legend_side="bot")
plotPDF(heatmapEM, name="Motifs-Enriched-Marker-Heatmap1", width=12, height=6, ArchRProj=sc, addDOC=FALSE)


#因为有些细胞或者分组并没有富集到TF，在热图上可以不进行展示，我们可以将这样的组过滤
cut_group <- 5 #至少有5个TF富集的组
keepClust <- colnames(enrichMotifs)[apply(assays(enrichMotifs)$mlog10Padj, 2, max) > cut_group]

heatmapEM <- plotEnrichHeatmap(enrichMotifs[,keepClust], n=7, transpose=TRUE, cutOff=cut_group)
draw(heatmapEM, heatmap_legend_side="bot", annotation_legend_side="bot")
plotPDF(heatmapEM, name="Motifs-Enriched-Marker-Heatmap2", width=12, height=6, ArchRProj=sc, addDOC=FALSE)


#如果需要提取表格数据，可以使用如下的代码
assays(enrichMotifs)$mlog10Padj
# $符号后有很多的内容，可以具体查看enrichMotifs文件

#如果我们需要修饰一下这个TF热图，plotEnrichHeatmap函数中returnMatrix参数选择TRUE
#那么就可以返回刚才做热图的matrix数据
plot_mat <- plotEnrichHeatmap(enrichMotifs[,keepClust], n=7, transpose=TRUE, 
                              cutOff=cut_group, returnMatrix=TRUE)
plot_mat1 <- plot_mat[,!grepl("^ENSG", colnames(plot_mat))]#去除未注释的TF，ENSG开头的

#有了matrix，我们就可以利用Heatmap自行作图了，这里我们做一下
library(ComplexHeatmap)
pdf(paste0('./', "/Motifs-Enriched-Marker-Heatmap-修饰.pdf"), width=4, height=8)
hm= Heatmap(t(plot_mat1),
            show_row_names = T,
            show_column_names = T,
            column_names_side = c("bottom"),
            column_names_rot = 90,
            column_names_gp = gpar(fontsize = 8),
            row_names_gp = gpar(fontsize = 8),
            cluster_rows = F,
            cluster_columns = F,
            col =colorRamp2(c(0,50,100), c("#2166ac","white","#b2182b")),
            border = T,
            heatmap_legend_param = list(title = "Norm.Enrichment -log10(P-adj)[0-Max]",
                                        title_position="leftcenter-rot"))
draw(hm)
dev.off()


###ChromVAR偏离富集----------------------------------------------------------------------------------

#添加背景peaks,主要是为了计算偏离
sc <- addBgdPeaks(sc, force = TRUE)
#addDeviatonMatrix()函数根据所有的motif注释计算每个细胞的偏离值。
#运行结束后，arrow文件中会出现一个MotifMatrix
sc <- addDeviationsMatrix(ArchRProj = sc, peakAnnotation = "Motif",force = TRUE)
#获取偏离矩阵
Deviation_matrix <- getVarDeviations(sc, name = "MotifMatrix", plot = F)

#我们选择部分感兴趣的motif用于下游分析,呈现与自己研究相关的即可
motifs <- c("SOX9","TCF21","BCL11A","FOS",
            "NHLH2","GBX2","NKX11","SP6","TAL2") %>% unique()

#getFeatures函数用于提取motifi
markerMotifs <- getFeatures(sc, select = paste(motifs, collapse="|"), useMatrix = "MotifMatrix")
#MotifMatrix的seqnames包含z-scores(z:)和deviations(deviations:)。
#getFeatures提取后，可以看出markerMotifs有两类，一类是Z开头，一类是deviations开头
#我们要展示偏离得分，选择z-score
markerMotifs <- grep("z:", markerMotifs, value = TRUE)
markerMotifs
# [1] "z:TAL2_822"   "z:SOX9_756"   "z:NKX11_597"  "z:GBX2_520"   "z:SP6_275"   
# [6] "z:BCL11A_194" "z:FOSL1_142"  "z:FOS_137"    "z:FOSB_121"   "z:FOSL2_105" 
# [11] "z:NHLH2_80"   "z:TCF21_39"

#这里需要注意一下，grep之后会抓取一些额外的motifi，所以需要删除
markerMotifs <- markerMotifs[markerMotifs %ni% c("z:FOSL1_142",
                                                 "z:FOSB_121",
                                                 "z:FOSL2_105")]



#为每个cluster绘制chromVAR偏离得分，嵌入在UMAP中展示
p <- plotEmbedding(ArchRProj = sc, 
                   colorBy = "MotifMatrix", 
                   name = sort(markerMotifs), 
                   embedding = "UMAP",
                   imputeWeights = getImputeWeights(sc),
                   plotAs="points", size = 0.5)

Seurat::CombinePlots(p, ncol = 3)



###Motif Footprinting----------------------------------------------------------------------------------

#转录因子(TF)足迹可以预测TF在特定位点的精确结合位置。
# 这是因为TF直接结合的DNA碱基实际上受到保护而不会发生转座，
# 而TF结合附近的DNA碱基是可接近的。

#足迹分析首先我们需要获取和motif相关的所有位置。
motifPositions <- getPositions(sc)

#挑选部分TF演示
motifs <- c("SOX9","TCF21","BCL11A","GBX2") %>% unique()
markerMotifs <- unlist(lapply(motifs, function(x) grep(x, names(motifPositions), value = TRUE)))


#计算分组组覆盖率(需要为您想要用于足迹的每个“groupBy”重新计算)
sc <- addGroupCoverages(ArchRProj=sc, 
                        groupBy="Clusters_cell", 
                        minCells = 50, 
                        force=FALSE)

seFoot <- getFootprints(ArchRProj = sc, 
                        positions = motifPositions[markerMotifs], 
                        groupBy = "Clusters_cell")

#分析TF足迹的一大挑战就是Tn5转座酶的插入序列偏好性
#ArchR在作图plotFootprints中提供了normMethod来减去这个因素

plotFootprints(seFoot = seFoot,
               ArchRProj = sc, 
               normMethod = "Divide",
               plotName = "Footprints-Divide-Bias",
               addDOC = FALSE,
               smoothWindow = 5)