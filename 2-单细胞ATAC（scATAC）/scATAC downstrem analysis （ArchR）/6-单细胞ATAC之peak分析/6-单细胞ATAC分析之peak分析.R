#==============================8、scATAC peak分析======================================
#-----------------------------------------------------------------------------------

#构建Pseudo-bulk Replicates
#这里的groupBy参数就是定义Pseudo-bulk Replicates需要的分组,这里也就是我们注释的ATAC细胞分组信息
sc <- addGroupCoverages(ArchRProj=sc, 
                        groupBy="Clusters_cell", 
                        minCells = 50,
                        force=TRUE)

# Find Path to Macs2 binary
pathToMacs2 <- findMacs2()
#如果你之前安装了并且正确的话应该返回：
## Searching For MACS2..
## Found with $path!

#终端安装：
# pip install -U MACS2
#我们已经安装好了，并且找到它的路径
pathToMacs2 <- "/home/tq_ziv/miniconda3/bin/macs2"


# w/ Macs2鉴定peak
sc <- addReproduciblePeakSet(ArchRProj = sc, 
                             groupBy = "Clusters_cell", 
                             peaksPerCell = 500, 
                             pathToMacs2 = pathToMacs2,
                             force = TRUE)

# saveArchRProject(ArchRProj = sc, outputDirectory = "Save-sc-peak", load = FALSE)

# Add Peak Matrix
sc <- addPeakMatrix(ArchRProj = sc, force = TRUE)
getAvailableMatrices(sc)
# [1] "GeneIntegrationMatrix" "GeneScoreMatrix"       "PeakMatrix"           
# [4] "TileMatrix"   
#可以看到我们的proj对象中已经有多个matrix了

#-----------------------------------------------------------------------------------
#鉴定Marker Peaks
#假设有些低质量细胞或者unknow的细胞我们不需要鉴定markerpeak
#可以将这部分细胞排除，然后再运行

all_ClusterCell <- unique(sc$Clusters_cell)
exclude <- c("Vas")#不需要的细胞
use_groups <- all_ClusterCell[all_ClusterCell %ni% exclude]
markerPeaks <- getMarkerFeatures(ArchRProj = sc,
                                 useMatrix = "PeakMatrix",
                                 groupBy = "Clusters_cell",
                                 useGroups = use_groups,
                                 bias = c("TSSEnrichment", "log10(nFrags)"),
                                 testMethod = "wilcoxon")

#如果是需要所有的细胞，那么就不用添加useGroups参数
# markerPeaks <- getMarkerFeatures(ArchRProj = sc, 
#                                  useMatrix = "PeakMatrix", 
#                                  groupBy = "Clusters_cell",
#                                  bias = c("TSSEnrichment", "log10(nFrags)"),
#                                  testMethod = "wilcoxon")

#将显著的marker peak保存
markerList <- getMarkers(markerPeaks, cutOff = "FDR <= 0.05 & Log2FC >= 0.5")
#查看特定细胞的marker peak，只需要$符号即可
# markerList$ODC

#当然了，这样一个数据不太好观察，我们也可以将其转化为dataframe
marker_Peaks = markerList@listData

for(x in seq_along(marker_Peaks)){
  
  marker_Peaks[[x]] <- as.data.frame(marker_Peaks[[x]])
  
}

for(x in seq_along(marker_Peaks)){
  
  if(nrow(marker_Peaks[[x]])==0){
    marker_Peaks[[x]][1,] <- names(marker_Peaks[x])
  }else{
    
    marker_Peaks[[x]]$Clusters_cell <- names(marker_Peaks[x])
  }
  
}

save(marker_Peaks, file = "marker_Peaks.RData")
#或者全部保存为一个csv
marker_Peaks <- do.call(rbind,marker_Peaks)
write.csv(marker_Peaks, file = 'marker_Peaks.csv')

#-----------------------------------------------------------------------------------
#可视化marker peak
#热图
heatmapPeaks <- plotMarkerHeatmap(seMarker = markerPeaks, 
                                  cutOff = "FDR <= 0.01 & Log2FC >= 5",
                                  labelMarkers =NULL, 
                                  binaryClusterRows = TRUE,
                                  transpose = F)
# ComplexHeatmap::draw(heatmapPeaks, heatmap_legend_side="bot", annotation_legend_side="bot")
#保存为pdf
plotPDF(heatmapPeaks, name="Peak-Marker-Heatmap",
        width=10, height=15, ArchRProj=sc, addDOC=FALSE)


#MAplot和火山图：
#比如这里我们可视化Astro细胞，name就选择他
MAplot= markerPlot(seMarker = markerPeaks, name = "Astro", cutOff = "FDR <= 0.01 & Log2FC >= 5", plotAs = "MA")
plotPDF(MAplot, name="Peak-Marker-MAplot_Astro",
        width=6, height=6, ArchRProj=sc, addDOC=FALSE)

#要使用火山图的形式展示，只需要将plotAs参数换成Volcano即可
Volplot= markerPlot(seMarker = markerPeaks, name = "Astro", cutOff = "FDR <= 0.01 & Log2FC >= 5", plotAs = "Volcano")
plotPDF(Volplot, name="Peak-Marker_Volcano_Astro",
        width=6, height=6, ArchRProj=sc, addDOC=FALSE)

