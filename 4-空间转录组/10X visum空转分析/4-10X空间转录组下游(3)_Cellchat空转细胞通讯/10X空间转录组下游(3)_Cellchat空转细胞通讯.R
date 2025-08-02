
###！！！pay attention！！！
# cellchat version：2.1.2
# Seurat version：4.3.0
#本次演示数据为10X visum空转
#部分内容系个人理解，如果有偏差，欢迎指正交流！


#安装R包
devtools::install_github("jinworks/CellChat")
library(Seurat)
library(CellChat)
library(patchwork)
# devtools::install_github('immunogenomics/presto')#我们后面报错没有这包，如果你没有可以提前装上
#cellchat空转的分析和scRNA区别其实并不是很大，此外在结果解释上大同小异
#区别就是在input文件准备中有点差别，可视化结合了空转位置数据
#CellChat requires gene expression and spatial location data of spots/cells as the user input

#===============================================================================
#                        单个样本分析流程
#===============================================================================
setwd("/home/tq_ziv/data_analysis/10X空间转录组/spatial_cellchat/")
load("~/data_analysis/10X空间转录组/Spatial_integrated_5_8.RData")
#我们是整合样本，所以提取一个样本做演示一下单样本的空转互作分析即可
names(Spatial_integrated@images)
# [1] "Early1" "Early2" "Mid1"   "Mid2"   "Old1"   "Old2" 

Early1_sp <- subset(Spatial_integrated, orig.ident=="Early1")
Early1_sp@images[-which(names(Early1_sp@images) %in% "Early1")] <- NULL
# SpatialDimPlot(Early1_sp, stroke=0.1,ncol=3)& #如果spots不需要边框，设置stroke=NA
#   theme_bw()&
#   theme(axis.text = element_blank(),
#         axis.ticks = element_blank(),
#         axis.title = element_blank())

#===============================================================================
#              1-data input and process
#===============================================================================
# CellChat requires four user inputs:
#前两个很好理解，就是scRNA分析的时候需要的文件，后面两个需要空间坐标

#1、data.input：spots/cell基因表达矩阵，行为基因，列为细胞。cellchat要求是scale的data，
#如果你的数据是count，那么可以使用cellchat提供的函数normalizeData转化一下

#2、meatadata：细胞注释和样本分组标签。提供数据框，行是cells，列是对cell的注释。

#3、坐标信息：cell/spot在空间中的位置坐标

#4、spatial.factors：factor空间距离。首先说需要的文件在哪，10X cellranger上游运行后
#out文件夹/spatial文件夹/scalefactor_json.json，一般公共数据库提供image的时候里面也包含
#那么cellchat空间互作分析为啥要提供这么一个信息呢？这其实是基于一个生物学事实，
#我们知道，细胞互作无非就是邻接型和扩散型，自体互作、接触互作都很好理解，
#但是扩散性互作需要考虑分子扩散的距离，一个分子不可能从头到脚跑一遍（我的理解）
#因此为了过滤掉超过分子最大扩散范围(例如~250μm)的细胞间通信，CellChat需要以微米为单位计算细胞质心到质心的距离。对于仅以像素为单位提供空间坐标的空间技术，CellChat通过要求用户输入转换因子将空间坐标从像素转换为微米。
#spatial.factors需提供一个包含两个距离因子ratio和tol的数据框，依不同的空间转录组学技术(和特定数据集)而不同。
#ratio:指的是：将空间坐标从像素或其他单位转换为微米时的转换因子。例如，设置ratio = 0.18表示1个像素在坐标中等于0.18um。
#tol指的是：容差系数。可以是cells/spots的1/2，单位是微米。如果不知道cell/spots大小
#cellchat提供了函数computeCellDistance计算细胞质心间的距离，tol可以取最小细胞质心的一半，
#CellChat不需要精确的容差因子，主要用于判断当细胞距离>interaction.range，但是< “interaction.range + tol“时，细胞之间是否是邻近的。

#关于空间距离，如何设置spatial.factors请参考（比如不同技术-10X visum，Slide-seq，Stereo-seq，CosMx等)：
#https://github.com/jinworks/CellChat/blob/main/tutorial/FAQ_on_applying_CellChat_to_spatial_transcriptomics_data.html


#需要注意的是，当设置computeCommunProb中contact.dependent = TRUE来推断接触依赖或近距离信号时，
#以及使用Cell-Cell Contact signaling分类中CellChatDB$interaction$annotation受配体对时，还需要另外一个input文件

#5、contact.range：是一个给定的interaction range值（微米），用于限制接触依赖信号。
#对于单细胞空转转录组（单细胞水平目前还没有实现），那么这个值就是细胞直径。
#对于目前这种10X的低分辨率，设置为细胞质心之间的距离，例如100.
#函数computeCellDistance可以计算中心到中心的距离。
#除了contact.knn.k，还可以选择contact.knn.k限制接触依赖信号

#获取表达矩阵使用GetAssayData函数，适用于V4，V5，以前的@形式可能不适用于V5，记得区别
data.input = GetAssayData(Early1_sp, slot = "data", assay = "SCT") 

meta = Early1_sp@meta.data[,c("orig.ident","clusterLevel")]#取注释的celltype
colnames(meta) <-  c("group","labels")

spatial.locs = GetTissueCoordinates(Early1_sp, scale = NULL, cols = c("imagerow", "imagecol")) #空间坐标

# Spatial factors of spatial coordinates
#对于10X Visium，将空间坐标从像素转换为微米的转换因子可以计算为理论光斑尺寸(即65um)与全分辨率图像中跨越理论光斑尺寸直径的像素数的比率
#spot_diameter_fullres需要从json文件获取
scalefactors = jsonlite::fromJSON(txt = file.path("/home/tq_ziv/data_analysis/10X空间转录组/sptial/Early_R01_S1_spatial/", 'scalefactors_json.json'))
spot.size = 65 # the theoretical spot size (um) in 10X Visium
conversion.factor = spot.size/scalefactors$spot_diameter_fullres
spatial.factors = data.frame(ratio = conversion.factor, tol = spot.size/2)#构建为一个dataframe

#对于contact.range，对于10X，大概就是100，我们可以按照教程计算一下，大概是接近的
# d.spatial <- computeCellDistance(coordinates = spatial.locs, ratio = spatial.factors$ratio, tol = spatial.factors$tol)
# min(d.spatial[d.spatial!=0]) # this value should approximately equal 100um for 10X Visium data
# [1] 98.90333

#===============================================================================
#              2-creat cellchat object
#===============================================================================

cellchat_E1 <- createCellChat(object = data.input, meta = meta, group.by = "labels",
                           datatype = "spatial", coordinates = spatial.locs, spatial.factors = spatial.factors)


#在scRNA分析中已经熟悉的小伙伴应该知道，createCellChat中提供的object可以直接是seurat obj
#这里的构建我们是分开的，提取了matrix，meta。直接用seurat obj可能会遇到错误，所以还是建议
#老老实实准备好4个input文件

#构建好cellchat obj后，之后的分析就类似于scRNA的cellchat分析了，应该跑起来很顺畅

cellchat_E1
# An object of class CellChat created from a single dataset 
# 19438 genes.
# 2573 cells. 
# CellChat analysis of spatial data! The input spatial locations are 
# x_cent y_cent
# AAACAAGTATCTCCCA-1_1_1_1   4909   5736
# AAACACCAATAACTGC-1_1_1_1   5640   2006
# AAACAGCTTTCAGAAG-1_1_1_1   4390   1548
# AAACAGGGTCTATATT-1_1_1_1   4702   1730
# AAACAGTGTTCCTGGG-1_1_1_1   6728   3094
# AAACATTTCCCGGATT-1_1_1_1   5772   5517

#===============================================================================
#              3-set database、进行数据预处理
#===============================================================================
#设置 ligand-receptor interaction 数据库
#我们的数据是mouse的，所以设置CellChatDB.mouse, human的为CellChatDB.human
CellChatDB <- CellChatDB.mouse

#cellchat database提供了4中类型的信号进行分析，有ECM、contact、secrect、non-protein signaling
#所以可以按照自己的需求和目的选择感兴趣的signaling分析

#第一种情况：选择所有的信号进行分析
# CellChatDB.use <- CellChatDB #不跑subsetDB这一步

#第二种情况：选择除non-protein signaling信号之外的其他信号
# CellChatDB.use <- subsetDB(CellChatDB)

#第三种情况：选择感兴趣的信号（也是我们今天示例的，为啥选这两个，完全是个人想法，没有特别的意思）
CellChatDB.use <- subsetDB(CellChatDB, search = c("Secreted Signaling","Cell-Cell Contact"), key = "annotation")
# set the used database in the object
cellchat_E1@DB <- CellChatDB.use


#为了推断细胞状态特异性的通信，CellChat在一个细胞组中识别过表达的配体或受体，然后在配体或受体过表达时识别过表达的配体-受体相互作用。
#subsetData可以选择expression data of signaling genes in CellChatDB.use，
#比如选择"Cell-Cell Contact"等。但是需要注意的是，即使你使用全部的数据库，这一步也是需要跑的
cellchat_E1 <- subsetData(cellchat_E1)#目的是选择在CellChatDB.use中的信号基因
future::plan("multisession", workers = 5) #可以设置多线程
cellchat_E1 <- identifyOverExpressedGenes(cellchat_E1)
cellchat_E1 <- identifyOverExpressedInteractions(cellchat_E1, variable.both = F)
#variable.both设置为F表示仅要求L/R对中一方overexpress，这样可以获得更多的over-expressed ligand-receptor interactions (pairs) 


#===============================================================================
#              4-推断通讯网络
#===============================================================================
#推断的配体-受体对的数量显然取决于计算每个细胞组平均基因表达的方法。默认情况下，CellChat使用一种称为“trimean”的统计稳健均值方法，该方法产生的交互比其他方法少。然而，我们发现CellChat在预测更强的相互作用方面表现良好，这对于缩小相互作用范围以进行进一步的实验验证非常有帮助。
#上面翻译的这段话什么意思呢，就是说要推断网络，首先要计算celltype的平均基因能表达，而且computeCommunProb推断的时候会设置平均值cut，那么每种方法的cut是不一样的
#cellchat提供了多个方法，默认是一种叫做triMean的方法。这种方法呢产生的interaction会少一点，但是都是interaction较强的
#那么，假设你的推断中没有出现你生物学意义观测的interaction，可以选择换一种方法。例如truncatedMean，选择较低的cut值

#computeCommunProb这里空转和scRNA是有些区别的，空转需要设置多个参数，也是我们开头提到的空间坐标之类的
#这里只是适用于10X的例子
cellchat_E1 <- computeCommunProb(cellchat_E1, type = "triMean", trim = 0.1,
                              distance.use = TRUE, interaction.range = 250, 
                              scale.distance = 0.01,
                              contact.dependent = TRUE, contact.range = 100)


#如果在某些细胞组中只有少数细胞，用户可以过滤掉细胞间通信。默认情况下，每个细胞组中进行细胞间通信所需的最小细胞数为10
#这个过滤是有意义的，毕竟如果只有少出几颗细胞，那么结果太具有偶然性了
cellchat_E1 <- filterCommunication(cellchat_E1, min.cells = 10)

#提取互作推断结果
df.net <- subsetCommunication(cellchat_E1)#访问所有的互作受配体推断，这个文件也是其他可视化的重要文件，例如气泡图展示互作结果
# df.net1 <- subsetCommunication(cellchat_E1,slot.name = "netP")#访问信号通路级别的互作结果
#查看帮助函数哦！！！subsetCommunication可以设置sources，target，signaling等参数，直接获取感兴趣的结果

#在信号通路水平推断细胞间的通讯
#CellChat通过汇总与每个信号通路相关的所有配体-受体相互作用的通信概率来计算信号通路水平上的通信概率。
#NB: The inferred intercellular communication network of each ligand-receptor pair and each signaling pathway is stored in the slot ‘net’ and ‘netP’, respectively.
cellchat_E1 <- computeCommunProbPathway(cellchat_E1)

#互作网络整合,可以设置soure和target，我们这里默认了，就是全部的
cellchat_E1 <- aggregateNet(cellchat_E1)

#至此，分析就结束了哦！！！和之前scRNA分析大差不差。感觉重新写了一遍


#===============================================================================
#              5-可视化
#===============================================================================
#可视化的那些图就和scRNA差不多是一样的了

#figure1-互作数目

groupSize <- as.numeric(table(cellchat_E1@idents))
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat_E1@net$count, vertex.weight = rowSums(cellchat_E1@net$count), weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat_E1@net$weight, vertex.weight = rowSums(cellchat_E1@net$weight), weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")


#figure2-heatmap展示
netVisual_heatmap(cellchat_E1, measure = "count", color.heatmap = "Blues")


#展示互作关系
#figure3-通路水平-弦图

pathways.show <- c("IGF") 
# Circle plot
par(mfrow=c(1,1), xpd = TRUE) # `xpd = TRUE` should be added to show the title
netVisual_aggregate(cellchat_E1, signaling = pathways.show, layout = "circle")

#figure4-Spatial plot-空间展示
par(mfrow=c(1,1))
netVisual_aggregate(cellchat_E1, signaling = pathways.show, 
                    layout = "spatial", edge.width.max = 2, 
                    vertex.size.max = 1, alpha.image = 0.2, vertex.label.cex = 3.5)


#figure5-信号
# Compute the network centrality scores
cellchat_E1 <- netAnalysis_computeCentrality(cellchat_E1, slot.name = "netP") # the slot 'netP' means the inferred intercellular communication network of signaling pathways
# Visualize the computed centrality scores using heatmap, allowing ready identification of major signaling roles of cell groups
par(mfrow=c(1,1))
netAnalysis_signalingRole_network(cellchat_E1, signaling = pathways.show, width = 8, height = 2.5, font.size = 10)


#上面的形式也可以再空间中展示，大的点表示incoming信号
#figure6
par(mfrow=c(1,1))
netVisual_aggregate(cellchat_E1, signaling = pathways.show, layout = "spatial", 
                    edge.width.max = 2, alpha.image = 0.2, vertex.weight = "incoming", 
                    vertex.size.max = 4, vertex.label.cex = 3.5)



#可视化基因表达
#figure7-受配体基因
spatialFeaturePlot(cellchat_E1, features = c("Igf1","Igf1r"), point.size = 0.8, color.heatmap = "Reds", direction = 1)

#figure8-可以直接输入受配体对
spatialFeaturePlot(cellchat_E1, pairLR.use = "VEGFA_VEGFR1", 
                   point.size = 0.5, do.binary = FALSE, cutoff = 0.05, 
                   enriched.only = F, color.heatmap = "Blues", direction = 1)


#figure9-以二进制的形式展示一个受配体对
spatialFeaturePlot(cellchat_E1, pairLR.use = "VEGFA_VEGFR1", point.size = 1, do.binary = TRUE, 
                   cutoff = 0.05, enriched.only = F, color.heatmap = "Reds", direction = 1)









