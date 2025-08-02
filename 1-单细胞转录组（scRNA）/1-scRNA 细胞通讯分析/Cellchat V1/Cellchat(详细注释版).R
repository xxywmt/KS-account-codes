##########################################################################################
#=====================================cellchat============================================
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~  1   `~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#==================================================================================
#===========   此部分为单个样本的cellchat   =======================================
#==================================================================================

library(devtools)
devtools::install_github("sqjin/CellChat")
library(CellChat)
library(patchwork)
group1 <- subset(sce_celltype, orig.ident=='group1')

#---准备数据----构建cellchat对象
group1_datainput <- group1[["RNA"]]@data#input为normalization的数据
group1_meta <- group1@meta.data#metadata数据，主要包含列名（细胞名）和定义的细胞类型（celltype)
group1_meta <- group1_meta[,c(1,16)]#只需要注释细胞类型和分组那一列即可
colnames(group1_meta) <- c("group","labels")


group1_cellchat <- createCellChat(object = group1_datainput, 
                                 meta = group1_meta, 
                                 group.by = "labels")
#cellchat对象构建，需要两个数据，第一是标准化的表达矩阵，
#也可以是seurat对象，为了防止出错，可以先提取表达矩阵。
#第二个是metadata数据，包含分组和细胞类型即可。


group1_cellchat <- addMeta(group1_cellchat, meta = group1_meta)##添加meta信息
group1_cellchat <- setIdent(group1_cellchat, ident.use = "labels") # 将 "labels" 设为默认细胞标记类型
levels(group1_cellchat@idents)#查看下细胞类型
groupSize <- as.numeric(table(group1_cellchat@idents)) # 各种类型细胞数量



CellChatDB <- CellChatDB.mouse# 人的用CellChatDB.human（通路数据库）
#showDatabaseCategory(CellChatDB)### 看看数据库提供的信号通路有哪些？

#---数据预处理----

#dplyr::glimpse(CellChatDB$interaction)  ###看一下CellChatDB的基本结构
#CellChatDB_interaction <- CellChatDB$interaction
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling") # 选择“Secreted Signaling”部分做后续的细胞通讯分析
#提取Secreted Signaling用于后续互作分析，也可以选择其他的，然后再跑后续流程

group1_cellchat@DB <- CellChatDB.use


group1_cellchat <- subsetData(group1_cellchat, features = NULL)#如果取表达矩阵子集，则features为感兴趣的基因集合，可自定义。这里默认是所有基因都纳入分析
group1_cellchat <- identifyOverExpressedGenes(group1_cellchat)###寻找高表达基因（配体——受体）
group1_cellchat <- identifyOverExpressedInteractions(group1_cellchat)###寻找高表达基因的相互作用（通路）
# project gene expression data onto PPI network (optional)
group1_cellchat <- projectData(group1_cellchat, PPI.mouse)#人的用PPI.human,将基因投射到PPI，原因就是基因是不发挥作用的，需要翻译成蛋白执行。

#---cellchat分析----

#--------------computeCommunProb-----参数需要斟酌
group1_cellchat <- computeCommunProb(group1_cellchat, raw.use=T)###计算细胞之间互作概率与强度。
#row。use默认为T，表示使用原始矩阵，也就是最开始我们提取的标准化的矩阵。
#row。use=F，则使用影数据，也就是预处理之后投射到ppi的。设置 raw.use = FALSE 以在分析具有浅测序深度的单细胞数据时使用投影数据，因为投影数据有助于减少信号基因的丢失效应，特别是对于配体/受体亚基的可能零表达
#但是raw.use=F可能会引进一些非生物学因素，具体原因不知，所以也有人使用T。这里我们使用默认参数
group1_cellchat <- filterCommunication(group1_cellchat, min.cells = 10)##过滤掉小于10个细胞的胞间通讯网络，通讯中的细胞很少没有意义



#---数据查看----
group1.net <- subsetCommunication(group1_cellchat)  ###细胞通讯结果
write.csv(group1.net, file = "group1_net_inter.csv")
#group1_cellchat.net <- subsetCommunication(group1_cellchat, sources.use = c(1,2), targets.use = c(4,5))##指定细胞
#group1_cellchat.net <- subsetCommunication(group1_cellchat, signaling = c("WNT", "TGFb"))#指定通路


#---互作网络推断----
group1_cellchat <- computeCommunProbPathway(group1_cellchat)#通过汇总所有相关配体/受体计算信号互作水平
group1_cellchat <- aggregateNet(group1_cellchat)#通过统计互作树或者讯通概率计算聚合网络
#默认是所有。参数sources.use，targets.use可指定具体的来源与受体细胞。



save(group1_cellchat,group1_datainput, group1_meta, group1.net, groupSize, file = "group1_cellchat.RData")

#可视化
#所有互作网络
par(mfrow = c(1,2))
netVisual_circle(group1_cellchat@net$count, 
                 vertex.weight = groupSize, 
                 weight.scale = T, 
                 label.edge= F, 
                 title.name = "Number of interactions")

netVisual_circle(group1_cellchat@net$weight, 
                 vertex.weight = groupSize, 
                 weight.scale = T, 
                 label.edge= F, 
                 title.name = "Interaction weights/strength")



#展示每个亚群作为source的信号传递
mat <- group1_cellchat@net$weight
par(mfrow = c(5,4), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, 
                   vertex.weight = groupSize, 
                   weight.scale = T, 
                   edge.weight.max = max(mat), 
                   title.name = rownames(mat)[i])
}


#pathway选择感兴趣的通路进行可视化
pathway.show <- group1.net$pathway_name
vertex.receiver = seq(1,10)
netVisual_aggregate(group1_cellchat, 
                    signaling = pathway.show[1],
                    vertex.receiver = vertex.receiver,
                    layout = "hierarchy") 


#circle plot
netVisual_aggregate(group1_cellchat, 
                    signaling = pathway.show[1], 
                    layout = "circle")

netVisual_aggregate(group1_cellchat, 
                    signaling = pathway.show[1], 
                    layout = "chord")#图中细胞下颜色表示通路下不同的基因互配对



netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap = "Reds")





#点图
netVisual_bubble(group1_cellchat, 
                 sources.use = "ILC2",
                 remove.isolate = FALSE,
                 font.size=14)



#其他各种图的可视化参考：
#https://zhuanlan.zhihu.com/p/525365897

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~  2 `~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#==================================================================================
#===========   此部分为多组样本的cellchat   =======================================
#==================================================================================
#所谓多组样本的cellchat，其实就是将单独的样本合并，可以同步对比而已
#先完成单独的cellchat分析
cellchat.list <- list(group2=CTL_cellchat,
                      group1=group1_cellchat)

cellchat <- mergeCellChat(cellchat.list,
                          add.names = names(cellchat.list))#合并单独组的cellchat

#比较两组互作数目
par(mfrow = c(1,2))
p1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2),size.text=14)
p2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight",size.text=14)
p1+p2

#互作关系强弱变化，红色表示与第一个数据集相比，互作增强，蓝色对应的是减弱
par(mfrow = c(1,2), xpd=TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight")


#可视化两组整体的细胞之间的互作关系
weight.max <- getMaxWeight(cellchat.list, attribute = c("idents","count"))
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(cellchat.list)) {
  netVisual_circle(cellchat.list[[i]]@net$count, 
                   weight.scale = T, label.edge= F,
                   edge.weight.max = weight.max[2], 
                   edge.width.max = 12, 
                   title.name = paste0("Number of interactions - ", names(cellchat.list)[i]))
}


#CTL_cellchat <- netAnalysis_computeCentrality(CTL_cellchat)
#group1_cellchat <- netAnalysis_computeCentrality(group1_cellchat)
#可视化两组之间信号接受与发出的主要细胞群
num.link <- sapply(cellchat.list, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- c(min(num.link), max(num.link)) # group2 the dot size in the different datasets
gg <- list()
for (i in 1:length(cellchat.list)) {
  gg[[i]] <- netAnalysis_signalingRole_scatter(cellchat.list[[i]], title = names(cellchat.list)[i], weight.MinMax = weight.MinMax)
}
patchwork::wrap_plots(plots = gg)




save(cellchat, CTL_cellchat, group1_cellchat, file = "Zhou_cellchat.RData")










