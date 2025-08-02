#===============================================================================

#                       一、R语言版本RNA速率分析（1）

#===============================================================================
#安装和加载相关的R包
library(devtools)
install_github("velocyto-team/velocyto.R")
#velocyto.R包不适用于windows环境下的R，解决办法https://zhuanlan.zhihu.com/p/593600837

#直接安装可能会出错如下：
# /usr/bin/ld: cannot find -lboost_filesystem
# /usr/bin/ld: cannot find -lboost_system
# collect2: error: ld returned 1 exit status
# make: *** [/usr/share/R/share/make/shlib.mk:10: velocyto.R.so] Error 1
# ERROR: compilation failed for package ‘velocyto.R’
# * removing ‘/home/tq_ziv/R/x86_64-pc-linux-gnu-library/4.2/velocyto.R’
#
#需要在终端安装两个包
# sudo apt-get install libboost-filesystem-dev
# sudo apt-get install libboost-system-dev

library(velocyto.R)
remotes::install_github("satijalab/seurat-wrappers")
library(SeuratWrappers)
library(Seurat)
library(dplyr)
library(ggplot2)
set.seed(123)
setwd("/home/tq_ziv/data_analysis/RNA速率/")


#==Estimating RNA Velocity using Seurat===

### 加载seurat对象
seurat_object <- readRDS(file = "uterus.rds")
Idents(seurat_object) <- seurat_object$celltype#celltype
# Smooth muscle cells                 Lymphocytes Unciliated epithelial cells 
# 2139                       13829                        4360 
# Stromal fibroblasts   Ciliated epithelial cells           Endothelial cells 
# 2671                        1659                        2672 
# Macrophages 
# 584 
DefaultAssay(seurat_object)<- "RNA"
#选择需要进行trajectory分析或者关注的细胞
#如果你的seurat就是整个亚群，那么就不需要进行细胞筛选了
#原文中是对epithelial和fibroblasts进行的分析，我们也挑选这两种细胞进行演示
sce_celltype <- seurat_object[,seurat_object$celltype %in% c('Ciliated epithelial cells',
                                                             'Unciliated epithelial cells',
                                                             'Stromal fibroblasts')]

#修改下Seurat中细胞的名称，让细胞名称变成 样本_barcodes，那么接下来的Velocity的细胞名也要这样修改，让两者一致
#我这里修改的好罗嗦啊，不知道有没有好的办法，反正是将seurat对象中细胞名修改了
colnames(sce_celltype)
# "AAGACTCCAGCGTAGA-1_1" "AAGATAGAGAGCAGTC-1_1" "AAGATAGAGCAGCAGT-1_1"
meta.data <- sce_celltype@meta.data
meta.data$cellname <- rownames(meta.data) 
rownames(meta.data) <- paste0(meta.data$orig.ident,'_', meta.data$cellname)
rownames(meta.data) <- gsub('-1_1', '', rownames(meta.data))
rownames(meta.data) <- gsub('-1_2', '', rownames(meta.data))
rownames(meta.data) <- gsub('-1_3', '', rownames(meta.data))
#将修改好的细胞名添加到seurat
sce_celltype <- RenameCells(sce_celltype, new.names=rownames(meta.data))
Idents(sce_celltype)

### 加载loom文件
ldat <- ReadVelocity(file = "~/data_analysis/RNA速率/uterus.loom")
names(x = ldat)
# [1] "spliced"，"unspliced"， "ambiguous"
#将"spliced"，"unspliced"， "ambiguous"添加到seurat

for (i in names(x = ldat)) {
  assay <- ldat[[i]]
  colnames(assay) <- gsub(':', '_', colnames(assay))
  colnames(assay) <- gsub('comb_', '', colnames(assay))
  colnames(assay) <- gsub('x', '', colnames(assay))
  #这里面的修改按照自己的实际情况，注意点就是seurat和loom细胞名一致即可
  colnames(assay) <- gsub('SRR19842870', 'HC', colnames(assay))
  colnames(assay) <- gsub('SRR19842866', 'EEC', colnames(assay))
  colnames(assay) <- gsub('SRR19842867', 'AEH', colnames(assay))
  assay <- assay[,colnames(sce_celltype)]
  sce_celltype[[i]] <- CreateAssayObject(counts = assay)
}


###RunVelocity
sce_Velocity <- RunVelocity(object = sce_celltype, #seurat对象，但是包含我们前面整合的RNA速率loom
                            deltaT = 1, 
                            kCells = 25, 
                            fit.quantile = 0.02)


###可视化
#velocyto.R的可视化真的是一言难尽，只能画图，没有修改颜色，没有legend，不能标记cell type
#velocyto.R包的可视化并不支持ggplot，是一个基础的绘图，所以需要我们自己设置一些内容，修改
#一下，让可视化好一点。
#设置细胞颜色
emb = Embeddings(object = sce_celltype, reduction = "tsne")#细胞坐标
p <- DimPlot(sce_celltype)+scale_color_manual(values = dittoColors())#做一个dimplot，赋予细胞需要的颜色
colors <- as.list(ggplot_build(p)$data[[1]]$colour)#提取细胞颜色
names(colors) <- rownames(emb)#将颜色与细胞坐标匹配


#定义一个函数，用来添加cell type名称,实质是获取细胞坐标，计算每个组的中心点                        
label_clusters <- function(labels, coords, ...) {
  df <- tibble(label = labels, x = coords[,1], y = coords[,2])
  df <- df %>% 
    group_by(label) %>% 
    summarize(x = median(x), y = median(y))
  text(df$x, df$y, df$label, ...)
}




show.velocity.on.embedding.cor(emb, vel = Tool(object = sce_Velocity, 
                                               slot = "RunVelocity"),
                               n=200,
                               scale='sqrt',
                               cex=0.8,
                               arrow.scale=3,show.grid.flow=TRUE,
                               min.grid.cell.mass=0.5,grid.n=40,arrow.lwd=1,
                               do.par=F,cell.border.alpha = 0.1,
                               cell.colors=ac(colors,alpha=0.5),
                               xlab = 'TSNE1',
                               ylab = 'TSNE2')

#添加cell type label（当然了，celltype label和legend有一个就可以了）
label_clusters(sce_celltype$celltype, 
               Embeddings(sce_celltype, "tsne"), 
               font = 1, col = "black")

#添加legend
legend("topleft", #位置
       legend = unique(sce_celltype$celltype),
       col = dittoColors(), 
       pch = 20,#点
       cex=1,
       pt.cex=3,#点大小
       box.lwd = 0, 
       bg=NULL,#不要背景
       y.intersp = 0.4)#间距



#-----------------------------------------------------------------------
#或者使用如下的代码来定义颜色，就当练习学习R操作吧
#定义一个函数，用来修定义细胞颜色

PTtrajectory5 <- sce_Velocity

library(scales)
cell_pal <- function(cell_cats, color) {
  categories <- sort(unique(cell_cats))
  pal <- setNames(color, categories)
  pal[cell_cats]
}
cell_colors <- cell_pal(PTtrajectory5$celltype, dittoColors())
names(cell_colors) <- Cells(PTtrajectory5)

#添加legend和label与之前一样
show.velocity.on.embedding.cor(emb, vel = Tool(object = PTtrajectory5, 
                                               slot = "RunVelocity"),
                               n=200,scale='sqrt',cex=0.8,
                               arrow.scale=3,show.grid.flow=TRUE,
                               min.grid.cell.mass=0.5,grid.n=40,arrow.lwd=1,
                               do.par=F,cell.border.alpha = 0.1,
                               cell.colors=cell_colors,
                               xlab = 'TSNE1',ylab = 'TSNE2')

#添加legend
legend("topleft", legend = unique(sce_celltype$celltype),col = dittoColors(), 
       pch = 20,cex=1,pt.cex=3,box.lwd = 0, bg=NULL,y.intersp = 0.6,border = NULL)


####gene relative velocity estimates
#可视化特定的基因
gene.relative.velocity.estimates(GetAssayData(PTtrajectory5, slot = "data", assay = "spliced"),
                                 GetAssayData(PTtrajectory5, slot = "data", assay = "unspliced"),
                                 cell.emb = Embeddings(PTtrajectory5, "tsne"),
                                 show.gene = "ELF3",
                                 old.fit = Tool(PTtrajectory5, slot = "RunVelocity"),
                                 cell.colors = cell_colors,
                                 kCells = 100)



#===============================================================================

#     二、R语言版本RNA速率分析（2）（基于python-scVelo，1%内容需要在终端操作）

#===============================================================================
#本质是在R中调用scVelo

#step1========================
#首先在终端安装scvelo（linux中操作）
# #bash--shell--在bash环境安装python scvelo包，这样才嫩和调用函数
pip install -U scvelo -i http://pypi.douban.com/simple/ --trusted-host pypi.douban.com
# ####

#这里需要注意一下，我们安装的scvelo会直接安装pandas 2.0.0，因为版本问题，这在后续运行会出错
#所以需要卸载pandas包，降低它的版本，我安装的1.4.2，就不会出错。
pip uninstall pandas
pip install pandas -i http://pypi.douban.com/simple/ --trusted-host pypi.douban.com


#step2========================
#导入scvelo包，读入RNA速率loom文件
#安装reticulate包，可以是R与python协同工作
install.packages("reticulate")
library(reticulate)
#我们导入scvelo包
scv <- import("scvelo")
#然后用scvelo读入RNA速率loom文件
ldat = scv$read('/home/tq_ziv/data_analysis/RNA速率/uterus.loom')

#查看下细胞名
ldat$obs_names
# Index(['SRR19842866:AAACGCTGTGCGAGTAx', 'SRR19842866:AAAGGATCAGCCTATAx',
#        'SRR19842866:AAAGGTAAGGTTGGACx', 'SRR19842866:AAAGAACTCTGCCTCAx',
#        'SRR19842866:AAAGGGCAGAGTTGTAx', 'SRR19842866:AAAGAACCAGAGTAATx',
#        'SRR19842866:AAAGGTACACGACGCTx', 'SRR19842866:AAAGGATAGCCGATTTx',
#因为在实践中发现，如果修改ldat的细胞名，然和TSNE合并就会出错，
#所以干脆这里不动，看看它的形式，我们在seurat中修改和它一致，就简单多了

#step3========================
#修改seurat对象细胞名称，并转化为h5ad对象
setwd("/home/tq_ziv/data_analysis/RNA速率/data/")
library(Seurat)
#我们先修改下seurat对象的细胞名
colnames(uterus)
# "AAGACTCCAGCGTAGA-1_1" "AAGATAGAGAGCAGTC-1_1" "AAGATAGAGCAGCAGT-1_1"
meta.data <- uterus@meta.data
meta.data$cellname <- rownames(meta.data) 
rownames(meta.data) <- paste0(meta.data$orig.ident,'_', meta.data$cellname)
rownames(meta.data) <- gsub('-1_1', 'x', rownames(meta.data))
rownames(meta.data) <- gsub('-1_2', 'x', rownames(meta.data))
rownames(meta.data) <- gsub('-1_3', 'x', rownames(meta.data))
rownames(meta.data) <- gsub('HC', 'SRR19842870', rownames(meta.data))
rownames(meta.data) <- gsub('EEC', 'SRR19842866', rownames(meta.data))
rownames(meta.data) <- gsub('AEH', 'SRR19842867', rownames(meta.data))
rownames(meta.data) <- gsub('_', ':', rownames(meta.data))


#将修改好的细胞名添加到seurat
sce_celltype <- RenameCells(uterus, new.names=rownames(meta.data))
Idents(sce_celltype)#这样就改为样本名称+细胞名了。

#接下来将seurat转为python中的数据格式
remotes::install_github("mojaveazure/seurat-disk")
library(SeuratDisk)
SaveH5Seurat(sce_celltype,filename="sce_celltype.h5seurat", overwrite = TRUE)
Convert("sce_celltype.h5seurat", dest = "h5ad", overwrite = TRUE)#数据转为最终h5ad格式


#step4========================
#导入anndata包，读入上面我们转化为h5ad文件的单细胞数据
#将其与loom文件合并
anndata <- import("anndata")
adata <- anndata$read("./sce_celltype.h5ad")
adata1 = scv$utils$merge(adata, ldat)

#看一下细胞分群
sc <- import("scanpy")
sc$settings$set_figure_params('scanpy', facecolor='white', dpi=100,
                              figsize=c(5,4))#设置图形参数
sc$pl$tsne(adata1, color='celltype',
           save='umap1_RNA.pdf',
           legend_fontsize=8,#label字体大小
           legend_fontweight='normal')


#step5========================
#分析很简单，就几个步骤，因为我们是已经构建好的单细胞降维对象，所以直接跑scv.pp.moments
# pre-process
scv$pp$moments(adata1)
# compute velocity
scv$tl$velocity(adata1, mode='stochastic')
scv$tl$velocity_graph(adata1)
#可视化

scv$settings$set_figure_params('scvelo', facecolor='white', dpi=100)
scv$pl$velocity_embedding_grid(adata1, basis='tsne',
                               color='celltype',
                               legend_loc='on data',save='RNA.pdf',
                               linewidth=0.3,arrow_size=1,#箭头设置
                               legend_fontsize=8,#label字体大小
                               fontsize=8,#标题大小
                               figsize=c(7,5),#图片长宽
                               legend_fontweight='normal',
                               title='RNA velocyto')
#velocity_embedding_stream因为数据流太大，无法保存为pdf，自动保存为png
#那么我们可以选择保存为svg，然后后面将其转化为pdf即可，也是矢量图
#就是尺寸好大呀
scv$pl$velocity_embedding_stream(adata1, basis='tsne',color='celltype',
                                 legend_fontsize=8,#label字体大小
                                 fontsize=8,#标题大小
                                 figsize=c(7,5),save='RNA2.svg',
                                 title='RNA velocyto stream',
                                 legend_fontweight='normal')

#step6========================
#scvelo也能做拟时推断分析
#当然了，这里我只是演示以下，对所有细胞做一个拟时没有意义
scv$tl$velocity_pseudotime(adata1)

scv$settings$set_figure_params('scvelo', facecolor='white', dpi=100)
scv$pl$scatter(adata1, color='velocity_pseudotime', cmap='gnuplot',
               save='RNApseudotime.pdf',
               legend_fontweight='normal',
               title='pseudotime')

#end========================
#scVelo还有很多的功能，例如PAGA分析，但是在R中有些分析会出错。
#其他的就不再演示了。前面的RNA速率分析已经达到目的了。
#至于其他，完全可以结合monocle还有其他的轨迹分析，丰富和佐证自己的分析
#其他的分析，感兴趣的可在官网上进行研究。包括动态分析等等。
#这些内容我们会著重在python上讲。












