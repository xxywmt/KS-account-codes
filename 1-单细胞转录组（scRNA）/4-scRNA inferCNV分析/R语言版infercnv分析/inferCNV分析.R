#====================================================================================
#                              inferCNV分析
#=====================================================================================
#-----------------------------##step1：包的安装---------------------------------------
#官网地址：https://github.com/broadinstitute/inferCNV/wiki
#官网也说了安装，但说和没说一样，每个人情况不一样
#这里我们是在西柚云服务器Linux系统中演示

#首先是包的安装，infercnv安装让人比较烦恼的就是直接安装是不会成功的
#需要安装依赖的软件包

#首先在终端Linux中安装jags
sudo apt-get install jags

#然后在Rstudio中安装就可以了
install.packages("rjags",lib="/usr/local/lib/R/site-library")
BiocManager::install("infercnv",lib="/usr/local/lib/R/site-library")

#Windows的话需要先下载安装JAGS：https://sourceforge.net/projects/mcmc-jags/files/JAGS/4.x/Windows/
#正常的软件安装步骤即可，安装成功后，在R语言中安装相关的包即可
# install.packages("rjags")
# library(rjags)
# BiocManager::install("infercnv")
# library("infercnv")


#-----------------------------###step2：准备分析文件---------------------------------------
library(infercnv)
library(Seurat)
library(SeuratObject)
#infercnv与10X和smart-seq两种测序方法兼容，这里我们使用10X数据进行分析
#我们这里使用子宫内膜癌的数据---uterus，为例演示方便，我们随机抽选1/5细胞进行分析
sce_CNV <- uterus[, sample(1:ncol(uterus),round(ncol(uterus)/5))]
#我只选择上皮细胞-正常组和癌症EEC组进行分析
sce_CNV <- sce_CNV[, Idents(sce_CNV) %in% c("Unciliated epithelial cells","Ciliated epithelial cells")]
sce_CNV <- sce_CNV[,sce_CNV@meta.data$orig.ident %in% c("HC","EEC")]


#file1：首先是count Matrix，行为基因，列为细胞（稀疏矩阵也是可以的）

saveRDS(as.matrix(sce_CNV[["RNA"]]@counts), "sce_CNV_counts.matrix")
matrix_counts <- readRDS("sce_CNV_counts.matrix")


#file2：Sample annotation file, celltype注释文件，其实就是细胞信息
#包含两列，一列是细胞名，也就是矩阵行名里面的cellbarcode
#另外一列是celltype。定义正常细胞和肿瘤细胞。
#例如，你已知某些celltype（免疫细胞等）是正常的，那么在后续的分析中，这些细胞可以设置为reference
#或者你可以直接将这些正常的细胞（不止一种细胞类型）归为一组，即normal组。否则这些多个celltype会在结果热图中呈现。

#再或者，比如我只需要看上皮细胞copy变化，那么我就可以将上皮细胞提取出来，然后根据样本分组，
#正常组的细胞肯定是非肿瘤细胞，这在后续可以设置为reference。

#准备的文件只有两列，用制表符分隔，没有列头。

#我们在metadata添加一列，将样本分组与celltype结合，区分正常细胞与肿瘤细胞
sce_CNV$newcelltype <- paste0(sce_CNV$orig.ident,"_",sce_CNV$celltype)
unique(sce_CNV$newcelltype)
# [1] "EECUnciliated epithelial cells" "HCUnciliated epithelial cells" 
# [3] "HCCiliated epithelial cells"    "EECCiliated epithelial cells"  

write.table(sce_CNV$newcelltype, "celltype.label.txt", sep = "\t", quote = F, col.names = F)

#file3：Gene ordering file，这个提供了每个基因的染色体位置。
#这个文件包括四列信息，分别是geneSymbol、基因所在染色体、基因在染色体上的起始位置
#前面获得的表达矩阵中的基因应该包含在这里，inferCNC只对两者重叠的基因进行分析
#一般一些参考基因组的基因文件（人和鼠）已经整理好了，直接下载使用即可：https://data.broadinstitute.org/Trinity/CTAT/cnv/
#文件的选择依据是您scRNA比对用的什么参考基因组，那么这里的Gene ordering file也用对应的。

#至于自己构建官网也提供了方法：https://github.com/broadinstitute/inferCNV/wiki/instructions-create-genome-position-file，不过如果是人小鼠的，没必要再去参考网上的内容了，构建好的用就可以了

#例如我这个示例数据别人测序比对的是human genome (GRCh38/hg38)，那么这里我就选择hg38_gencode_v27.txt
#直接复制，保存为txt文件即可


#-----------------------------###step3：inferCNV分析及可视化---------------------------------------
#inferCNV分析很简单，只有两步，一步构建infercnv_obj，第二步run，第二步花费的时间可能长一点

infercnv_obj = CreateInfercnvObject(raw_counts_matrix = matrix_counts,#count矩阵
                                    annotations_file="./celltype.label.txt",#celltype信息
                                    delim="\t",
                                    gene_order_file="./hg38_gencode_v27.txt",
                                    ref_group_names=c("HC_Unciliated epithelial cells",
                                                      "HC_Ciliated epithelial cells"),#HC组正常的细胞作为reference
                                    chr_exclude=c("chrY", "chrM"))#选择不需要的染色体，查看帮助函数去除


#这里需要解释的一个问题，也是很多人关注的问题，就是ref_group的选择
#1、最好的情况是您有正常的样本做对照，那么正常组的细胞做参考最好
#2、很遗憾您只有肿瘤样本，那么免疫细胞也是一个选择，但不是绝对的，因为你要确定在你的情况下，免疫细胞没有恶性
#3、最次的办法，就是不设置ref_group_names，inferCNV会计算使用所有细胞的平均作为参考，结果需自己斟酌



#具体参数可参照帮助函数，一般使用默认或者看看参考文献
infercnv_obj = infercnv::run(infercnv_obj,
                             cutoff=0.1, # cutoff=1 works well for Smart-seq2, and cutoff=0.1 works well for 10x Genomics
                             out_dir="EEC",  #分析结果out文件夹名
                             no_prelim_plot = T,
                             cluster_by_groups=T,
                             denoise=TRUE,
                             HMM=F,
                             min_cells_per_gene = 10,
                             num_threads=5,#线程数
                             write_expr_matrix = T
                             #这里要选择T，分析后将结果exp矩阵导出，出现infercnv.observations.txt结果文件
                             # 很多网上好几年前的教程，没有这个。那是因为inferCNV更新了，这里的默认参数是F
                             )



#分析完成后在EEC文件夹中会有很多的文件，包括文献中一直见到的热图
#大都数文件是没有用的，不用保存，需要看或者之后用的文件有：
#infercnv.png
#infercnv.observations.txt
#infercnv.references.txt
#run.final.infercnv_obj



#infercnv.png是默认的出图，infercnv也提供了作图函数，我们可以对热图颜色进行修改
#然后将文件保存为pdf
library(RColorBrewer)
infercnv::plot_cnv(infercnv_obj, 
                   output_filename = "inferCNV_heatmap",
                   output_format = "pdf",
                   custom_color_pal =  color.palette(c("#2067AE","white","#B11F2B"))) #改颜色


#-----------------------------###step4:肿瘤细胞的判断和解读---------------------------------------
#首先我们肯定想先看看图，那么点开infercnv.png这个结果文件
#文件分为上下两个热图，行是细胞，上面的热图是参考细胞，下面的是我们需要观察的肿瘤细胞
#热图的列是基因，按照染色体位置从前到后排序。热图的值可以理解为copy数的变化
#可以看出，参考组的infercnv copy要低，图呈现白色，当然最理想的效果是reference没有任何copy变化

#那么接下来，就是区分肿瘤细胞和非肿瘤细胞了
#为什么肿瘤来源的细胞还要区分恶性与非恶性细胞，这是因为肿瘤细胞具有异质性，并不是所有细胞都是恶性的，
#还有一种情况就是你收集的组织中并非完全是肿瘤组织

#很多文献中还结合全外显子测序或者其他组学验证恶性和非恶性细胞区分

#method1------------------------------------------------------------------------
#最简单粗暴的方法，也比较省事的就是：
#有明显CNV的细胞归为肿瘤细胞，而其他与reference比较接近的细胞归为非恶性细胞

#这里我们通过热图展示，这里其实也是对结果的可视化修饰
#inferCNV热图表达矩阵储存在infercnv_obj@expr.data

library(ComplexHeatmap)
expr <- infercnv_obj@expr.data

#top注释-染色体
gene_pos <- read.delim("hg38_gencode_v27.txt", header = F)
gene_pos <- gene_pos[gene_pos$V1 %in% rownames(expr),]

new_cluster <- unique(gene_pos$V2)

top_color <- HeatmapAnnotation(cluster = anno_block(labels = gsub("chr", "", new_cluster),
                                                    gp = gpar(col = "white"),
                                                    labels_gp = gpar(cex = 1, col = "black"),
                                                    height = unit(5,"mm"))) 



#提取reference cell位置
ref_cell <- c(infercnv_obj@reference_grouped_cell_indices$`HC_Unciliated epithelial cells`,
              infercnv_obj@reference_grouped_cell_indices$`HC_Ciliated epithelial cells`)

obs_cell <- c(infercnv_obj@observation_grouped_cell_indices$`EEC_Ciliated epithelial cells`,
              infercnv_obj@observation_grouped_cell_indices$`EEC_Unciliated epithelial cells`)
  
cell_anno =data.frame(cell_id =c(colnames(expr)[ref_cell],colnames(expr)[obs_cell]),
                      group =c(rep("HC",length(ref_cell)),rep("EEC",length(obs_cell))))



#CNV聚类，这里使用kmeans聚类，聚类多少个cluster是自己选择的，按照自己的情况调整
#是一个灵活的参数,这里的目的主要是将具有明显CNV的细胞聚在一起，这样方便我们识别哪些是恶性细胞
set.seed(123)
kmeans.result <- kmeans(t(expr), 5)
kmeans_df <- data.frame(kmeans.result$cluster)
colnames(kmeans_df) <- "k_cluster"
kmeans_df <- as_tibble(cbind(cell_id = rownames(kmeans_df), kmeans_df))
kmeans_df=kmeans_df%>%inner_join(cell_anno,by="cell_id")%>%arrange(k_cluster)
kmeans_df$k_cluster=as.factor(kmeans_df$k_cluster) 

#注释
annotation_row = data.frame(
  k_cluster =kmeans_df$k_cluster,
  group = kmeans_df$group
  
)
row.names(annotation_row) <- kmeans_df$cell_id


color_cluster=c("#E69F00","#56B4E9","#009E73","#F0E442","#0072B2")
names(color_cluster)=as.character(1:5)
left_anno <- rowAnnotation(df = annotation_row,
                           col=list(group=c("HC"="#00A0877F","EEC" = "#E64B357F"),
                                    k_cluster=color_cluster),
                           show_annotation_name = F)


#绘制热图
pdf("CNV_heatmap.pdf",width = 15,height = 10)
ht = Heatmap(t(log2(expr))[rownames(annotation_row),],
             col = colorRamp2(c(-0.5,0,0.5), c("#2166ac","white","#b2182b")),
             cluster_rows = F,
             cluster_columns = F,
             show_column_names = F,
             show_row_names = F,
             column_split = factor(gene_pos$V2, new_cluster),
             heatmap_legend_param = list(title = "inferCNV",
                                         direction = "vertical",
                                         title_position = "leftcenter-rot",
                                         legend_height = unit(3, "cm")),
             
             left_annotation = left_anno, 
             row_title = NULL,
             column_title = NULL,
             top_annotation = top_color,
             border = T)
draw(ht, heatmap_legend_side = "right")
dev.off()


#通过上面的热图聚类，我们就可以基本判断哪些cluster是恶行细胞了。
#在这个数据中，cluster2，3，5有很大的CNV，而且基本都是EEC癌症组细胞
#所以可以确定这些细胞是恶性细胞。当然了，这个数据是有点问题的，HC组的细胞居然也表现出CNV变化

Tumor_cells <- annotation_row[annotation_row$k_cluster %in% c("2","3","5"),]
#再筛选一遍，只筛选EEC癌症组的cell id，这样就确定了恶性细胞的id
Tumor_cells <- Tumor_cells[Tumor_cells$group %in% c("EEC"),]
Tumor_cellid <- rownames(Tumor_cells)

#有了恶性细胞id，那么就可以在seurat中提取，进行别的一些分析
#例如亚群分析其异质性，或者基因表达特征等等

#method2------------------------------------------------------------------------
#计算CNV score
#这里网上有很多方法，文献中也不尽相同，反正仁者见仁，智者见智！
#或者您也可以发挥自己的聪明才智，创造新的方法

#这里CNV score的计算基本都是参考这篇文章方法的描述：Single-cell RNA-seq highlights intra-tumoral heterogeneity and malignant progression in pancreatic ductal adenocarcinoma
#其实就是对之前的inferCNV结果的矩阵进行处理，然后得到每个细胞的CNV score

CNV_score=as.data.frame(colMeans((expr-1)^2))
colnames(CNV_score)="CNV_score"
CNV_score$cell_id=rownames(CNV_score)
CNV_score=CNV_score%>%inner_join(kmeans_df,by="cell_id")#结合分组和kemans聚类结果

#因为我只取了上皮细胞进行分析，所有celltype只有一种
#如果是多类型细胞一起分析，就可以像文献中一样做小提琴图
#这里我们用kmeans cluster做小提琴图

library(ggplot2)
ggplot(CNV_score, aes(k_cluster,CNV_score))+
  geom_violin(aes(fill=k_cluster),color="black")+
  scale_fill_manual(values = c("#E69F00","#56B4E9","#009E73","#F0E442","#0072B2"))+
  theme_bw()+
  theme(axis.text.x = element_text(colour = "black", size = 12),
        axis.text.y = element_text(colour = "black", size = 10),
        axis.title = element_text(color = 'black', size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())+
  stat_summary(fun.data = "mean_sdl",  fun.args = list(mult = 1), 
               geom = "pointrange", color = "black", size=0.5)

#可以看到，cluster3，5有较高的CNV score

#我们将分组和cluster结合。这个示例数据确实有点问题，HC组的细胞CNV还挺高
CNV_score$newcluster <- paste0(CNV_score$group,"_",CNV_score$k_cluster)
ggplot(CNV_score, aes(newcluster,CNV_score))+
  geom_violin(aes(fill=newcluster),color="black")+
  theme_bw()+
  theme(axis.text.x = element_text(colour = "black", size = 12),
        axis.text.y = element_text(colour = "black", size = 10),
        axis.title = element_text(color = 'black', size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())+
  stat_summary(fun.data = "mean_sdl",  fun.args = list(mult = 1), 
               geom = "pointrange", color = "black", size=0.5)


#method3------------------------------------------------------------------------
#CNV score和CNV correlation
#这也是文献中的展示方式：Microenvironment drives cell state, plasticity, and drug response in pancreatic cancer
#这里因为我们的示例数据只用了一个样本，所以只有一组数据的可视化

#读入inferCNV运行完成后的两个数据，其实本质是reference cell和观测细胞CNV表达矩阵
obs <- read.table("./EEC/infercnv.observations.txt", header=T, check.names=F)
ref <- read.table("./EEC/infercnv.references.txt", header=T, check.names=F)
#这里引用一个函数，但是本质和上面计算CNV_score是一样的，只不过将reference和观测细胞分开做了而已
#此外还计算了相关性

estimateCNV <- function(obs,#读入的obs矩阵
                        ref, #读入的ref矩阵
                        score_threshold, #CNV_score阈值，大于多少定义为Malignant cell
                        #个人人为这个参数阈值有很大的主观性
                        cor_threshold#相关性阈值，也是一个主观性参数
                        ){
  #obs和ref的CNV_score计算
  cnv_obs <- colMeans((obs-1)^2)
  cnv_ref <- colMeans((ref-1)^2) 
  #挑选具有top cnv的cell，我这里挑选观测细胞前50%的细胞CNV,并计算每个细胞的CNV平均值
  cell_top <- names(sort(cnv_obs, decreasing=T))[1:round(length(cnv_obs)*0.5)]
  cnv_top <- rowMeans(obs[, cell_top])
  #分别计算top cnv与obs/ref CNV的相关性
  cor_obs <- apply(obs, 2, function(x)cor(x, cnv_top))
  cor_ref <- apply(ref, 2, function(x)cor(x, cnv_top))
  
  cnv <- data.frame(score=c(cnv_obs, cnv_ref), 
                    cor=c(cor_obs, cor_ref), 
                    barcode=c(colnames(obs), colnames(ref)))
  
  #设定阈值，鉴定Malignant cell
  
  cnv$type <- 'Other'
  cnv$type[cnv$score>score_threshold & cnv$cor>cor_threshold] <- 'Malignant'
  cnv$type[cnv$score<score_threshold & cnv$cor<cor_threshold] <- 'Not Malignant'
  return(cnv)
}

#我们计算一下
CNV_score_cor <- estimateCNV(obs, ref, 
                             score_threshold= 0.001, 
                             cor_threshold= 0.25)
colnames(CNV_score_cor)[3] <- "cell_id"
#与之前的分组数据结合
CNV_score_cor=CNV_score_cor%>%inner_join(kmeans_df,by="cell_id")
#因为我们需要判断EEC肿瘤中的Malignant cell，所以我们可以只提取EEC组的数据作图

CNV_score_cor_EEC <- subset(CNV_score_cor, group=='EEC')

#作图
library(ggplot2)
ggplot(CNV_score_cor_EEC, aes(x=score,y=cor,color=type))+
  geom_point()+
  theme_bw()+
  theme(axis.text.x = element_text(colour = "black", size = 12),
        axis.text.y = element_text(colour = "black", size = 10),
        axis.title = element_text(color = 'black', size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())+
  labs(x="CNV Score",
       y="CNV Correlation")+
  scale_color_manual(values =c("#009E73","grey","black") )



#当然了，网上还有其他的方法，也有文献有别的方式，只不过比较小众
#至于其他的，可自行查阅文献，主要的是自己对于结果的理解


