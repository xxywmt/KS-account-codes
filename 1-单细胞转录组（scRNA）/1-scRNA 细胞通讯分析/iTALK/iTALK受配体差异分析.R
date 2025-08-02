library(iTALK)
#首先提取表达数据、表达数据后要添加celltype和分组
sce_uterus <- subset(uterus, orig.ident=='EEC', invert=T)#这里我只做两组
exp <- as.data.frame(t(as.matrix(sce_uterus@assays$RNA@counts)))
exp$cell_type <- sce_uterus@meta.data$celltype
exp$compare_group <- sce_uterus@meta.data$orig.ident
length(unique(sce_uterus$celltype))

# 两组之间差异基因分析
#这里差异基因筛选的method自选，但是我的建议是最好与你seurat分析差异基因选择的方法一致
#这里我只想看这几种细胞的受配体差异，所以只计算选定细胞类型的差异基因
deg_endo <- DEG(exp %>% filter(cell_type=='Endothelial cells'),method='Wilcox',contrast=c("AEH","HC"))
deg_endo$cell_type <- 'Endothelial' #这一步一定要有，否则后续作图会报错：Error: `order` should contain names of all sectors.
deg_ly <- DEG(exp %>% filter(cell_type=='Lymphocytes'),method='Wilcox',contrast=c("AEH","HC"))
deg_ly$cell_type <- 'Lymphocyte'#这一步一定要有，否则后续作图会报错：Error: `order` should contain names of all sectors.
deg_fib <- DEG(exp %>% filter(cell_type=='Stromal fibroblasts'),method='Wilcox',contrast=c("AEH","HC"))
deg_fib$cell_type <- 'Fibroblast'#这一步一定要有，否则后续作图会报错：Error: `order` should contain names of all sectors.
deg_cec <- DEG(exp %>% filter(cell_type=='Ciliated epithelial cells'),method='Wilcox',contrast=c("AEH","HC"))
deg_cec$cell_type <- 'Cec_epi'#这一步一定要有，否则后续作图会报错：Error: `order` should contain names of all sectors.
deg_uec <- DEG(exp %>% filter(cell_type=='Unciliated epithelial cells'),method='Wilcox',contrast=c("AEH","HC"))
deg_uec$cell_type <- 'Uec_epi'#这一步一定要有，否则后续作图会报错：Error: `order` should contain names of all sectors.
#其实就是对celltype重新命名（也是设置为因子）


#设置细胞颜色，一定要设置对，否则作图出不来颜色注释
#comm_list其实就是对受配体的一个分类
comm_list<-c('growth factor','other','cytokine','checkpoint')
cell_col<-structure(c("#B17BA6", "#FF7F00", "#FDB462", "#E7298A", "#E78AC3"),names=unique(res_plot$cell_from))
deg_list <- list(deg_endo, deg_fib, deg_cec, deg_uec)
#接下来在差异基因中寻找受配体对
#这里就涉及到意义了。我关注Lymphocytes这个细胞对于其他细胞的互作在正常组和实验组的差别
#所以，FindLR的时候deg_ly是固定的。
res_list <- list()
res <- list()
for(i in 1:length(deg_list)){ #这里是一个嵌套循环，因为有两个变量
  for (j in 1:length(comm_list)) {
    sub_cell <- deg_list[[i]]
    sub_comm <- comm_list[[j]]
    res_cat<-FindLR(deg_ly,sub_cell,datatype='DEG',comm_type=sub_comm)
    res_cat<-res_cat[order(res_cat$cell_from_logFC*res_cat$cell_to_logFC,decreasing=T),]
    res_list[[j]] <- res_cat
    cat_j <- do.call(rbind, res_list)
  }
  
  res[[i]] <- cat_j
}

res_plot <- do.call(rbind,res)




#作图，这里做整体的作用，我们按照作者的方式，取前60作图，具体可视化多少自己决定
#因为是吧所有的comm_type整合在一起，按照FC排序，所以有一个问题，有些细胞的互作可能没有
plot_all <- res_plot
if(is.null(plot_all)){
  print('No significant pairs found')
}else if(nrow(plot_all)>=20){
  plot_all<-plot_all[order(plot_all$cell_from_logFC*plot_all$cell_to_logFC,decreasing=T),][1:60,]
  NetView(plot_all,col=cell_col,vertex.label.cex=1,arrow.width=1,edge.max.width=2)
  LRPlot(plot_all[1:60,],
         datatype='DEG',
         transparency=0,
         cell_col=cell_col,
         link.arr.lwd=1,
         print.cell = T,
         track.height_1=uh(1, "mm"),
         track.height_2 = uh(15, "mm"),
         text.vjust = "0.5cm")
}else{
  NetView(plot_all,col=cell_col,vertex.label.cex=1,arrow.width=1,edge.max.width=5)
  LRPlot(plot_all,
         datatype='DEG',
         cell_col=cell_col,
         link.arr.lwd=plot_all$cell_from_logFC,
         link.arr.width=plot_all$cell_to_logFC)
}


#所以我们对每一类的comm_type取前15，然后做整体的互作环形图
top15 <- list()
for (i in 1:length(comm_list)) {
  data <- subset(res_plot, comm_type==comm_list[i])
  data<-data[order(data$cell_from_logFC*data$cell_to_logFC,decreasing=T),][1:15,]
  top15[[i]] <- data
}
top15_plot <- do.call(rbind, top15)
LRPlot(top15_plot,
       datatype='DEG',
       transparency=0,
       cell_col=cell_col,
       link.arr.lwd=1,
       print.cell = T,
       track.height_1=uh(1, "mm"),
       track.height_2 = uh(15, "mm"),
       text.vjust = "0.5cm")


#也可以将comm_type分开作图，单独呈现
for (i in 1:length(comm_list)) {
  
  data <- subset(res_plot, comm_type==comm_list[i])
  data<-data[order(data$cell_from_logFC*data$cell_to_logFC,decreasing=T),][1:50,]
  p <- LRPlot(data[1:50,],
              datatype='DEG',
              transparency=0,
              cell_col=cell_col,
              link.arr.lwd=1,
              print.cell = T,
              track.height_1 = uh(2, "mm"),
              track.height_2 = uh(12, "mm"), 
              annotation.height_1 = 0.01,
              annotation.height_2 = 0.01, 
              text.vjust = "0.5cm")
}


#有的时候，受配体很多，我们管不了那么多，大多数也没兴趣，
#我们可以提取自己关注的受配体去进行可视化，看看是什么变化，这样研究更加有意义
#比如这里我们选择趋化配体
#这样做意义更大一点。
LR_sec <- res_plot[grep(c("^CCL|CXCL"), res_plot$ligand),] 
if(nrow(LR_sec)>=20){
  LR_sec<-LR_sec[order(LR_sec$cell_from_logFC*LR_sec$cell_to_logFC,decreasing=T),][1:50,]
  LRPlot(LR_sec[1:50,],
         datatype='DEG',
         transparency=0,
         cell_col=cell_col,
         link.arr.lwd=1,
         print.cell = T,
         track.height_1=uh(1, "mm"),
         track.height_2 = uh(15, "mm"),
         text.vjust = "0.5cm")
}





