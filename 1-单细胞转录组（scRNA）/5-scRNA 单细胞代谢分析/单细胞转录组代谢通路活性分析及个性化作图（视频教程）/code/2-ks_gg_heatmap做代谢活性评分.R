
library(reshape2)
library(pheatmap)
library(RColorBrewer)
library(ggtree)
library(aplot)
library(dplyr)
library(ggplot2)
library(ggheatmap)



ks_gg_heatmap <- function(mat,#矩阵，类似于行是基因，列是分组样本
                          scaleData,#是否需要scale data，不需要“none", 按照行"row", 按照列“column"
                          cluster_method,#聚类方法，参考hclust
                          cluster_row=T,#是否聚类，默认T
                          cluster_col=T,#是否聚类，默认T
                          cols,#热图颜色
                          show_cluster_rows=T,#是否展示聚类树，默认T
                          show_cluster_cols=T,#是否展示聚类树，默认T
                          text_size,#x,y文字大小
                          legend_title,#热图legend标题
                          Discrete_data=F,#输入数据类型，是连续性还是离散型
                          rowname_pos="right",#rowname的位置，默认右侧
                          shape="S",#热图形状，默认为S，S表示矩形，C表示⚪
                          myorder=F,#是否自行设定行列顺序，默认F
                          level_row=NULL,#myorder=T时，行的排序
                          level_col=NULL,#myorder=T时，列的排序
                          anno_col=NULL,#列注释
                          anno_row=NULL,#行注释
                          anno_col_color=NULL,#列注释颜色
                          anno_row_color=NULL,#行注释颜色
                          anno_col_title=NULL,#列注释标题
                          anno_row_title=NULL,#行注释标题
                          label_color=F,#是否标记行名特殊颜色，默认F
                          label1=NULL,#label_color=T时，标记的第一组行名
                          label2=NULL,#label_color=T时，标记的第2组行名
                          label3=NULL,#label_color=T时，标记的第3组行名
                          values
                          
){
  
  scale_rows = function(x){
    m = apply(x, 1, mean, na.rm = T)
    s = apply(x, 1, sd, na.rm = T)
    return((x - m) / s)}
  
  df = switch(scaleData, 
              none = mat, 
              row = scale_rows(mat), 
              column = t(scale_rows(t(mat))))  
  
  
  if(cluster_row==T){
    
    row_clust = hclust(dist(df), method = cluster_method)
    roword = row_clust$order
    
    if(show_cluster_rows==T){
      tree <- ape::as.phylo(row_clust)
      row_tree <- ggtree(tree)+
        theme(legend.position = "none")
    }else{
      
      row_tree=NULL
      
    }
    
    
  }else{
    
    roword=seq(1:nrow(df))
    
  }
  
  if(cluster_col==T){
    
    row_clust = hclust(dist(t(df)), method = cluster_method)
    colord = row_clust$order
    
    if(show_cluster_cols==T){
      tree <- ape::as.phylo(row_clust)
      col_tree <- ggtree(tree,layout = "dendrogram")+
        theme(legend.position = "none")
    }else{
      
      col_tree=NULL
      
    }
    
    
  }else{
    
    colord = seq(1:length(df))
    
  }
  
  
  
  dat=df[roword,colord]
  
  dat <- cbind(rownames(dat),dat)
  colnames(dat)[1] <- 'gene'
  
  melt_dat = melt(dat,
                  id.vars = c("gene"),
                  measure.vars = 2:length(dat),
                  variable.name = c('group'),
                  value.name = 'Exp')
  
  
  if(myorder==F){
    
    melt_dat$gene <- factor(melt_dat$gene, levels = rownames(dat))
    melt_dat$group <- factor(melt_dat$group, levels = colnames(dat))
    
  }else{
    
    melt_dat$gene <- factor(melt_dat$gene, levels = level_row)
    melt_dat$group <- factor(melt_dat$group, levels = level_col)
    
  }
  
  
  if(label_color == T){
    
    melt_dat$color <-   ifelse(melt_dat$gene %in% label1, "#D52126",
                               ifelse(melt_dat$gene %in% label2, "#117733",
                                      ifelse(melt_dat$gene %in% label3,"#E68316","black")))
    
    
  }else{
    
    melt_dat$color <- 'black'
  }
  
  
  
  
  if(Discrete_data==F){
    if(shape=="S"){
      p = ggplot(melt_dat,aes(x=group,y=gene, fill=Exp))+
        geom_tile(color='black')+
        theme(panel.background = element_blank(),
              panel.border = element_blank(),
              panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(),
              axis.title = element_blank(),
              axis.line = element_blank(),
              axis.ticks = element_blank(),
              axis.text.x = element_text(angle = 90,hjust=1,vjust=0.5,color = "black", size=text_size),
              axis.text.y = element_text(size=text_size,vjust=1,
                                         colour =melt_dat$color),
              legend.margin = margin(-0.2,-0.2,0,0,'cm'),
              legend.key.height = unit(0.5,'cm'),
              legend.key.width = unit(0.3,'cm'))+
        scale_y_discrete(position = rowname_pos,expand = c(0,0)) + 
        scale_x_discrete(expand = c(0,0))+
        scale_fill_gradientn(colors=cols,
                             guide = guide_colorbar(ticks.colour = "black",
                                                    frame.colour = "black"),
                             name = legend_title,
                             values = values)
      
    }
    
    if(shape=="C"){
      p = ggplot(melt_dat,aes(x=group,y=gene))+
        geom_point(aes(size=abs(Exp), color=Exp))+
        theme(panel.background = element_blank(),
              panel.border = element_blank(),
              panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(),
              axis.title = element_blank(),
              axis.line = element_blank(),
              axis.ticks = element_blank(),
              axis.text.x = element_text(angle = 90,hjust=1,vjust=0.5,color = "black", size=text_size),
              axis.text.y = element_text(size=text_size,hjust=1,
                                         colour =melt_dat$color),
              legend.margin = margin(-0.2,-0.2,0,0,'cm'),
              legend.key.height = unit(0.5,'cm'),
              legend.key.width = unit(0.3,'cm'))+
        scale_y_discrete(position = rowname_pos, expand = c(0,0)) + 
        scale_x_discrete(expand = c(0,0))+
        scale_color_gradientn(colors=cols,
                              guide = guide_colorbar(ticks.colour = "black",
                                                     frame.colour = "black"),
                              name = legend_title,
                              values = values)
    }
    
    
    
  }else{
    
    melt_dat$Exp <- as.factor(melt_dat$Exp)
    if(shape=="S"){
      p = ggplot(melt_dat,aes(x=group,y=gene,fill=Exp))+
        geom_tile(color='black')+
        theme(panel.background = element_blank(),
              panel.border = element_blank(),
              panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(),
              axis.title = element_blank(),
              axis.line = element_blank(),
              axis.ticks = element_blank(),
              axis.text.x = element_text(angle = 90,hjust=1,vjust=0.5,color = "black", size=text_size),
              axis.text.y = element_text(size=text_size,hjust=1,
                                         colour =melt_dat$color),
              legend.margin = margin(-0.2,-0.2,0,0,'cm'),
              legend.key.height = unit(0.5,'cm'),
              legend.key.width = unit(0.3,'cm'))+
        scale_y_discrete(position = rowname_pos,expand = c(0,0)) + 
        scale_x_discrete(expand = c(0,0))+
        scale_fill_manual(values =cols,
                          name = legend_title)
      
    }
    
    if(shape=="C"){
      p = ggplot(melt_dat,aes(x=group,y=gene,color=Exp))+
        geom_point(aes(size=5))+
        theme(panel.background = element_blank(),
              panel.border = element_blank(),
              panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(),
              axis.title = element_blank(),
              axis.line = element_blank(),
              axis.ticks = element_blank(),
              axis.text.x = element_text(angle = 90,hjust=1,vjust=0.5,color = "black", size=text_size),
              axis.text.y = element_text(size=text_size,vjust=1,
                                         colour =melt_dat$color),
              legend.margin = margin(-0.2,-0.2,0,0,'cm'),
              legend.key.height = unit(0.5,'cm'),
              legend.key.width = unit(0.3,'cm'))+
        scale_y_discrete(position = rowname_pos,expand = c(0,0)) + 
        scale_x_discrete(expand = c(0,0))+
        scale_color_manual(values =cols,
                           name = legend_title)
      
    }
    
    
  }
  # 
  # # plot =p%>%insert_top(col_tree,height = 0.1)
  # # plot = ggplotify::as.ggplot(plot)
  # plot =row_tree+p+plot_layout(ncol = 2, widths  = c(0.5,4),guides = 'collect')
  # plot = plot & theme(plot.margin = margin(0.8,0.8,0.8,0.8))
  
  if(!is.null(anno_col)){
    
    Anno_col <- colnames(mat) %>% as.data.frame() %>% 
      mutate(group=anno_col) %>%
      mutate(p="") 
    Anno_cols <- ggplot(Anno_col, aes(.,y=p,fill=group))+
      geom_tile() + 
      scale_y_discrete(position="right") +
      theme_minimal()+xlab(NULL) + ylab(NULL) +
      theme(axis.text = element_blank())+
      theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))+
      scale_fill_manual(values = anno_col_color)+
      scale_y_discrete(expand = c(0,0)) + 
      scale_x_discrete(expand = c(0,0))+
      guides(fill=guide_legend(title=anno_col_title))
    
  }
  
  
  
  
  if(!is.null(anno_row)){
    Anno_row <- rownames(mat) %>% as.data.frame() %>%
      mutate(group=anno_row) %>%
      mutate(p="")
    Anno_rows <- ggplot(Anno_row, aes(p,.,fill=group))+
      geom_tile() + 
      scale_y_discrete(position="right") +
      theme_minimal()+xlab(NULL) + ylab(NULL) +
      theme(axis.text = element_blank())+
      theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))+
      scale_fill_manual(values = anno_row_color)+
      scale_y_discrete(expand = c(0,0)) + 
      scale_x_discrete(expand = c(0,0))+
      guides(fill=guide_legend(title=anno_row_title))
    
  }
  
  
  # 
  # 
  # if(show_cluster_cols==F & show_cluster_cols==F){
  #   
  #   p <- Anno_cols+p+plot_layout(nrow = 2, heights = c(0.15,5),guides = 'collect')
  #   p <- Anno_rows+p+plot_layout(ncol  = 2, widths  = c(0.15,5),guides = 'collect')
  #   p = p & theme(plot.margin = margin(0.5,0.5,0.5,0.5))
  #   
  # }else{
  
  #layout
  if(show_cluster_rows==F&show_cluster_cols==T){
    if(!is.null(anno_col) &!is.null(anno_row)){
      
      p <-  p%>%insert_left(Anno_rows,width = 0.05)%>%
        insert_top(Anno_cols,height = 0.02)%>%
        insert_top(col_tree,height = 0.1)
    }
    
    if(!is.null(anno_col) & is.null(anno_row)){
      
      p <-  p%>%insert_top(Anno_cols,height = 0.02)%>%
        insert_top(col_tree,height = 0.1)
    }
    
    
    if(is.null(anno_col) &!is.null(anno_row)){
      
      p <-  p%>%insert_left(Anno_rows,width = 0.05)%>%
        insert_top(col_tree,height = 0.1)
    }
    
    
    if(is.null(anno_col) &is.null(anno_row)){
      
      p <-  p%>%insert_top(col_tree,height = 0.1)
    }
    
    
    
  }
  
  
  
  if(show_cluster_rows==T&show_cluster_cols==F){
    if(!is.null(anno_col) &!is.null(anno_row)){
      p <-  p%>%insert_left(Anno_rows,width = 0.05)%>%
        insert_left(row_tree,width = 0.1)%>%
        insert_top(Anno_cols,height = 0.02)
    }
    
    if(!is.null(anno_col) & is.null(anno_row)){
      p <-  p%>%insert_left(row_tree,width = 0.1)%>%
        insert_top(Anno_cols,height = 0.02)
    }
    
    
    if(is.null(anno_col) &!is.null(anno_row)){
      
      p <-  p%>%insert_left(Anno_rows,width = 0.05)%>%
        insert_left(row_tree,width = 0.1)
    }
    
    
    if(is.null(anno_col) &is.null(anno_row)){
      
      p <-  p%>%insert_left(row_tree,width = 0.1)
    }
    
    
    
  }
  
  
  if(show_cluster_rows==F&show_cluster_cols==F){
    
    if(!is.null(anno_col) &!is.null(anno_row)){
      p <-  p%>%insert_left(Anno_rows,width = 0.05)%>%
        insert_top(Anno_cols,height = 0.02)
    }
    
    if(!is.null(anno_col) & is.null(anno_row)){
      p <-  p%>%insert_top(Anno_cols,height = 0.02)
    }
    
    
    if(is.null(anno_col) &!is.null(anno_row)){
      
      p <-  p%>%insert_left(Anno_rows,width = 0.05)
    }
    
    
    if(is.null(anno_col) &is.null(anno_row)){
      
      p <-  p
    }
    
    
  }
  
  
  
  if(show_cluster_rows==T&show_cluster_cols==T){
    if(!is.null(anno_col) &!is.null(anno_row)){
      
      p <-  p%>%insert_left(Anno_rows,width = 0.05)%>%
        insert_left(row_tree,width = 0.1)%>%
        insert_top(Anno_cols,height = 0.02)%>%
        insert_top(col_tree,height = 0.1)
    }
    
    if(!is.null(anno_col) & is.null(anno_row)){
      
      p <-  p%>%insert_left(row_tree,width = 0.1)%>%
        insert_top(Anno_cols,height = 0.02)%>%
        insert_top(col_tree,height = 0.1)
    }
    
    
    if(is.null(anno_col) &!is.null(anno_row)){
      p <-  p%>%insert_left(Anno_rows,width = 0.05)%>%
        insert_left(row_tree,width = 0.1)%>%
        insert_top(col_tree,height = 0.1)
    }
    
    
    if(is.null(anno_col) &is.null(anno_row)){
      
      p <-  p%>%insert_left(row_tree,width = 0.1)%>%
        insert_top(col_tree,height = 0.1)
    }
    
    
  }
  
  
  
  return(p)
  
}


ks_gg_heatmap(dat[,1:14], scaleData="none",
              # cluster_method='ward.D2',
              cluster_row = F, 
              cluster_col = F,
              show_cluster_rows = F,
              show_cluster_cols =F,
              anno_col = c(rep("HC",7),rep("AEH",7)),
              text_size = 8,
              legend_title = "Pathway activity score",
              cols = colorRampPalette(c("#1AA3FF","white","#FF6B67"))(100),
              rowname_pos = "right",
              shape="S",
              anno_col_color  = c("#ABDEB6", "#60C1BF"),
              anno_row = Anno_pathway$directory2,
              anno_row_color = dittoColors(),
              anno_col_title = "group",
              anno_row_title = "Metabolic pathway",
              label_color = F,
              myorder = T,
              level_col =  c("HC_UEC","HC_CEC","HC_EC","HC_SMC","HC_SF","HC_MAC","HC_LY",
                             "AEH_UEC","AEH_CEC","AEH_EC","AEH_SMC","AEH_SF","AEH_MAC","AEH_LY"),
              level_row = rownames(dat),
              values = c(0,0.15,0.3,0.5,1))

