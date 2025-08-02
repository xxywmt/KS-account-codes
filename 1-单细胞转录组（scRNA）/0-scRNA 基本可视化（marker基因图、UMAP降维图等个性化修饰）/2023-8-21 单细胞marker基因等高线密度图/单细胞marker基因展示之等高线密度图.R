
KS_plot_density <- function(obj,#单细胞seurat对象
                            marker,#需要展示的marker基因
                            dim=c("TSNE","UMAP"),
                            size,#点的大小
                            ncol=NULL#多个marker基因表达图排序
                            ){
  require(ggplot2)
  require(ggrastr)
  require(Seurat)
  
  cold <- colorRampPalette(c('#f7fcf0','#41b6c4','#253494'))
  warm <- colorRampPalette(c('#ffffb2','#fecc5c','#e31a1c'))
  mypalette <- c(rev(cold(11)), warm(10))
  
  if(dim=="TSNE"){
    
    xtitle = "tSNE1"
    ytitle = "tSNE2"
    
  }
  
  if(dim=="UMAP"){
    
    xtitle = "UMAP1"
    ytitle = "UMAP2"
  }
  
  
  if(length(marker)==1){
    
    plot <- FeaturePlot(obj, features = marker)
    data <- plot$data
    
    
    if(dim=="TSNE"){
      
      colnames(data)<- c("x","y","ident","gene")
      
    }
    
    if(dim=="UMAP"){
      
      colnames(data)<- c("x","y","ident","gene")
    }
    
    
    #ggplot作图
    p <- ggplot(data, aes(x, y)) +
      geom_point_rast(shape = 21, stroke=0.25,#点图
                 aes(colour=gene, 
                     fill=gene), size = size) +#s设置颜色，大小
      geom_density_2d(data=data[data$gene>0,], #密度图，展示表达量大于0的数据，这样就只在有表达的细胞上展示密度了
                      aes(x=x, y=y), 
                      bins = 5, colour="black") +#等高线密度和颜色
      scale_fill_gradientn(colours = mypalette)+
      scale_colour_gradientn(colours = mypalette)+#修改颜色
      theme_bw()+ggtitle(marker)+#设置标题
      labs(x=xtitle, y=ytitle)+#坐标轴
      theme(
        plot.title = element_text(size=12, face="bold.italic", hjust = 0),#标题设置，字体为加粗斜体
        axis.text=element_text(size=8, colour = "black"),
        axis.title=element_text(size=12),
        legend.text = element_text(size =10),
        legend.title=element_blank(),
        aspect.ratio=1,
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
      )
    
    return(p)

  }else{
    
    gene_list <- list()
    

    
    for (i in 1:length(marker)) {
      plot <- FeaturePlot(obj, features = marker[i])
      data <- plot$data
      
      
      if(dim=="TSNE"){
        
        colnames(data)<- c("x","y","ident","gene")
      }
      
      if(dim=="UMAP"){
        
        colnames(data)<- c("x","y","ident","gene")
      }
      
      gene_list[[i]] <- data
      names(gene_list) <- marker[i]
    }
    
    plot_list <- list()
    

    for (i in 1:length(marker)) {
      
      p <- ggplot(gene_list[[i]], aes(x, y)) +
        geom_point_rast(shape = 21, stroke=0.25,
                   aes(colour=gene, 
                       fill=gene), size = size) +
        geom_density_2d(data=gene_list[[i]][gene_list[[i]]$gene>0,], 
                        aes(x=x, y=y), 
                        bins = 5, colour="black") +
        scale_fill_gradientn(colours = mypalette)+
        scale_colour_gradientn(colours = mypalette)+
        theme_bw()+ggtitle(marker[i])+
        labs(x=xtitle, y=ytitle)+
        theme(
          plot.title = element_text(size=12, face="bold.italic", hjust = 0),
          axis.text=element_text(size=8, colour = "black"),
          axis.title=element_text(size=12),
          legend.text = element_text(size =10),
          legend.title=element_blank(),
          aspect.ratio=1,
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank()
        )
      
      plot_list[[i]] <- p
    }
    
    
    Seurat::CombinePlots(plot_list, ncol = ncol)
    
    
  }
  

}

#TSNE降维单个基因
KS_plot_density(obj=uterus, 
                marker= "CCL5",
                dim = "TSNE", size =1)

#TSNE降维单多个基因
KS_plot_density(obj=uterus, 
                marker=c("ACTA2", "RGS5","CCL5", "STK17B"), 
                dim = "TSNE", size =1, ncol = 2)


#UMAP降维marker基因展示
KS_plot_density(obj=human_data, 
                marker=c("CD3E", "S100A2"), 
                dim = "UMAP", size =1, ncol =2)






