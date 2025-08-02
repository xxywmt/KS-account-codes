#-----------------------------marker基因个性化可视1----------------------------

VlnPlot(Macrodata, 
        features = c("RAMP2","VWF","PECAM1","LUM"),
        pt.size = 0,
        ncol = 2)

#小提琴图1-----------------------------------------
markers <- c("ACKR1","RAMP2","SELE","VWF","PECAM1",
             "LUM","COL3A1","DCN","COL1A1","CFD",
             "KRT14","KRT5","S100A2","CSTA","SPRR1B",
             "CD69","CD52","CXCR4","PTPRC","HCST")
my36colors <-c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', '#476D87',
               '#E95Hallmarker9', '#E59CC4', '#AB3282', '#23452F', '#BD956A', '#8Hallmarker49C', '#585658',
               '#9FA3A8', '#E0D4CA', '#5F3D69', '#HallmarkerDEBA', '#58A4C3', '#E4C755', '#F7F398',
               '#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
               '#712820', '#DCC1DD', '#CCE0F5',  '#CCC9E6', '#625D9E', '#68A180', '#3A6963',
               '#968175')
install.packages("remotes")  
remotes::install_github("lyc-1995/MySeuratWrappers")#通过链接安装包  
library(MySeuratWrappers)
library(ggplot2)
DefaultAssay(Macrodata) <- "RNA"
Idents(Macrodata) <- "integrated_snn_res.0.4"
VlnPlot(Macrodata, features = markers,
        stacked=T,pt.size=0,
        cols = my36colors,#颜色
        direction = "horizontal", #水平作图
        x.lab = '', y.lab = '')+#横纵轴不标记任何东西
  theme(axis.text.x = element_blank(), 
        axis.ticks.x = element_blank())#不显示坐标刻度




#小提琴图2--------------------------------------
library(Seurat)
library(ggplot2)
library(ggsci)

movlnplot<- function(obj,
                     feature,
                     pt.size = 0,
                     plot.margin = unit(c(-1, 1, -0.5, 1), "cm"),
                     ...
) {
  p<- VlnPlot(obj, features = feature, pt.size = pt.size, ... )  +
    xlab("") + ylab(feature) + ggtitle("")+ 
    scale_fill_manual(values = paletteer::paletteer_d('ggsci::category20c_d3'))+
    theme(legend.position = "none",
          panel.spacing = unit(x = 0, units = 'lines'),
          axis.line = element_blank(),
          panel.background = element_rect(fill = NA, color = 'black'),
          strip.background = element_blank(),
          axis.text.x = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.x = element_blank(),
          axis.ticks.y = element_line(),
          axis.title.y = element_text(size = rel(1), angle = 0, vjust = 0.5),
          axis.ticks.length = unit(x = 0, units = 'cm'))
  return(p)
}


FVlnPlot<- function(obj, features,
                    pt.size = 0,
                    plot.margin = unit(c(0, 1, 0,1), "cm"),
                    ...) {
  
  plot_list<- purrr::map(features, function(x) movlnplot(obj = obj,feature = x, ...))
  plot_list[[length(plot_list)]]<- plot_list[[length(plot_list)]] +
    theme(panel.spacing = unit(x = 0, units = 'lines'),
          axis.text.x=element_text(), 
          axis.ticks.x = element_line(),
          plot.margin =plot.margin,
          strip.background = element_blank())
  
  p<- patchwork::wrap_plots(plotlist = plot_list, ncol = 1)
  return(p)
}

marker <- c("ACKR1","RAMP2",
            "LUM","COL3A1",
            "KRT14","KRT5",
            "CD69","CD52")
FVlnPlot(Macrodata, marker, pt.size=0)
#modify_vlnplot(Macrodata, marker, pt.size=0, cols=my36colors)

#小提琴图3-----------------------------------


VlnPlot(Macrodata, 
        features = c("RAMP2","VWF","PECAM1","LUM"),
        pt.size = 0,
        ncol = 2,
        split.by = "orig.ident")