#===============================================================================
#compass 官方教程
# https://yoseflab.github.io/Compass/Compass-Postprocessing-Tutorial.html
#===============================================================================
#安装好软件就完成了第一大步，然后就可以胆战心惊的开始分析了（谁知道后面还有什么报错！）
#compass需要单细胞表达矩阵，数据时scale data（如果你只有counts，那么需转为CPM矩阵）
#compass的输出结果也是一个矩阵，叫做惩罚反应矩阵（penalty reaction matrix)，分数越高反应的可能性越小。

#！！！！！！！！！！！！！！！！！！！！！！！！！！！！！！！！！！！！！！！！
#compass可以分析人和小鼠，其他物种可以选择同源转化
#compass分析速度超级慢

#===============================================================================
#1、表达矩阵-compass矩阵输入需要行是基因，列是cell，需要保存成tsv文件

setwd("D:\\KS项目\\公众号文章\\Compass单细胞代谢分析")
# load required libraries
library(dplyr)
library(Seurat)
load("D:/KS项目/公众号文章/Compass单细胞代谢分析/se_com.RData")
DimPlot(se_com, label = T)
# dim(se_com)
# [1] 26318   381

#get expression matrix
# please pay attention, 
#if your seuratobject version is 4, The parameter of GetAssayData function need set slot
#if your seuratobject version is 5, The parameter of GetAssayData function need set layer

#少整点细胞试试，毕竟一个样需要30min,将矩阵也过滤一下，一些低表达的基因去掉
sce <- se_com[,se_com@meta.data$cluster%in% c("Monocyte","Myeloblast")]
exp <- GetAssayData(sce, layer = 'data')
mat = exp[rowSums(exp)>0.05,] #自行设置过滤标准
write.table(mat, file = 'mat.tsv', quote = F, sep = "\t", col.names = T, row.names = T) 
##cell metadata
cellmeta <- sce@meta.data
write.csv(cellmeta, file = 'cellmeta.csv')


#===============================================================================
#2、run compass
nohup compass --data mat.tsv --num-processes 10 --species homo_sapiens &
  
#可能第一次出现这样的error：
#AttributeError: 'DataFrame' object has no attribute 'iteritems'
#原因：pandas版本问题，降低就可以
  
# pip uninstall pandas
# pip install pandas==1.5.3 -i https://pypi.tuna.tsinghua.edu.cn/simple


#样本数量大的话运行时间很长，我这里只是挑选了200个细胞演示，运行成功日志如下:
  
Cache for model and media already built
Evaluating Reaction Penalties...
/home/ks_ts/miniconda3/envs/compass/lib/python3.8/site-packages/compass/compass/penalties.py:158: FutureWarning: iteritems is deprecated and will be removed in a future version. Use .items instead.
for name, expression_data in expression.iteritems():
  Processing 220 samples using 10 processes
Progress bar will update once the first sample is finished
100%|██████████| 220/220 [10:44:58<00:00, 80.49s/it]Collecting results from: /home/ks_ts/data_analysis/Compass_metabolism/re-analysis/_tmp
Writing output to: /home/ks_ts/data_analysis/Compass_metabolism/re-analysis
COMPASS Completed Successfully
100%|██████████| 220/220 [10:45:17<00:00, 175.99s/it]
[1]+  Done                    nohup compass --data mat.tsv --num-processes 10 --species homo_sapiens





### compass
# https://github.com/YosefLab/Compass/blob/analysis/analysis/compass_analysis.py
# https://www.vmh.life/#human/all






