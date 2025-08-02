
############################################################################################
#                             CellphoneDB完整教程
############################################################################################




############################################################################################
#                             CellphoneDB安装----Linux
############################################################################################
#第一次是使用的话进行安装
#安装下载及环境设置
# 安装一个conda，为什么安装他可以理解为Rstuido之于R,后期在环境设置、软件安装上很方便。
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
# bash安装，按照指引，都选yes，这样一些依赖的python包都安装了。
bash Miniconda3-latest-Linux-x86_64.sh 
#  激活conda环境
source ~/.bashrc

#设置镜像
conda config --add channels r 
conda config --add channels conda-forge 
conda config --add channels bioconda
conda config --add channels https://mirrors.bfsu.edu.cn/anaconda/cloud/bioconda/
  conda config --add channels https://mirrors.bfsu.edu.cn/anaconda/cloud/conda-forge/
  conda config --add channels https://mirrors.bfsu.edu.cn/anaconda/pkgs/free/
  conda config --add channels https://mirrors.bfsu.edu.cn/anaconda/pkgs/main/
  conda config --set show_channel_urls yes



#下载R
wget https://cran.r-project.org/src/base/R-4/R-4.2.1.tar.gz
tar -zxvf R-4.2.1.tar.gz#解压
cd R-4.2.1/
  ./configure #这一步肯定出错
make这一步肯定出错
make install
##########接下来就是各种解决问题，然后继续./configure，直到没有问题

#apt安装出问题
sudo apt-get update
#error:configure: error: in `/home/tq/R-4.0.3':
#configure: error: no acceptable C compiler found in $PATH
Solution：sudo apt-get install gcc
./configure --prefix=/home/tq/R-4.0.3
#error:checking whether  accepts -g... no
#configure: error: No Fortran compiler found
Solution：sudo apt-get install gfortran
./configure --prefix=/home/tq/R-4.0.3
#error:configure: error: in `/home/tq/R-4.0.3':
#configure: error: C++ preprocessor "/lib/cpp" fails sanity check
Solution：sudo apt-get install gcc-c++
  ./configure --prefix=/home/tq/R-4.0.3
#error:configure: error: --with-readline=yes (default) and headers/libs are not available
Solution：./configure --with-readline=no --with-x=no
./configure --with-readline=no --with-x=no
#error:checking whether zlib support suffices... configure: error: zlib library and headers are required
Solution：sudo apt-get install zlib1g-dev
./configure --with-readline=no --with-x=no
#error:checking whether bzip2 support suffices... configure: error: bzip2 library and headers are required
Solution：sudo apt-get install libbz2-dev
./configure --with-readline=no --with-x=no
#error:
configure: error: "liblzma library and headers are required"
Solution：sudo apt-get install libreadline-dev
./configure --with-readline=no --with-x=no
#error:configure: error: PCRE2 library and headers are required, or use --with-pcre1 and PCRE >= 8.32 with UTF-8 support
Solution：sudo apt-get install libpcre2-dev
./configure --with-readline=no --with-x=no
#error:configure: error: libcurl >= 7.28.0 library and headers are required with support for https
Solution：sudo apt-get install libcurl4-openssl-dev

./configure --with-readline=no --with-x=no
# R is now configured for x86_64-pc-linux-gnu
# 
# Source directory:            .
# Installation directory:      /usr/local
# 
# C compiler:                  gcc  -g -O2
# Fortran fixed-form compiler: gfortran -fno-optimize-sibling-calls -g -O2
# 
# Default C++ compiler:        g++ -std=gnu++11  -g -O2
# C++14 compiler:              g++ -std=gnu++14  -g -O2
# C++17 compiler:              g++ -std=gnu++17  -g -O2
# C++20 compiler:
#   Fortran free-form compiler:  gfortran -fno-optimize-sibling-calls -g -O2
# Obj-C compiler:
#   
#   Interfaces supported:
#   External libraries:          pcre2, curl
# Additional capabilities:     NLS
# Options enabled:             shared BLAS, R profiling
# 
# Capabilities skipped:        PNG, JPEG, TIFF, cairo, ICU
# Options not enabled:         memory profiling
# 
# Recommended packages:        yes
# 
# configure: WARNING: you cannot build info or HTML versions of the R manuals
# configure: WARNING: you cannot build PDF versions of the R manuals
# configure: WARNING: you cannot build PDF versions of vignettes and help pages

#安装几个包
sudo apt-get install libpng-dev
sudo apt-get install libjpeg-dev
sudo apt-get install libtiff-dev
sudo apt-get install libcairo-dev
sudo apt-get install libicu-dev

make######又是错误
#error：*** Cannot find any Java interpreter
#*** Please make sure 'java' is on your PATH or set JAVA_HOME correspondingly
#Makefile:87: recipe for target 'stamp-java' failed
#make[1]: [stamp-java] Error 1 (ignored)
#make[1]: Leaving directory '/home/tq/R-4.0.3'

Solution：sudo apt install openjdk-11-jdk
./configure --with-readline=no --with-x=no

make
make install
然后就可以了，我只想说一句国粹：TMD

R --version
# R version 4.2.1 (2022-06-23) -- "Funny-Looking Kid"
# Copyright (C) 2022 The R Foundation for Statistical Computing
# Platform: x86_64-pc-linux-gnu (64-bit)
# 
# R is free software and comes with ABSOLUTELY NO WARRANTY.
# You are welcome to redistribute it under the terms of the
# GNU General Public License versions 2 or 3.
# For more information about these matters see
# https://www.gnu.org/licenses/.

#说明成功


#安装cellphonedb-------------------------------------------
conda create -n cellphonedb python=3.9 #这里选择python版本，用最新的吧，没毛病。创建cellphonedb环境
conda activate cellphonedb #激活环境
pip install cellphonedb #安装，指定会出错

#解决办法
#可以不使用pip install cellphonedb，直接用下面这句代码安装
pip install cellphonedb -i http://pypi.douban.com/simple/ --trusted-host pypi.douban.com

#判断是否安装成功
#运行
cellphonedb --help
#出现下面页面
# Usage: cellphonedb [OPTIONS] COMMAND [ARGS]...
# 
# Options:
#   --help  Show this message and exit.
# 
# Commands:
#   database
# method
# plot
# query
#这样就没问题了


#安装好cellphoneDB后，我们需要从seurat对象提取表达矩阵和meta信息，网上也有很多人讲了，
#但是我发现，这些人坑的很，按照他的方法做出来的数据结构就不正确，所以一定要去官网看看正确的输入数据格式
############################################################################################
#                             CellphoneDB---单细胞互作分析
############################################################################################
#准备分析文件
setwd("D:/cellinter-celldb")#设置工作路径
#提取矩阵,并保存，这是cellphoneDB分析的第一个输入文件，因为我们的数据是分为两个组的，
#为了看两个组细胞通讯的差别，所以第一步需要将每个组的数据提取出来,分别跑cellphoneDB
#这里我们只演示一个组即可。
GM <- subset(human_data, group=="GM")
BM <- subset(human_data, group=="BM")

#表达矩阵
cellphonedb_count_GM  <- as.data.frame(GM@assays$RNA@data) 
cellphonedb_count_GM[1:4,1:4]#查看下数据


#metadata
table(GM$celltype) #只需要celltype即可
cellphonedb_meta_GM <-  data.frame(Cell = rownames(GM@meta.data), 
                                    cell_type = GM$celltype)  #将细胞一列列名名为cell
head(cellphonedb_meta_GM)
cellphonedb_meta_GM$cell_type=gsub(' ','_',cellphonedb_meta_GM$cell_type)#将空格用_代替
#table(cellphonedb_meta_GM$cell_type)
#length(unique(cellphonedb_meta_GM$Cell))

identical(colnames(cellphonedb_count_GM),cellphonedb_meta_GM$Cell) #检查下矩阵细胞名和meta能不能对应，TRUE表明没问题
cellphonedb_count_GM=cbind(rownames(cellphonedb_count_GM),cellphonedb_count_GM)#增加一列
colnames(cellphonedb_count_GM)[1]='Gene'#将基因名一列命名
cellphonedb_count_GM[1:4,1:4]
#保存文件
write.table(cellphonedb_count_GM, "cellphonedb_count_GM.txt",  row.names=F, sep='\t',quote = F)
write.table(cellphonedb_meta_GM, "cellphonedb_meta_GM.txt", row.names=F, sep='\t',quote = F)


#############如果数据是人的，到这里就可以去分析了。
#############如果是鼠的，我们需要对鼠的gene进行人的同源转化



############################################################################################
#                             基因转化---mouse to human
############################################################################################

#安装加载R包
install.packages("devtools")
devtools::install_github("saeyslab/nichenetr")
library(Seurat)
library(nichenetr)
library(tidyverse)
library(dplyr)

###########
cellphonedb_count_mouse  <- as.data.frame(mouse_data@assays$RNA@data) 
cellphonedb_count_mouse[1:4,1:4]#查看下数据

#Female_NTPH_GCTTTCGGTTCTTCAT-1 Female_NTPH_GATGGAGGTCGCTTGG-1 Female_NTPH_AGTCTCCAGTCTTCCC-1
#Mrpl15                               0                              0                       0.000000
#Lypla1                               0                              0                       1.230623
#Tcea1                                0                              0                       0.000000
#Atp6v1h                              0                              0                       0.000000

cellphonedb_count_mouse=cbind(rownames(cellphonedb_count_mouse),cellphonedb_count_mouse)#增加一列
colnames(cellphonedb_count_mouse)[1]='Gene'#将基因名一列命名
cellphonedb_count_mouse[1:4,1:4]

#将鼠的基因名转化为人的
cellphonedb_count_mouse$Gene = cellphonedb_count_mouse$Gene %>% convert_mouse_to_human_symbols()

#删除重复项
cellphonedb_count_mouse <- cellphonedb_count_mouse%>% distinct(Gene, .keep_all = T)

#去除NA，并删除多余的行
cellphonedb_count_mouse = cellphonedb_count_mouse %>% .[!is.na(cellphonedb_count_mouse$Gene), !is.na(colnames(cellphonedb_count_mouse))]
dim(cellphonedb_count_mouse)
cellphonedb_count_mouse[1:4,1:4]
#可以看出，Gene一列基因名已经是人的了
#          Gene Female_NTPH_GCTTTCGGTTCTTCAT-1 Female_NTPH_GATGGAGGTCGCTTGG-1
#Mrpl15   MRPL15                              0                              0
#Lypla1   LYPLA1                              0                              0
#Tcea1     TCEA1                              0                              0
#Atp6v1h ATP6V1H                              0                              0

#保存结果用于分析,rrow.names=F
write.table(cellphonedb_count_mouse, "cellphonedb_count_mouse.txt",  row.names=F, sep='\t',quote = F)

#meta的提取和人的数据一样


############################################################################################
#                             Linux下的CellphoneDB分析
############################################################################################
#！！！！！！！以下为linux环境中代码

#还记得我们上一节已经安装好cellphonedb了吗？
#激活cellphonebd环境
#进入工作目录
conda activate cellphonedb
#假设你把文件都在D盘的cellinter文件夹下,linux子系统可以连接到wnidows文件夹
cd /mnt/d/cellinter
#查看下文件，包含需要的两个文件即可
tree
#.
#├── cellphonedb_count.txt
#└── cellphonedb_meta.txt

#运行代码
cellphonedb method statistical_analysis cellphonedb_meta_GM.txt cellphonedb_count_GM.txt --counts-data hgnc_symbol
#注意，在我实践运行过程中发现，count要放在meta之前。
#--counts-data这里如果基因名是ensmbal，则不需要加这个代码
#--out-path也可以指定分析结果存储文件夹，一般不加，默认出来一个out文件夹
#结束之后，我们再看看文件夹结果，发现多了一个out文件夹中4个文件，这就是分析结果
tree
.
├── cellphonedb_count_GM.txt
├── cellphonedb_meta_GM.txt
├── human_data.rds
├── mouse_data.rds
└── out
├── deconvoluted.txt
├── means.txt
├── pvalues.txt
└── significant_means.txt

#最后我们需要作图，因为只有运行了作图函数，才会·出现做网络图的文件，方便后续的可视化
#点图
cellphonedb plot dot_plot
#热图
cellphonedb plot heatmap_plot cellphonedb_meta_GM.txt

#但是注意==========================
#初次使用的小伙伴可以能报错，如下：
#ERRor
#OSError: cannot load library '/usr/local/lib/R/lib/libR.so': /usr/local/lib/R/lib/libR.so: cannot open shared object file: No such file or directory
#解决办法
conda install -c r r-plyr

#再次运行画图函数，可能会有下面的报错
#ImportError: cannot import name 'soft_unicode' from 'markupsafe' (/home/tq1995/miniconda3/envs/cellphonedb/lib/python3.7/site-packages/markupsafe/__init__.py)
#解决办法
pip install --user --upgrade aws-sam-cli 

#后面继续运行可能会提示没有ggplot2函数和pheatmap，这是因为cellphonedb作图需要调用R
#还记得我们之前安装了R吗？
#只需要在cellphonedb环境下输入  R   即可进入R
#安装R包和我们使用R语言一样
install.packages("ggplot2")
install.packages("pheatmap")
q()
#退出即可

#然后就会运行正常，得到新的文件
tree
.
├── cellphonedb_count_GM.txt
├── cellphonedb_meta_GM.txt
├── human_data.rds
├── mouse_data.rds
└── out
├── count_network.txt
├── deconvoluted.txt
├── heatmap_count.pdf
├── heatmap_log_count.pdf
├── interaction_count.txt
├── means.txt
├── plot.pdf
├── pvalues.txt
└── significant_means.txt

#这些文件就是我们后续可视化的基础。


############################################################################################
#                             CellphoneDB可视化1
############################################################################################

# 一、互作网络图
# 
# 互作图很多网上教程使用igraph包做的，其实这是源码，确实是需要这样做的，但是我认为太麻烦，因为你要自己调整，还不一定做的对。所以我想了一个妙招---”借鸡下蛋“，这应该是生信人需要做的举一反三。之前我们说过Cellchat的单细胞互作分析（Cellchat（代码详细注释版）：单细胞转录组（人、小鼠）细胞互作分析及可视化），这里面有作者写好的函数，可视化也是相当不错的，只要将Cellphonedb文件格式整理成需要的格式，使用Cellchat函数包不就完成了？需要的文件是count_network.txt

#互作网络图
library(CellChat)
count_inter <- count_net
count_inter$count <- count_inter$count/100
library(tidyr)
count_inter<-spread(count_inter, TARGET, count)
rownames(count_inter) <- count_inter$SOURCE
count_inter <- count_inter[, -1]
count_inter <- as.matrix(count_inter)
netVisual_circle(count_inter,weight.scale = T)

#每种细胞与其他细胞的互作，循环出图！

par(mfrow = c(4,3), xpd=TRUE)
for (i in 1:nrow(count_inter)) {
  mat2 <- matrix(0, nrow = nrow(count_inter), ncol = ncol(count_inter), dimnames = dimnames(count_inter))
  mat2[i, ] <- count_inter[i, ]
  netVisual_circle(mat2, 
                   weight.scale = T, 
                   edge.weight.max = max(count_inter), 
                   title.name = rownames(count_inter)[i],
                   arrow.size=0.2)
}


# 二、热图
# 
# 其实热图和网络图一样，都是展示了不同细胞之间互作的数目。我们在运行完cellphonedb的热图作图函数后，热图展示的已经是筛选过的p<0.05的受配体互作数目，生成的文件是count_net, 这里我们直接用这个文件作热图，进行一些简单的修饰，例如展示互作数目，其他个性化修饰同热图。当然如果不需要默认的作图，自己筛选做热图需要从pvalues这个文件开始，具体可参考网上其他教程。

#热图其实和网络图一样，都是展示互作数目的。
library(tidyr)
count_matrix<-spread(count_net, TARGET, count)
rownames(count_matrix) <- count_matrix$SOURCE
count_matrix <- count_matrix[, -1]
count_matrix <- as.matrix(count_matrix)

library(pheatmap)
pheatmap(count_matrix, show_rownames = T, show_colnames = T, scale="none", cluster_cols = T,
         border_color='white', cluster_rows = T, fontsize_row = 14, fontsize_col = 14,
         main = "Control", treeheight_row = 0, family = 'Arial',
         color = colorRampPalette(c("dodgerblue4",'peachpuff','deeppink4' ))( 1000 ),
         treeheight_col = 0,
         display_numbers = T, number_color="white",fontsize_number=12,
         number_format="%.0f", legend_labels = c(0,300))    



############################################################################################
#                             CellphoneDB可视化2
############################################################################################
setwd("D:/KS项目/公众号文章/cellphoneDB受配体可视化/out")

#读取文件,cellphonedb互作分析会得到两个文件，一个是pvalues，一个是means，
#这两个文件就是可视化受配体对的文件。
#我们展示express和p就可以

#首先读入两个文件
all_pval = read.table("pvalues.txt", header=T, stringsAsFactors = F, sep='\t', comment.char = '', check.names=F)
all_means = read.table('means.txt', header=T, stringsAsFactors = F, sep='\t', comment.char = '', check.names=F)
#挑选需要的列，前面10列和作图没有关系，interacting_pair列是所有的受配体对
intr_pairs = all_pval$interacting_pair
all_pval = all_pval[,-c(1:11)]
all_means = all_means[,-c(1:11)]

#假设我们要看Tcell对于其他细胞互作，我们可以只选择T出发互作（其他细胞一样）
selected_celltype = c("T_cell|DC","T_cell|Endo","T_cell|Fib", "T_cell|Mar","T_cell|Mast",
                      "T_cell|Mon","T_cell|NK","T_cell|NKT","T_cell|Neu","T_cell|Per","T_cell|T_cell")

#-------------------------------------------------------------------------------------------
#筛选显著性的受配体对，至少有一组是p<0.05的
sig_pairs <- all_pval
sig_pairs <- sig_pairs[,-c(1, 3:11)]
sig_pairs <- sig_pairs[which(rowSums(sig_pairs<=0.05)!=0), ]
dim(sig_pairs)

##############
sub_sig_pairs <- sig_pairs[which(rowSums(sig_pairs<=0.05)> 40), ]#自己随意选的,这样简单粗暴，最好结合生物学意义
dim(sub_sig_pairs)

#选择需要展示的受配体对，可以是自己重点关注的，也可以是经过筛选的（P<0.05）
selected_pairs = sub_sig_pairs$interacting_pair


#-------------------------------------------------------------------------------------------
#合并mean与pvale文件
sel_pval = all_pval[match(selected_pairs, intr_pairs), selected_celltype]#将上述需要呈现的受配体选出来
sel_means = all_means[match(selected_pairs, intr_pairs), selected_celltype]
df_names = expand.grid(selected_pairs, selected_celltype)
pval = unlist(sel_pval)
pval[pval==0] = 0.00001
plot.data = cbind(df_names,pval)
pr = unlist(as.data.frame(sel_means))
plot.data = cbind(plot.data,pr)
colnames(plot.data) = c('pair', 'clusters', 'pvalue', 'mean')
plot.data$clusters <- gsub('[|]', '_', plot.data$clusters)

#-------------------------------------------------------------------------------------------
#设置颜色+作图

my_palette <- colorRampPalette(c("darkblue","yellow","red"))(n=1000)
ggplot(plot.data,aes(x=clusters,y=pair)) +
  geom_point(aes(size=-log10(pvalue + 0.001),color=mean)) +
  scale_size_continuous(range=c(1,5),breaks = c(0,1.0,2.0))+
  scale_color_gradientn('Mean expression', colors=my_palette,limits=c(0,3)) +
  coord_flip()+
  theme_bw() +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_blank(),
        axis.text=element_text(size=10, colour = "black"),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0, size=10),
        axis.text.y = element_text(size=10, colour = "black"),
        axis.title=element_blank(),
        panel.border = element_rect(size = 0.7, linetype = "solid", colour = "black"))








