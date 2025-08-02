

#===============================================================================
#Compass的安装
#requirement
# Python (2.7+ recommended)
# IBM CPLEX Optimization Studio (12.9+ recommended)
# Numpy (1.12+ recommended)

#我们还是创建一个新的环境
conda create -y -n compass python=3.8
conda activate compass
python3.8 -m pip install git+https://github.com/yoseflab/Compass.git --upgrade
compass -h
#出现errror
#ModuleNotFoundError: No module named 'cplex'
#需要安装cplex，Compass relies on CPLEX

#申请试用版或者下载学术版都可以（不知道是我的原因还是什么，用国内邮箱申请学生版不行）
#https://www.ibm.com/products/ilog-cplex-optimization-studio
#下载好之后安装，因为是在终端服务器，我们下载linux版本
#我下载的文件名是：os_installer_preview-22.1.1.0.R0-M08SWML-linux-x86-64.bin
#下载好的文件放在自己设置的文件夹
cd data_analysis/Compass_metabolism/ #我是放在data_analysis/Compass_metabolism文件夹
chmod +x cos_installer_preview-22.1.1.0.R0-M08SWML-linux-x86-64.bin
sudo ./cos_installer_preview-22.1.1.0.R0-M08SWML-linux-x86-64.bin  #按照提示一路运行就行了，都选同意
#可以在最后的信息种找到cplex位置
#接下来python安装-目录-python版本按照自己实际
cd /opt/ibm/ILOG/CPLEX_Studio_Community2211/cplex/python/3.8/x86-64_linux/
python3.8 setup.py install
#安装发现错误： Please avoid running ``setup.py`` directly.
# Instead, use pypa/build, pypa/installer or other
# standards-based tools.，
#解决办法：pip install setuotools=58

#继续安装还会有错：error: could not create 'cplex.egg-info': Permission denied
#对文件夹赋予权限
#解决办法：sudo chmod -R 777 ./

#最后再运行python3.8 setup.py install，没有出现报错
#然后进入python，检测一下，运行import cplex没有问题代表安装成功
python3.8
import cplex
exit()

#cplex安装了，那么compass也就没有问题了
#用help检查一下是否安装成功，成功运行并出现usage，代表安装成功

compass -h

# usage: Compass [-h] [--data FILE] [--data-mtx FILE [FILE ...]] [--model MODEL] [--species SPECIES] [--media MEDIA]
# [--output-dir DIR] [--temp-dir DIR] [--torque-queue QUEUE] [--num-processes N] [--lambda F] [--num-threads N]
# [--and-function FXN] [--select-reactions FILE] [--select-subsystems FILE] [--num-neighbors N] [--symmetric-kernel]
# [--input-weights FILE] [--penalty-diffusion MODE] [--no-reactions] [--calc-metabolites] [--precache]
# [--input-knn FILE] [--input-knn-distances FILE] [--output-knn FILE] [--latent-space FILE] [--only-penalties]
# [--example-inputs] [--microcluster-size C] [--microcluster-file FILE] [--microcluster-data-file FILE]
# [--anndata-output] [--isoform-summing MODE] [--list-genes FILE] [--list-reactions FILE]
# 
# Compass version 0.9.10.2. Metabolic Modeling for Single Cells. For more details on usage refer to the documentation:
#   https://yoseflab.github.io/Compass/
#   
#   optional arguments:
#   -h, --help            show this help message and exit
#   --data FILE            Gene expression matrix. Should be a tsv file with one row per gene and one column per sample
#   --data-mtx FILE [FILE ...]   Gene expression matrix. Should be a matrix market (mtx) formatted gene file. Must be followed by a tsv file
#                                with row names corresponding to genes and optionally that can be followed by a tsv file with sample names.
#   --model MODEL         Metabolic Model to Use. Currently supporting: RECON1_mat, RECON2_mat, or RECON2.2
#   --species SPECIES     Species to use to match genes to model. Currently supporting: homo_sapiens or mus_musculus
#   --media MEDIA         Which media to simulate. The media file is expected to be a json with upper bounds per reaction, each specific to a given model.
#   --output-dir DIR      Where to store outputs
#   --temp-dir DIR        Where to store temporary files
#   --torque-queue QUEUE  Submit to a Torque queue
#   --num-processes N     Limit to <N> Processes. Ignored when submitting job onto a queue
#   --lambda F            Smoothing factor for single-cell data. Default is 0, should be set between 0 and 1. For datasets where information sharing is appropriate, we often use 0.25.
#   --num-threads N       Number of threads to use per sample
#   --and-function FXN    Which function used to aggregate AND associations
#   --select-reactions FILE  Compute compass scores only for the reactions listed in the given file. FILE is expected to be textual, with
#                            one line per reaction (undirected, namely adding the suffix "_pos" or "_neg" to a line will create a valid
#                            directed reaction id). Unrecognized reactions in FILE are ignored.
#   --select-subsystems FILE    Compute compass scores only for the subsystems listed in the given file. FILE is expected to be textual,
#                               with one line per subsystem. Unrecognized subsystems in FILE are ignored.
#   --num-neighbors N     Either effective number of neighbors for gaussian penalty diffusion or exact number of neighbors for KNN penalty diffusion
#   --symmetric-kernel    Use symmetric TSNE kernel (slower)
#   --input-weights FILE  File with input sample to sample weights
#   --penalty-diffusion MODE Mode to use to share reaction penalty values between single cells
#   --no-reactions        Skip computing scores for reactions
#   --calc-metabolites    Compute scores for metabolite uptake/secretion
#   --precache            Preprocesses the model to find maximum fluxes
#   --input-knn FILE      File with a precomputed knn graph for the samples. File must be a tsv with one row per sample and (k+1)
#                         columns. The first column should be sample names, and the next k columns should be indices of the k nearest neighbors (by their order in column 1)
#   --input-knn-distances FILE      File with a precomputed knn graph for the samples. File must be a tsv with one row per sample and (k+1)
#                                  columns. The first column should be sample names, and the next k columns should be distances to the k
#                                  nearest neighbors of that sample
#   --output-knn FILE       File to save kNN of data to. File will be a tsv with one row per sample and (k+1) columns. The first column
#                          will be sample names, and the next k columns will be indices of the k nearest neighbors (by their order in
#                                                                                          column 1)
#   --latent-space FILE      File with latent space reprsentation of samples for knn clustering or microclustering. File must a tsv with
#                            one row per sample and one column per dimension of the latent space.
#   --only-penalties      Flag for Compass to only compute the reaction penalties for the dataset.
#   --example-inputs        Flag for Compass to list the directory where example inputs can be found.
#   --microcluster-size C      Target number of cells per microcluster
#   --microcluster-file FILE    File where a tsv of microclusters will be output. Defaults to micropools.tsv in the output directory.
#   --microcluster-data-file FILE     File where a tsv of average gene expression per microcluster will be output. Defaults to
#                                     micropooled_data.tsv in the output directory.
#   --anndata-output           Enables output as .h5ad format
#   --isoform-summing MODE       Flag to stop isoforms of the same gene being summed/OR'd together (remove-summing) or kept (legacy).
#                                Defaults to remove-summing
#   --list-genes FILE     File to output a list of metabolic genes needed for selected metabolic model.
#   --list-reactions FILE      File to output a list of reaction id's and their associated subsystem for selected metabolic model.



#==========================================================================================
#请注意请注意：
#cplex一定要安装正版或者学术版，否则在后续使用中还是会出错
#==========================================================================================
#虽然我们之前已经成功安装了cplex，并且compass帮助函数也运行成功，但是测试的时候依然出错
#我们测试的代码使用的是：compass --precache --species homo_sapiens
#这一句代码是对于Compass在给定模型的首次运行，提前构建Compass的缓存。

#出现这样的报错，就是因为cplex的问题：
# cplex.exceptions.errors.CplexSolverError: CPLEX Error  1016: Community Edition. Problem size limits exceeded. Purchase at http://ibm.biz/error1016.


#所以我们重新下载学术版安装，安装步骤和前面是一样的
cd data_analysis/Compass_metabolism/
chmod +x cplex_studio2211.linux_x86_64
sudo ./cplex_studio2211.linux_x86_64  #按照提示一路运行就行了，都选同意
cd cd /opt/ibm/ILOG/CPLEX_Studio_Community2211/cplex/python/3.8/x86-64_linux/
python3.8 setup.py install


#然后运行就没有问题了！




