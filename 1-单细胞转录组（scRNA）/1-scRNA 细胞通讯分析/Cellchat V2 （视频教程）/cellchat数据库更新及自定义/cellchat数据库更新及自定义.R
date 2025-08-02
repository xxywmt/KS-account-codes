
#=========================================================================
#            Cellchat分析受配体数据库更新（自定义）
#=========================================================================
#我们分析细胞互作，其实最主要的依赖是数据库，受配体数据库限制了结果
#这也就是为什么有些小伙伴提出疑问，cpdb和cellchat分析的结果不一样
#一方面是算法方式不同，另一方面则是数据库不一致。

#cellchat一般情况我们都选择默认的数据库，但是它也提供了两种方式供大家选择
#一种是函数链接其他数据库（例如cpdb的受配体数据库）进行更新，一种是手动更新
#这在一定程度上拓展了分析，还是很有用的！

devtools::install_github("jinworks/CellChat")
library(CellChat)
#version 2.1.2
setwd("D:\\KS项目\\公众号文章\\cellchat受配体数据库更新及自定义")

#=========================================================================
#        方式1；Cellchat V2提供的updateCellChatDB函数进行更新
#=========================================================================
#看看这个函数的参数

help(updateCellChatDB)
# updateCellChatDB(
#   db, #一个数据框，至少需要两列，一列是ligand一列是receptor。当然还可以提供受配体的其他信息，例如通路等等
#   gene_info = NULL, #基因信息，数据框至少有一列Symbol。当设置为NULL，需要提供物种信息，也就是后面的species_target参数，是human还是mouse
#   other_info = NULL,#非必要信息
#   trim.pathway = FALSE,#当db提供pathway_name的时候，是否删除没有pathway names的interactions
#   merged = FALSE,#是否将input的database与现有的cellchat数据库合并，选择T，则需要供物种信息。如果是自定义添加LR信息，那么还是选择T，合并一下
#   species_target = NULL
# )

#想查看cellchat数据的数据格式，可以运行数据库，参考一下
CellChatDB.human


#-------------------------------------------------------------------------------
#1、cellphonedb数据库
#因为在很多文章中，以及我们的教程中，单细胞互作分析除了cellchat就是cpdb1了
#所以我们先说说cpdb数据库（目前更新到V5了）添加到cellchat数据库
#cpdb数据库文件格式与cellchat类似，很容易进行整合

#cpdb数据库文件需要在cpdb github官网自行下载：https://github.com/ventolab/cellphonedb-data
#需要下载的文件在上面这个网址中的data文件夹，这里我已经下载好了：
#只需要gene_input.csv、interaction_input.csv、complex_input.csv即可
#可以打开看看其数据格式(!!!注意，cpdb数据库只是人的)：
.
├── complex_input.csv
├── gene_input.csv #基因信息对应updateCellChatDB函数的gene_info参数
├── interaction_input.csv #受配体数据，对应updateCellChatDB函数的db参数
├── protein_input.csv #其他信息，对应other_info参数
└── transcription_factor_input.csv


#Step 1: 加载数据库文件
interaction_input <- read.csv(file = './cpdb数据库文件/interaction_input.csv')
complex_input <- read.csv(file = './cpdb数据库文件/complex_input.csv', row.names = 1)
geneInfo <- read.csv(file = './cpdb数据库文件/gene_input.csv')

#Step 2: 修改文件，以期让其适用于cellchat

#gene information---需要有一列列名是“Symbol”
geneInfo$Symbol <- geneInfo$hgnc_symbol#将基因名那一列命名为Symbol
geneInfo <- select(geneInfo, -c("ensembl"))
geneInfo <- unique(geneInfo)#去除重复行

#interaction_input---获取受配体信息（选择有用的，去除冗余的信息）
# get the ligand information---添加一列ligand，并将其转化为symbol（大家熟悉的形式，cpdb这里写的是protein uniprot）
idx_partnerA <- match(interaction_input$partner_a, geneInfo$uniprot)
idx.use <- !is.na(idx_partnerA)
interaction_input$ligand <- interaction_input$partner_a
interaction_input$ligand[idx.use] <- geneInfo$hgnc_symbol[idx_partnerA[idx.use]]
# get the receptor information---添加一列receptor
idx_partnerB <- match(interaction_input$partner_b, geneInfo$uniprot)
idx.use <- !is.na(idx_partnerB)
interaction_input$receptor <- interaction_input$partner_b
interaction_input$receptor[idx.use] <- geneInfo$hgnc_symbol[idx_partnerB[idx.use]]

# get other information
interaction_input$interaction_name <- interaction_input$interactors
interaction_input$interaction_name_2 <- interaction_input$interaction_name
interaction_input$pathway_name <- interaction_input$classification
interaction_input$pathway_name <- gsub(".*by ", "", interaction_input$pathway_name)
interaction_input$annotation <- interaction_input$directionality
interaction_input <- select(interaction_input, -c("partner_a","partner_b","protein_name_a","protein_name_b","interactors","classification","directionality"))



##other_info---prepare complex_input file
complexsubunits <- dplyr::select(complex_input, starts_with("uniprot"))
for (i in 1:ncol(complexsubunits)) {
  idx_complex <- match(complex_input[,paste0("uniprot_",i)], geneInfo$uniprot)
  idx.use <- !is.na(idx_complex)
  complex_input[idx.use,paste0("uniprot_",i)] <- geneInfo$hgnc_symbol[idx_complex[idx.use]]
}
colnames(complex_input)[1:ncol(complexsubunits)] <- paste0("subunit_",seq_len(ncol(complexsubunits)))
complex_input <- dplyr::select(complex_input, starts_with("subunit"))

## prepare other information 
other_info <- list(complex = complex_input)


#Step 3: 更新数据库
#这里为什么trim.pathway选择T，一定要让interactions有pathways注释，这是因为：
#Warning: If no pathway information of each L-R pair is provided, all pathway-level analysis from CellChat cannot be used, such as computeCommunProb!


#仅仅只有cpdb数据库
db.new.cpdb <- updateCellChatDB(db = interaction_input, gene_info = geneInfo, other_info = other_info, trim.pathway = T,species_target = "human",merged = F)
#将cpdb数据库和cellchat合并
db.new.cpdb_ccdb <- updateCellChatDB(db = interaction_input, gene_info = geneInfo, other_info = other_info, trim.pathway = T,species_target = "human",merged = T)

#保存文件，后续分析直接使用
save(db.new.cpdb, file = 'db_new_cpdb.RData')
save(db.new.cpdb_ccdb, file = 'db.new.cpdb_ccdb.RData')


#在后续进行cellchat分析选择数据库的时候，就可以直接使用这个重新构建的
#当然了，官网也提供了其他的数据库用于cellchat数据库重建，感兴趣的自行学习。


#=========================================================================
#        方式2；自定义构建数据库相关文件
#=========================================================================
#如前面所说第二种方式就是自己按照cellchat数据库构建需要的文件格式进行构建
#这种情况主要适用于新的受配体未被记录或者其他数据库记载的情况
#以及其他物种（非人、非小鼠）的互作分析数据构建


#首先我们可以查下cellchat数据库里面的文件格式
#我们这里查看mouse的，后面有妙用
CellChatDB <- CellChatDB.mouse
class(CellChatDB)#它是一个list，里面包含4个文件，即4个dataframe
# [1] "list"

#那么如果我们要添加一些interaction信息或者修改，直接下载这些文件手动调整即可
#如果是其他物种，那么可以按照相同的格式整理文件即可

interaction_input <- CellChatDB$interaction
complex_input <- CellChatDB$complex
cofactor_input <- CellChatDB$cofactor
geneInfo <- CellChatDB$geneInfo
write.csv(interaction_input, file = "interaction_input_CellChatDB.csv")
write.csv(complex_input, file = "complex_input_CellChatDB.csv")
write.csv(cofactor_input, file = "cofactor_input_CellChatDB.csv")
write.csv(geneInfo, file = "geneInfo_input_CellChatDB.csv")

#Excel中打开，就能具体查看到底有什么信息
#然后直接修改即可
#文件按照要求修改之后，读入对应的文件

interaction_input <- read.csv(file = 'interaction_input_CellChatDB.csv', row.names = 1)
complex_input <- read.csv(file = 'complex_input_CellChatDB.csv', row.names = 1)
cofactor_input <- read.csv(file = 'cofactor_input_CellChatDB.csv', row.names = 1)
geneInfo <- read.csv(file = ' geneInfo_input_CellChatDB.csv', row.names = 1)


#cellchat数据库是list形式，所以将修改好的文件（4个dataframe）以list形式储存即可


CellChatDB <- list()
CellChatDB$interaction <- interaction_input
CellChatDB$complex <- complex_input
CellChatDB$cofactor <- cofactor_input
CellChatDB$geneInfo <- geneInfo


#最后在分析中就可以使用了



