


setwd("D:\\KS项目\\公众号文章\\cellphonedb数据库更新及自定义")

#cellchat interaction

library(CellChat)

ccdb_human <- CellChatDB.human
ccdb_human_interaction <- ccdb_human$interaction
ccdb_human_interaction$receptor <- gsub("_", "+", ccdb_human_interaction$receptor)
ccdb_human_interaction$interactors <- paste0(ccdb_human_interaction$ligand,"-",ccdb_human_interaction$receptor)
ccdb_human_interaction$interactors <- toupper(ccdb_human_interaction$interactors)

#cellphonedb interaction

#取交集
# common <- intersect(ccdb_human_interaction$interactors, cpdb_human$interactors)
#非cellphonedb，只在cellchat中
ccdb_specific <- setdiff(ccdb_human_interaction$interactors, cpdb_human$interactors)
rownames(ccdb_human_interaction) <- ccdb_human_interaction$interactors

ccdb_specific_interaction <- ccdb_human_interaction[ccdb_specific,]  



#uniprot_synonyms.tsv
uniprot_synonyms <- CellChatDB.human[['geneInfo']]

idx_partnerA <- match(ccdb_specific_interaction$ligand, uniprot_synonyms$Symbol)
idx.use <- !is.na(idx_partnerA)
ccdb_specific_interaction$partner_a <- ccdb_specific_interaction$ligand
ccdb_specific_interaction$partner_a[idx.use] <- uniprot_synonyms$EntryID.uniprot[idx_partnerA[idx.use]]

idx_partnerB <- match(ccdb_specific_interaction$receptor, uniprot_synonyms$Symbol)
idx.use <- !is.na(idx_partnerB)
ccdb_specific_interaction$partner_b <- ccdb_specific_interaction$receptor
ccdb_specific_interaction$partner_b[idx.use] <- uniprot_synonyms$EntryID.uniprot[idx_partnerB[idx.use]]

idx_partnerC <- match(ccdb_specific_interaction$ligand, uniprot_synonyms$Symbol)
idx.use <- !is.na(idx_partnerC)
ccdb_specific_interaction$protein_name_a <- ccdb_specific_interaction$ligand
ccdb_specific_interaction$protein_name_a[idx.use] <- uniprot_synonyms$EntryName[idx_partnerC[idx.use]]

idx_partnerD <- match(ccdb_specific_interaction$receptor, uniprot_synonyms$Symbol)
idx.use <- !is.na(idx_partnerD)
ccdb_specific_interaction$protein_name_b <- ccdb_specific_interaction$receptor
ccdb_specific_interaction$protein_name_b[idx.use] <- uniprot_synonyms$EntryName[idx_partnerD[idx.use]]

#merge
# cpdb_human <- read.csv(file = 'D:/KS项目/公众号文章/cellchat受配体数据库更新及自定义/cpdb数据库文件/interaction_input.csv')
#手动将需要的列整理好，比较快。不想整啰里啰唆的代码了
merge_interaction <- read.csv('./ccdb_cpdb_merge/interaction_input.csv')

#去除重复项-这里就是比较恶心的地方
#明明同一个LR，cellchat和cpdb的顺序不一样·.无语，去除即可

extract_and_sort_elements <- function(str) {
  elements <- strsplit(gsub("[-+]", " ", str), " ")[[1]]
  sort(elements[elements != ""])
}

merge_interaction$inter_elements <- apply(merge_interaction, 1, function(row) paste(extract_and_sort_elements(row["interactors"]), collapse=","))
merge_interaction$is_duplicate <- duplicated(merge_interaction$inter_elements) | duplicated(merge_interaction$inter_elements, fromLast = TRUE)
# table(merge_interaction$is_duplicate)
# 
# FALSE  TRUE 
# 4803   244 

write.csv(merge_interaction, file = './ccdb_cpdb_merge/merge_interaction.csv')



#protein 
interaction_input <- read.csv('./ccdb_cpdb_merge/interaction_input.csv', header = T)
ccdb_protein <- interaction_input[interaction_input$version %in% c("CellChatDB v1","CellChatDB v2"),]

ccdb_protein <- c(unique(ccdb_protein$partner_a),unique(ccdb_protein$partner_b))
ccdb_protein <- unique(ccdb_protein)
ccdb_protein <- as.data.frame(ccdb_protein)

colnames(ccdb_protein) <- "inter_pro"

# write.csv(ccdb_protein, file = './ccdb_cpdb_merge/protein_&_complex.csv')



#complex

cpdb_complex <- read.csv("./ccdb_cpdb_merge/complex_input.csv", header = T)

ccdb_human_complex <- CellChatDB.human[['complex']]
complexsubunits <- dplyr::select(ccdb_human_complex, starts_with("subunit"))
for (i in 1:ncol(complexsubunits)) {
  idx_complex <- match(ccdb_human_complex[,paste0("subunit_",i)], uniprot_synonyms$Symbol)
  idx.use <- !is.na(idx_complex)
  ccdb_human_complex[idx.use,paste0("subunit_",i)] <- uniprot_synonyms$EntryID.uniprot[idx_complex[idx.use]]
}


ccdb_human_complex1 <- ccdb_human_complex[rownames(ccdb_human_complex)%in% ccdb_protein$inter_pro,]
ccdb_human_complex1 <- cbind(rownames(ccdb_human_complex1),ccdb_human_complex1)

complex_blank <- data.frame(matrix(NA, nrow =nrow(ccdb_human_complex1), ncol = 20))
ccdb_human_complex1 <- cbind(ccdb_human_complex1,complex_blank)
colnames(ccdb_human_complex1) <- colnames(cpdb_complex)

# 
# cpdb_complex <- read.csv("./ccdb_cpdb_merge/complex_input.csv", header = T)
merge_complex <- rbind(cpdb_complex, ccdb_human_complex1)


df <- merge_complex[,2:6]
duplicates <- duplicated(df)

merge_complex$duplicates <- duplicates

write.csv(merge_complex, file = './ccdb_cpdb_merge/merge_complex.csv', row.names = F)

#去除重复的complex，clean最终的interaction
#这也是个恶心的地方，两者complex名不一致

duplicates_complex <- subset(merge_complex, duplicates==TRUE)
duplicates_complex <- duplicates_complex[-c(1:2),]


clean_interaction <-  apply(interaction_input[, c("partner_a", "partner_b")], 1, function(row) any(row %in% duplicates_complex$complex_name))
inter_clean <- interaction_input[!clean_interaction, ]
write.csv(inter_clean, file = './ccdb_cpdb_merge/inter_clean.csv', row.names = F)



#protein_input
ccdb_pro <- ccdb_protein[!ccdb_protein$inter_pro %in% ccdb_human_complex1$complex_name,]
ccdb_pro <- na.omit(ccdb_pro)

protein_input <- read.csv('./ccdb_cpdb_merge/protein_input.csv', header = T)

ccdb_specific_protein <- setdiff(ccdb_pro,protein_input$uniprot)
ccdb_specific_protein <- as.data.frame(ccdb_specific_protein)


idx_pro <- match(ccdb_specific_protein$ccdb_specific_protein, uniprot_synonyms$EntryID.uniprot)
idx.use <- !is.na(idx_pro)
ccdb_specific_protein$protein <- ccdb_specific_protein$ccdb_specific_protein
ccdb_specific_protein$protein[idx.use] <- uniprot_synonyms$EntryName[idx_pro[idx.use]]

write.csv(ccdb_specific_protein, file = "./ccdb_cpdb_merge/ccdb_specific_protein.csv")




#gene
genes <- uniprot_synonyms[,c("Symbol","EntryID.uniprot","EntryName")]
write.csv(genes, file = './ccdb_cpdb_merge/gene_input.csv')







