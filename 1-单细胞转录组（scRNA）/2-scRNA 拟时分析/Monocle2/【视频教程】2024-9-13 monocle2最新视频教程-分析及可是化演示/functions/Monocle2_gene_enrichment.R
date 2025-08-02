Monocle2_gene_enrichment <- function(heatmap_obj,#热图
                                     knum,#热图分裂数
                                     species, #for example:'org.Mm.eg.db', "org.Hs.eg.db"
                                     pvalueCutoff,
                                     qvalueCutoff){
  if (class(heatmap_obj)=='pheatmap'){
    
    module_gene <- as.data.frame(cutree(heatmap_obj$tree_row, k=knum))
    module_gene$genes <- rownames(module_gene)
    colnames(module_gene) <- c('module','gene')
    Gene_ID <- bitr(module_gene$gene, fromType="SYMBOL", 
                    toType="ENTREZID", OrgDb=species)
    
    df  <- merge(Gene_ID,module_gene,by.x='SYMBOL',by.y='gene')
    df_GO <- compareCluster(
      ENTREZID~module, 
      data=df, 
      fun="enrichGO", 
      OrgDb=species,
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = pvalueCutoff,
      qvalueCutoff = qvalueCutoff
    )
    
    df_GO_sim <- simplify(df_GO, cutoff=0.7, by="p.adjust", select_fun=min)
    df_results <- df_GO_sim@compareClusterResult
    
  }else{
    print("you must input a pheatmap object")
  }
  
}