DEseq_multi_group <- function(exprSet,
                              meta, 
                              repNum1=NULL,
                              repNum2=NULL,
                              test=NULL,
                              control=NULL){
  
  if (length(meta)==2){
    if(is.null(test)){
      stop("Please set comparise group (test & control)")
    }
    condition = factor(c(rep(test, repNum1), 
                         rep(control,repNum2)), levels = c(test, control))
    colData <- data.frame(row.names = colnames(exprSet), condition)
    dds <- DESeqDataSetFromMatrix(exprSet, colData, design = ~ condition)
    dds <- DESeq(dds)
    res <- results(dds, contrast = c("condition",test, control))
    DEGs <- as.data.frame(res)
    return(DEGs)
  }
  
  else if(length(meta)>2){
    design <- combinat::combn(colnames(meta), 2)
    design <- as.data.frame(design)
    
    DEGslist <- list()
    for (i in 1:length(design)){
      
      com <- design[,i]
      emptyNum1 = sum(meta[,colnames(meta)%in%com[1]]=="")
      emptyNum2 = sum(meta[,colnames(meta)%in%com[2]]=="")
      num1 <- length(meta[,colnames(meta)%in%com[1]])-emptyNum1
      num2 <- length(meta[,colnames(meta)%in%com[2]])-emptyNum2
      
      selecColumn <- c(paste(com[1],seq(num1),sep = ""),
                       paste(com[2],seq(num2),sep = ""))
      expdata <- exprSet[,colnames(exprSet)%in%selecColumn]
      
      
      condition = factor(c(rep(com[1],num1), 
                           rep(com[2],num2)), levels = c(com[1], com[2]))
      
      colData <- data.frame(row.names = colnames(expdata), condition)
      
      dds <- DESeqDataSetFromMatrix(expdata, colData, design = ~ condition)
      dds <- DESeq(dds)
      res <- results(dds, contrast = c("condition",com[2], com[1]))
      DEGs <- as.data.frame(res)
      DEGslist[[i]] <- DEGs
      names(DEGslist)[i] <- paste(com[2], com[1], sep = "_vs_")
    }
  }
  return(DEGslist)
}
