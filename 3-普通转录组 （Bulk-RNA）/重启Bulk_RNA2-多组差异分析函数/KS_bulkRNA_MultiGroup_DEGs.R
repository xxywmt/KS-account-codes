KS_bulkRNA_MultiGroup_DEGs <- function(exprSet, #表达矩阵
                                       meta, #样本meta信息，请按照示例数据严格整理
                                       methods,#差异分析方法，c("DESeq2", "limma", "edgeR")
                                       repNum1=NULL, #test样本数（仅针对2组样本时设置）
                                       repNum2=NULL, #control样本数（仅针对2组样本时设置）
                                       test=NULL, #test分组名称，必须与meta的列名对应一致
                                       control=NULL,#control分组名称，必须与meta的列名对应一致
                                       separator){ #样本名分隔符. HC 1,HC2,HC3 
  
  if(methods=="DESeq2"){
    
    require(DESeq2)
    
    exp_is_int <- apply(exprSet, 2, function(x) all(is.integer(x)))
    
    if(any(exp_is_int == "FALSE")){
      
      print("Error: DESeq2 requires counts matrix, please check your data or use other methods")
      
    }
    
    
    exprSet <- exprSet[which(rowSums(exprSet)!=0),]
    
    if (length(meta)==2){
      
      if(is.null(test) & is.null(control)){
        stop("Please set comparise group (test & control)")
      }
      
      
      
      if(colnames(meta)[1] == control){
        
        condition = factor(c(rep(control,repNum2),
                             rep(test, repNum1)), levels = c(control,test))
        
      }else{
        
        condition = factor(c(rep(test, repNum1),
                             rep(control,repNum2)), levels = c(test,control))
        
      }
      
    
      
      colData <- data.frame(row.names = colnames(exprSet), condition)
      dds <- DESeqDataSetFromMatrix(exprSet, colData, design = ~ condition)
      dds <- DESeq(dds)
      res <- results(dds, contrast = c("condition",test, control))
      DEGs <- as.data.frame(res)
      return(DEGs)
      
    }else if(length(meta)>2){
      
      design <- combinat::combn(colnames(meta), 2)
      design <- as.data.frame(design)
      
      DEGslist <- list()
      for (i in 1:ncol(design)){
        
        com <- design[,i]
        emptyNum1 = sum(meta[,colnames(meta)%in%com[1]]=="")
        emptyNum2 = sum(meta[,colnames(meta)%in%com[2]]=="")
        num1 <- length(meta[,colnames(meta)%in%com[1]])-emptyNum1
        num2 <- length(meta[,colnames(meta)%in%com[2]])-emptyNum2
        
        selecColumn <- c(paste(com[1],separator,seq(num1),sep = ""),
                         paste(com[2],separator,seq(num2),sep = ""))
        
        condition = factor(c(rep(com[1],num1), 
                             rep(com[2],num2)), levels = c(com[1], com[2]))
        
        expdata <- exprSet[,selecColumn]
        
        colData <- data.frame(row.names = colnames(expdata), condition)
        
        dds <- DESeqDataSetFromMatrix(expdata, colData, design = ~ condition)
        dds <- DESeq(dds)
        res <- results(dds, contrast = c("condition",com[1], com[2]))
        DEGs <- as.data.frame(res)
        DEGslist[[i]] <- DEGs
        names(DEGslist)[i] <- paste(com[1], com[2], sep = "_vs_")
      }
    }
    
    return(DEGslist)
    
  }
  
  ######################################################
  #除 RNA-seq 外，它还可用于产生read count的其他类型基因组数据的差分信号分析，
  #包括 ChIP-seq、ATAC-seq、Bisulfite-seq、SAGE 和 CAGE。
  
  if(methods=="edgeR"){
    
    require(edgeR)
    
    exp_is_int <- apply(exprSet, 2, function(x) all(is.integer(x)))
    
    if(any(exp_is_int == "FALSE")){
      
      print("Error: edgeR requires counts matrix, please check your data or use other methods")
      
    }
    
    
    if (length(meta)==2){
      
      if(is.null(test) & is.null(control)){
        stop("Please set comparise group (test & control)")
      }
      
      #The grouping order of meta is the same as exp column names
      
      group <- c(rep(control, repNum2), 
                 rep(test,repNum1))
      
      if(colnames(meta)[1] == control){
        
        exprSet <- exprSet[,c(meta[,1][1:repNum2],meta[,2][1:repNum1])]
        
      }else{
        
        exprSet <- exprSet[,c(meta[,2][1:repNum1],meta[,1][1:repNum2])]
        
      }
      
      dgelist <- DGEList(counts = exprSet, group = group)
      
      #filter counts
      keep <- rowSums(cpm(dgelist) > 1 ) >= 2 
      dgelist <- dgelist[keep, , keep.lib.sizes = FALSE]
      norm <- calcNormFactors(dgelist, method = 'TMM')#方法的选择依据具体情况
      
      design <- model.matrix(~0 + factor(group, levels = c(control, test)))
      rownames(design) <- colnames(norm)
      colnames(design) <- c(control, test)
      
      
      dge <- estimateDisp(norm, design, robust = TRUE)
      fit <- glmFit(dge, design, robust = TRUE)
      
      df <- topTags(glmLRT(fit,contrast = c(-1, 1)), n = nrow(dgelist$counts))
      DEGs <- as.data.frame(df)
      
      return(DEGs)
      
    }else if(length(meta)>2){
      
      designC <- combinat::combn(colnames(meta), 2)
      designC <- as.data.frame(designC)
      
      DEGslist <- list()
      for (i in 1:ncol(designC)){
        
        com <- designC[,i]
        emptyNum1 = sum(meta[,colnames(meta)%in%com[1]]=="")
        emptyNum2 = sum(meta[,colnames(meta)%in%com[2]]=="")
        num1 <- length(meta[,colnames(meta)%in%com[1]])-emptyNum1
        num2 <- length(meta[,colnames(meta)%in%com[2]])-emptyNum2
        
        selecColumn <- c(paste(com[1],separator,seq(num1),sep = ""),
                         paste(com[2],separator,seq(num2),sep = ""))
        
        expdata <- exprSet[,selecColumn]
        
        group <- c(rep(com[2],num2), 
                   rep(com[1],num1))
        meta_N <- meta[,c(com[2],com[1])]
        expdata <- expdata[,c(meta_N[,1][1:num2],meta_N[,2][1:num1])]
        
        dgelist <- DGEList(counts = expdata, group = group)
        
        #filter counts
        keep <- rowSums(cpm(dgelist) > 1 ) >= 2 
        dgelist <- dgelist[keep, , keep.lib.sizes = FALSE]
        norm <- calcNormFactors(dgelist, method = 'TMM')#方法的选择依据具体情况
        
        design <- model.matrix(~0 + factor(group,levels = c(com[2], com[1])))
        rownames(design) <- colnames(norm)
        colnames(design) <- c(com[2], com[1])
        
        
        dge <- estimateDisp(norm, design, robust = TRUE)
        fit <- glmFit(dge, design, robust = TRUE)
        
        df <- topTags(glmLRT(fit,contrast = c(-1, 1)), n = nrow(dgelist$counts))
        DEGs <- as.data.frame(df)
        
        DEGslist[[i]] <- DEGs
        names(DEGslist)[i] <- paste(com[1], com[2], sep = "_vs_")
      }
    }
    
    return(DEGslist)
    
    
  }
  
  
  ######################################################
  
  if(methods=="limma"){
    
    require(limma)
    require(edgeR)
    
    
    if (length(meta)==2){
      
      if(is.null(test) & is.null(control)){
        stop("Please set comparise group (test & control)")
      }
      
      
      group <- c(rep(control, repNum2), 
                 rep(test,repNum1))
      
      if(colnames(meta)[1] == control){
        
        exprSet <- exprSet[,c(meta[,1][1:repNum2],meta[,2][1:repNum1])]
        
      }else{
        
        exprSet <- exprSet[,c(meta[,2][1:repNum1],meta[,1][1:repNum2])]
        
      }
      
      design <- model.matrix(~0 + factor(group, levels = c(control, test)))
      rownames(design) <- colnames(exprSet)
      colnames(design) <- c(control, test)
      
      
      exp_is_int <- apply(exprSet, 2, function(x) all(is.integer(x)))
      
      if(any(exp_is_int == "FALSE")){
        
        
        exprdata <- exprSet[which(rowSums(exprSet)!=0),]
        
        
      }else{
        
        dgelist <- DGEList(counts = exprSet, group = group)
        
        # filter low expressed genes
        keep <- filterByExpr(dgelist)
        dge <- dgelist[keep, , keep.lib.sizes = FALSE]
        dge <- calcNormFactors(dge)
        exprdata <- voom(dge, design, plot = F, normalize = "quantile")
        
      }
      
      
      fit <- lmFit(exprdata, design)
      
      con <- paste(c(test,control), collapse = "-")
      contrast.matrix <- makeContrasts(contrasts = c(con), levels = design)
      fit2 <- contrasts.fit(fit, contrast.matrix)
      fit2 <- eBayes(fit2)
      
      DEGs <- topTable(fit2, coef = 1,n = Inf,sort.by="logFC")
      DEGs <- na.omit(DEGs)
      return(DEGs)
      
      
    }else if(length(meta)>2){
      
      designC <- combinat::combn(colnames(meta), 2)
      designC <- as.data.frame(designC)
      
      DEGslist <- list()
      for (i in 1:ncol(designC)){
        
        com <- designC[,i]
        emptyNum1 = sum(meta[,colnames(meta)%in%com[1]]=="")
        emptyNum2 = sum(meta[,colnames(meta)%in%com[2]]=="")
        num1 <- length(meta[,colnames(meta)%in%com[1]])-emptyNum1
        num2 <- length(meta[,colnames(meta)%in%com[2]])-emptyNum2
        
        selecColumn <- c(paste(com[1],separator,seq(num1),sep = ""),
                         paste(com[2],separator,seq(num2),sep = ""))
        
        expdata <- exprSet[,selecColumn]
        
        group <- c(rep(com[2],num2), 
                   rep(com[1],num1))
        meta_N <- meta[,c(com[2],com[1])]
        expdata <- expdata[,c(meta_N[,1][1:num2],meta_N[,2][1:num1])]
        
        
        design <- model.matrix(~0 + factor(group,levels = c(com[2], com[1])))
        rownames(design) <- colnames(expdata)
        colnames(design) <- c(com[2], com[1])
        
        
        exp_is_int <- apply(expdata, 2, function(x) all(is.integer(x)))
        if(any(exp_is_int == "FALSE")){
          
          
          exprdata <- expdata[which(rowSums(expdata)!=0),]
          
          
        }else{
          
          dgelist <- DGEList(counts = expdata, group = group)
          
          # filter low expressed genes
          keep <- filterByExpr(dgelist)
          dge <- dgelist[keep, , keep.lib.sizes = FALSE]
          dge <- calcNormFactors(dge)
          exprdata <- voom(dge, design, plot = F, normalize = "quantile")
          
        }
        
        
        
        
        fit <- lmFit(exprdata, design)
        
        con <- paste(c(com[1],com[2]), collapse = "-")
        contrast.matrix <- makeContrasts(contrasts = c(con), levels = design)
        fit2 <- contrasts.fit(fit, contrast.matrix)
        fit2 <- eBayes(fit2)
        
        DEGs <- topTable(fit2, coef = 1,n = Inf,sort.by="logFC")
        DEGs <- na.omit(DEGs)
        
        
        DEGslist[[i]] <- DEGs
        names(DEGslist)[i] <- paste(com[1], com[2], sep = "_vs_")
        
        
      }
    }
    
    return(DEGslist)
    
  }
  
  
}

