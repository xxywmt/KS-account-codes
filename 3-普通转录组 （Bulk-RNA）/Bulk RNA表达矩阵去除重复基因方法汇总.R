
#x表示矩阵（data frame），行是样本，列是基因。
#mean选择TRUE或者FALSE。 TRUE的意思是取两个平均值，FALSE则选择表达量大的那一列


Dupl_gene =function(x,mean){
  #unique colnames matrix
  res=matrix(nrow=nrow(x),ncol=length(unique(colnames(x))))
  
  for(i in 1:length(unique(colnames(x)))){
    
    subset=data.frame(x[,which(colnames(x)==unique(colnames(x))[i])])
    
    if(mean==TRUE){
      res[,i]=rowMeans(subset)
    }
    else{
      
      exp_col_mean <- colMeans(subset)
      sel = which.max(exp_col_mean)
      
      res[,i]=subset[,sel]
      
    }
  }
  
  res=data.frame(res)
  colnames(res)=unique(colnames(x))
  rownames(res)=rownames(x)
  return(res)
}


#============================================================================
#分享者：KS科研分享与服务VIP群： 文意老师
limma::averreps
dplyr::distinct

#============================================================================
#分享者：KS科研分享与服务VIP群： 张晓东老师

#方法一（取高值）####
#这里需要注意一下哦，对于相同的基因，应该挑选行平均值大的一整行，而不应该打乱
index <- order(rowMeans(exprSet[,-1]),decreasing = T)
exprSet_ordered <- exprSet[index,]
keep <- !duplicated(exprSet_ordered$genes)
exprSet_max <- exprSet_ordered[keep,]
DT::datatable(exprSet_max)
table(duplicated(exprSet_max$genes))

#方法二（取均值）####
##2.1 aggregate函数法####
exprSet_mean <- aggregate(.~genes, mean, data = exprSet)
DT::datatable(exprSet_mean)
table(duplicated(exprSet_mean$genes))
##2.2 avereps函数法####
exprSet_avereps <-  avereps(exprSet,ID = exprSet$genes) %>% 
  as.data.frame()
DT::datatable(exprSet_avereps)
table(duplicated(exprSet_avereps$genes))
#方法三（IOBR包）####
exprSet_IOBR_mean <- remove_duplicate_genes(exprSet, column_of_symbol = "genes", method = "mean")
DT::datatable(exprSet_IOBR_mean)
table(duplicated(rownames(exprSet_IOBR_mean)))








