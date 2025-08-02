#----------------------------clusterProfiler------------------------------------------
setwd("E:/生物信息学/GSEA分析")
library(org.Hs.eg.db)
library(clusterProfiler)
diff <- read.csv("diff.csv", header = T, row.names = 1)

genesymbol <- rownames(diff)
entrezID <- bitr(genesymbol,
               fromType = "SYMBOL",
               toType = "ENTREZID",
               OrgDb = "org.Hs.eg.db")#genesymbol转化为ID



genelist <- diff$avg_log2FC
names(genelist) <- rownames(diff)
genelist <- genelist[names(genelist) %in% entrezID[,1]]
names(genelist) <- entrezID[match(names(genelist),entrezID[,1]),2]
genelist <- sort(genelist,decreasing = T)



install.packages('R.utils')
R.utils::setOption( "clusterProfiler.download.method",'auto' )

#GSEA分析：
KEGG_gesa <- gseKEGG(
  geneList = genelist,
  organism = "hsa",#不同物种查询：https://www.genome.jp/kegg/catalog/org_list.html
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  verbose = FALSE,
  eps = 0
)

#提取结果，将结果中的ID转化为genesymbol
KEGG_ges_result = setReadable(KEGG_gesa,
                  OrgDb = "org.Hs.eg.db",
                  keyType = "ENTREZID")
KEGG_ges_result <- KEGG_ges_result@result


#可视化
library(ggplot2)
library(enrichplot)
gseaplot2(KEGG_gesa,
                geneSetID = 2,
                color = "#93C15A",
                rel_heights = c(1.5, 0.3, 1),
                subplots = 1:3,
                pvalue_table = F,
                ES_geom = "line",
                title=KEGG_gesa$Description[2])

 

gseaplot2(KEGG_gesa,
          geneSetID = c(1,3,5),
          color = c("#93C15A","red","purple"),
          rel_heights = c(1.5, 0.3, 1),
          subplots = 1:2,
          pvalue_table = F,
          ES_geom = "line")



#----------------------------fgsea------------------------------------------
setwd("E:/生物信息学/GSEA分析")
diff <- read.csv("diff.csv", header = T, row.names = 1)
library(msigdbr)
library(fgsea)
library(dplyr)
library(ggplot2)
library(tidyverse)


#human <- msigdbr(species = "Homo sapiens")
#table(human$gs_subcat)

## 预定义基因集
geneset_KEGG = msigdbr(species = "Homo sapiens",#mouse:Mus musculus
                     category = "C2", 
                     subcategory = "CP:KEGG") %>% dplyr::select(gs_name,gene_symbol)
geneset_KEGG$gs_name <- gsub('KEGG_','',geneset_KEGG$gs_name)#去除前缀KEGG_
geneset_KEGG$gs_name <- tolower(geneset_KEGG$gs_name)#将大写换为小写
geneset_KEGG$gs_name <- gsub('_',' ',geneset_KEGG$gs_name)#将_转化为空格
library(Hmisc)
geneset_KEGG$gs_name <- capitalize(geneset_KEGG$gs_name)#首字母大写
GSEA_geneset_KEGG <- geneset_KEGG %>% split(x = .$gene_symbol, f = .$gs_name)


## 根据logfc降序排列基因
df <- diff[order(diff$avg_log2FC,decreasing = T),]
ranks <- df$avg_log2FC
names(ranks) <- rownames(df)

## GSEA分析
GSEA_df <- fgsea(pathways = GSEA_geneset_KEGG, 
                stats = ranks,
                 minSize=10,
                 maxSize=500,
                eps=0.0)
library(data.table)
fwrite(GSEA_df, file="GSEA_df.txt", sep="\t", sep2=c("", " ", ""))


#可视化
library(ggplot2)
plotEnrichment(GSEA_geneset_KEGG[["Alzheimers disease"]],
               ranks,ticksSize = 0.5) + labs(title="Alzheimers disease")+
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))




#可视化
ToPlot  <- sapply(GSEA_df$pathway, function(Pathway){
  pathway <- GSEA_geneset_KEGG[[Pathway]]
  stats <- ranks
  rnk <- rank(-stats)
  ord <- order(rnk)
  statsAdj <- stats[ord]
  statsAdj <- sign(statsAdj) * (abs(statsAdj)^1)
  statsAdj <- statsAdj/max(abs(statsAdj))
  pathway <- unname(as.vector(na.omit(match(pathway, names(statsAdj)))))
  pathway <- sort(pathway)
  gseaRes <- calcGseaStat(statsAdj, selectedStats = pathway, returnAllExtremes = TRUE)
  bottoms <- gseaRes$bottoms
  tops <- gseaRes$tops
  n <- length(statsAdj)
  xs <- as.vector(rbind(pathway - 1, pathway))
  ys <- as.vector(rbind(bottoms, tops))
  toPlot <- data.frame(x = c(0, xs, n + 1), y = c(0, ys, 0), pathway = Pathway)
  return(list(toPlot))
})

gseplotdata <- ToPlot$`Alzheimers disease`

p1 <- ggplot(gseplotdata, aes(x = x, y = y)) + 
  geom_line(size = 1, show.legend = FALSE,color="darkgreen") + 
  geom_hline(yintercept = 0, linetype=2, lwd = 1) +
  ylab("Enrichment Score") +
  xlab('')+
  labs(title="Alzheimers disease")+
  theme_bw() +
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black",size = 1),
        axis.text.x=element_blank(),
        axis.text.y = element_text(size = 10, color = "black"),
        axis.title.y = element_text(size = 12,colour = 'black'),
        legend.position="none",
        plot.title = element_text(size=15,hjust =0.1, face = 'bold'),
        axis.ticks.x = element_blank(),
        plot.margin=margin(t=.2, r = .2, b= -0.5, l=.2, unit="cm"))



test <- gseplotdata[1:floor(nrow(gseplotdata)/length(1)),]
test$xend = test$x+1
p2 <- ggplot(test)+ 
  geom_rect(aes(xmin = x,xmax = xend , ymin = 0 , ymax = 1, fill=x), 
            color="black", size=0.5)+
  theme_bw() +
  theme(legend.position = "none",
        plot.margin = margin(t=0, b=0,unit="cm"),
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        axis.line.x = element_blank(),
        panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) +
  scale_y_continuous(expand=c(0,0))



p3 <- ggplot(test)+ 
  geom_rect(aes(xmin = x-50,xmax = xend+300, 
                ymin = 0 , ymax = 1, fill=x), lwd=4)+
  scale_fill_gradientn(colours = c("#035BFD", "#397EFC", "#5B94FB","white",
                                   "#F77A7C", "#F45557", "#FB0407"))+
  theme_bw() +
  theme(panel.grid = element_blank()) +
  
  theme(legend.position = "none",
        plot.margin = margin(t=0, b=0,unit="cm"),
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        axis.line.x = element_blank()) +
  scale_y_continuous(expand=c(0,0))



rel_heights <- c(1, .15, .1)
plotlist <- list(p1, p2, p3)
n <- length(plotlist)
plotlist[[n]] <- plotlist[[n]] +
  theme(axis.line.x = element_line(),
        axis.ticks.x = element_line(),
        axis.text.x = element_text(size = 12, face = "bold"))


library(cowplot)
plot_grid(plotlist = plotlist, ncol = 1, align="v", rel_heights = rel_heights)


###############################
ggplot(gseplotdata, aes(x = x, y = y)) + 
  geom_point(fill="darkgreen", shape=21, size=5) + 
  geom_hline(yintercept = 0, linetype=2, lwd = 1) +
  ylab("Enrichment Score") +
  xlab('')+
  labs(title="Alzheimers disease")+
  theme_bw() +
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black",size = 1),
        axis.text.x=element_blank(),
        axis.text.y = element_text(size = 10, color = "black"),
        axis.title.y = element_text(size = 15,colour = 'black'),
        legend.position="none",
        plot.title = element_text(size=15,hjust =0.1, face = 'bold'),
        axis.ticks.x = element_blank())






