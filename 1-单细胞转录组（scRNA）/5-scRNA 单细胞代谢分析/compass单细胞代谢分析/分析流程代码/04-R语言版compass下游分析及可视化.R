
getwd()
setwd("/home/ks_ts/data_analysis/Compass_metabolism/")

#load packages
library(data.table)
library(dplyr)
library(tibble)
library(ggplot2)

#read files-----------------------------------------------------------------------
reactions <- fread('./re-analysis/reactions.tsv') %>% column_to_rownames('V1')
cell_metadata <- read.csv('./cellmeta.csv', header = TRUE, row.names = 1)
reaction_metadata = fread('./re-analysis/reaction_metadata.csv')

#get results-----------------------------------------------------------------------
#按照python的教程定义几个函数

#function1： Converts the raw penalties outputs of compass into scores per reactions where higher numbers indicate more activity
get_reaction_consistencies <- function(compass_reaction_scores, min_range = 1e-3) {
  df <- -log(compass_reaction_scores + 1)# 计算负对数
  valid_rows <- apply(df, 1, function(x) max(x) - min(x) >= min_range)# 筛选符合条件的行
  df <- df[valid_rows, ]
  df <- df - min(df, na.rm = TRUE)# 减去最小值
  return(df)
}

reaction_consistencies = get_reaction_consistencies(reactions)
reaction_consistencies = reaction_consistencies[apply(reaction_consistencies, 1, var) > 0,]



#function2:perform wilcoxon test
wilcox_test_compass <- function(reaction_consistencies, 
                                cell_metadata,
                                group,
                                group_1, group_2){
  
  #提取两组data
  c1 =  cell_metadata[cell_metadata[,group] == group_1, ]
  c2 =  cell_metadata[cell_metadata[,group] == group_2, ]

  t1 = reaction_consistencies[,rownames(c1)]
  t2 = reaction_consistencies[,rownames(c2)]
  
  #定义cohens_d
  cohens_d <- function(x, y) {
    n_x <- length(x)
    n_y <- length(y)
    pooled_std <- sqrt(((n_x - 1) * var(x) + (n_y - 1) * var(y)) / (n_x + n_y - 2))
    return((mean(x) - mean(y)) / pooled_std)
  }
  
  #显著性检验
  wilcox_tests <- lapply(rownames(t1), function(x){
    wilcox <- wilcox.test(as.numeric(t1[x,]), as.numeric(t2[x,]), alternative="two.sided")
    cohen_d <- cohens_d(as.numeric(t1[x,]), as.numeric(t2[x,]))
    wilcox = c(row=x, 
               wilcox_stat=as.numeric(wilcox$statistic), 
               wilcox_pval=wilcox$p.value, 
               cohens_d=cohen_d, 
               adjusted_pval=wilcox$p.value, 
               metadata_r_id=x)
  })
  
  wilcox_results <- do.call('rbind', wilcox_tests) %>% 
           as.data.frame() %>% 
           column_to_rownames('row')
  wilcox_results$metadata_r_id <- sub("_.*$", "", wilcox_results$metadata_r_id)
  

  wilcox_results$adjusted_pval <- p.adjust(wilcox_results$wilcox_pval, method = 'fdr')
  
  return(wilcox_results)
  
}



#检验结果
wilcox_results =  wilcox_test_compass(reaction_consistencies = reaction_consistencies,
                         cell_metadata = cell_metadata,
                         group = 'cluster',
                         group_1 = "Monocyte",
                         group_2 = "Myeloblast")

 
#merge results-----------------------------------------------------------------------
colnames(reaction_metadata)[1] <- "metadata_r_id"
merge_compass_res <- left_join(wilcox_results, 
                               reaction_metadata, 
                               by = "metadata_r_id")

rownames(merge_compass_res) <- rownames(wilcox_results)
#过滤
merge_compass_res_filter <- filter(merge_compass_res, confidence %in% c(0,4))
merge_compass_res_filter$EC_number <- gsub("N/A", NA, merge_compass_res_filter$EC_number)
merge_compass_res_filter <- merge_compass_res_filter[!is.na(merge_compass_res_filter$EC_number),]



#可视化-----------------------------------------------------------------------

data = subset(merge_compass_res_filter, subsystem == "Glycolysis/gluconeogenesis")
data$cohens_d <- round(as.numeric(data$cohens_d),3)
data_sig = data[data$adjusted_pval <= 0.05,]
data_sig['reaction_name']




p = ggplot(data, aes(cohens_d, -log10(as.numeric(adjusted_pval))))+
  geom_point(color="#BF1E2E", size=2)+
  xlim(-2,2)+
  labs(x = "Cohen's d",y = "-log10 (Wilcoxon-adjusted p)", title = "Glycolysis")+
  geom_hline(aes(yintercept=(-log10(0.05))), color = "black", linetype="dashed", size=0.8) +#添加横线
  geom_vline(aes(xintercept=0), color = "black", linetype="dashed", size=0.8)+
  theme_bw() + #下面就是ggplot主题修饰
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.border = element_rect(size=1, colour = "black")) +
  theme(axis.title =element_text(size = 14),axis.text =element_text(size = 8, color = "black"),
        plot.title =element_text(hjust = 0.5, size = 16)) +
  theme(legend.position = "none") + #不要放置legend
  geom_text_repel(data=data_sig, aes(label=reaction_name), color="black", size=4, fontface="italic", #标签设置，颜色、大小、字体、指示箭头设置
                  arrow = arrow(ends="first", length = unit(0.01, "npc")), box.padding = 0.2,
                  point.padding = 0.3, segment.color = 'black', segment.size = 0.3, force = 1, max.iter = 3e3,
                  max.overlaps = Inf)
  


ggdraw(xlim = c(0, 1), ylim = c(-0.1,1.1))+  # 设置绘图区域的界限
  draw_plot(p,x = 0, y =0) +  # 添加主图（热图）
  draw_line(x = c(0.6,0.9), 
            y = c(-0.02,-0.02),
            lineend = "round",
            size =1, col = '#348C73',  # 添加箭头
            arrow=arrow(angle = 15, 
                        length = unit(0.1,"inches"),
                        type = "closed"))+
  draw_line(x = c(0.2,0.45), 
            y = c(-0.02,-0.02),
            lineend = "round",
            size =1, col = '#E92E87',  # 添加箭头
            arrow=arrow(angle = 15, 
                        length = unit(0.1,"inches"),
                        type = "closed",
                        ends="first"))+
  draw_text(text = "Mon", size = 10,
            x = 0.95, y = -0.02,
            color="black",fontface = "italic")+
  draw_text(text = "Mye", size = 10,
            x = 0.15, y = -0.02,
            color="black",fontface = "italic")


######
ggplot()+
  geom_point(data = merge_compass_res_filter[merge_compass_res_filter$cohens_d>0,], aes(cohens_d, subsystem),
             color="red", size=2)+
  geom_point(data = merge_compass_res_filter[merge_compass_res_filter$cohens_d<0,], aes(cohens_d, subsystem),
             color="blue", size=2)
  



###分面图
library(ggh4x)
data = merge_compass_res_filter[merge_compass_res_filter$subsystem %in%
                                  c("Glycolysis/gluconeogenesis",
                                    "Eicosanoid metabolism",
                                    "Pyrimidine catabolism",
                                    "Bile acid synthesis"),]
data$cohens_d <- round(as.numeric(data$cohens_d),3)
data_sig = data[data$adjusted_pval <= 0.05,]
data_sig['reaction_name']


cols = c("#1F78B4","#30A12C","#FF7F00","#E31A20")
p1 =ggplot(data, aes(cohens_d, -log10(as.numeric(adjusted_pval)),color=subsystem))+
  geom_point(size=2)+
  xlim(-2,2)+
  labs(x = "Cohen's d",y = "-log10 (Wilcoxon-adjusted p)")+
  geom_hline(aes(yintercept=(-log10(0.05))), color = "black", linetype="dashed", size=0.8) +#添加横线
  geom_vline(aes(xintercept=0), color = "black", linetype="dashed", size=0.8)+
  facet_wrap2(vars(subsystem),scales = "free_y",
              strip  = strip_nested(background_x = elem_list_rect(fill = cols,color = NA)))+
  theme_classic() + #下面就是ggplot主题修饰
  theme(axis.title =element_text(size = 14),axis.text =element_text(size = 8, color = "black"),
        plot.title =element_text(hjust = 0.5, size = 16)) +
  theme(legend.position = "none") + #不要放置legend
  geom_text_repel(data=data_sig, aes(label=reaction_name), color="black", size=3, fontface="italic", #标签设置，颜色、大小、字体、指示箭头设置
                  arrow = arrow(ends="first", length = unit(0.01, "npc")), box.padding = 0.2,
                  point.padding = 0.3, segment.color = 'black', segment.size = 0.3, force = 1, max.iter = 3e3,
                  max.overlaps = Inf)+
  scale_color_manual(values = cols)
  
#添加箭头：实在繁琐，用AI吧
ggdraw(xlim = c(0, 1), ylim = c(-0.1,1.1))+  # 设置绘图区域的界限
  draw_plot(p1,x = 0, y =0) +  # 添加主图（热图）
  draw_line(x = c(0.3,0.45), 
            y = c(-0.02,-0.02),
            lineend = "round",
            size =1, col = '#348C73',  # 添加箭头
            arrow=arrow(angle = 15, 
                        length = unit(0.1,"inches"),
                        type = "closed"))+
  draw_line(x = c(0.1,0.28), 
            y = c(-0.02,-0.02),
            lineend = "round",
            size =1, col = '#E92E87',  # 添加箭头
            arrow=arrow(angle = 15, 
                        length = unit(0.1,"inches"),
                        type = "closed",
                        ends="first"))+
  draw_text(text = "Mon", size = 10,
            x = 0.48, y = -0.02,
            color="black",fontface = "italic")+
  draw_text(text = "Mye", size = 10,
            x = 0.05, y = -0.02,
            color="black",fontface = "italic")+
  draw_line(x = c(0.8,0.95), 
            y = c(-0.02,-0.02),
            lineend = "round",
            size =1, col = '#348C73',  # 添加箭头
            arrow=arrow(angle = 15, 
                        length = unit(0.1,"inches"),
                        type = "closed"))+
  draw_line(x = c(0.6,0.78), 
            y = c(-0.02,-0.02),
            lineend = "round",
            size =1, col = '#E92E87',  # 添加箭头
            arrow=arrow(angle = 15, 
                        length = unit(0.1,"inches"),
                        type = "closed",
                        ends="first"))+
  draw_text(text = "Mon", size = 10,
            x = 0.98, y = -0.02,
            color="black",fontface = "italic")+
  draw_text(text = "Mye", size = 10,
            x = 0.55, y = -0.02,
            color="black",fontface = "italic")






