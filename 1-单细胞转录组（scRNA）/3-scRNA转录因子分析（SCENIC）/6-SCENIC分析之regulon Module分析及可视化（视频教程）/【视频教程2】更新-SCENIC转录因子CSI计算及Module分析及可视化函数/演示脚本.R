
calm = c("#7DD06F", "#844081", "#688EC1", "#C17E73", "#484125", 
                  "#6CD3A7", "#597873","#7B6FD0", "#CF4A31", "#D0CD47",
                  "#722A2D", "#CBC594", "#D19EC4", "#5A7E36", "#D4477D",
                  "#403552", "#76D73C", "#96CED5", "#CE54D1", "#C48736")
                  

setwd('D:/KS项目/公众号文章/更新-SCENIC转录因子CSI计算及Module分析及可视化函数')
source("./SCENIC_module.R")
regulon <- read.csv("auc.csv", header = T, row.names = 1, check.names = F)



pdf('h1.pdf', width=8, height=6)
module_TF <- CSI_matrix_cal(regulon = regulon,
                            CSI_threshold = 0.5,
                            module_k = 6,
                            legend_parm = "number",
                            rect_color="red")
draw(module_TF)
dev.off()


label_reg <- c("BCL6(+)",
               "HOXA10(+)",
               "HOXA13(+)",
               "HOXA2(+)",
               "NR2F1(+)",
               "ETS1(+)",
               "ETV7(+)",
               "FOSB(+)",
               "FOXO3(+)",
               "GATA2(+)",
               "CREB3(+)",
               "DLX5(+)",
               "DLX6(+)",
               "FOS(+)",
               "ELK3(+)",
               "ERG(+)",
               "FLI1(+)",
               "HEY1(+)",
               "CEBPA(+)",
               "E2F1(+)")



pdf('h2.pdf', width=8, height=6)
module_TF <- CSI_matrix_cal(regulon = regulon,
                            CSI_threshold = 0.5,
                            module_k = 6,
                            legend_parm = "number",
                            rect_color="red",
                            label_reg = label_reg)
draw(module_TF)
dev.off()

module <- read.csv("Module.csv", header = T, row.names = 1, check.names = F)
module1 <- module[label_reg, ]









