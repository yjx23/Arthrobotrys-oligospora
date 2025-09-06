setwd("E:/R/my edgeR/2.1相关性/")

#获得相关性
library(corrplot)
library(ggplot2)
library(ggcorrplot)
library(vcd)
library(psych)
library(ggrepel)
library(readxl)
library(dplyr)
library(circlize)
library(pheatmap) 

col_fun <- colorRamp2(c( 0.7,0.75,0.85, 0.965, 1),
                      
                      c("#006400","#CCE8CC", "#DCDCDC","#FFDADC" ,"red"))



datat <- as.data.frame(read_excel("E:/R/my edgeR/1.基因表达量计算/data/实验组_fpkm.xlsx"))
rownames(datat) <- datat[, 1]  
datat <- datat[, -1] 
datat <- datat %>%  
  mutate(across(  
    .cols = where(~ !is.factor(.)),  
    .fns = ~ suppressWarnings(as.numeric(as.character(.)))  
  ))  
# 关键修改：log2转换 + 伪计数
pseudocount <- min(datat[datat > 0]) / 2
datat <- log2(datat + pseudocount)

# 计算相关性  
datat <- cor(datat, method = "spearman")  
datat <- round(datat, 3)  

# 写入相关性到文件  
write.table(datat, file = paste0("实验组相关性.txt"),  
            row.names = TRUE,   
            col.names = TRUE,  
            quote = FALSE) 
# 绘制相关性
# 生成一个包含足够多颜色值的向量，以覆盖相关性的范围（这里假设为100种颜色）
datat <- as.matrix(datat)
# 使用 corrplot 绘制相关性矩阵
library(corrplot)
library(RColorBrewer)
pdf(file = "t_corrplot.pdf", width = 8, height = 8)
# 接下来，使用 corrplot 函数  
corrplot(corr =datat,method = "circle",
         tl.pos="lt", tl.cex=1, tl.col="black",
         insig="label_sig",sig.level = c(.001, .01, .05),
         pch.cex = 0.8,type = "upper",pch.col = "black",col = brewer.pal(n = 10, name = 'Set3')) # 相关性系数范围为[-1,1]，间隔0.2变化颜色，所以选择10个颜色
dev.off()


# 打开一个png图形设备，指定文件名和路径  
pdf(file = "t_heatmap.pdf", width = 8, height = 6) 

# 创建热图  
p <- pheatmap(datat,  
              fontsize = 8,  
              angle_col = 45,  
              display_numbers = TRUE,  
              fontsize_number = 6,
              cluster_rows = FALSE,  # 取消行聚类
              cluster_cols = FALSE   # 取消列聚类
)  

# 关闭图形设备，保存图片  
dev.off()
datat_matrix <- as.matrix(datat)  

nt <- nrow(datat_matrix)  

# 创建一个颜色向量，这里简单使用1到n的整数作为示例  
grid_col_values <- 1:nt 

# 打开PDF设备，并指定文件名  
pdf(file = "t_和弦图.pdf", width = 8, height = 6)  

# 创建chordDiagram  
chordDiagram(datat_matrix,  
             grid.col = grid_col_values,  
             col = col_fun)  

dev.off()



datac <- as.data.frame(read_excel("E:/R/my edgeR/1.基因表达量计算/data/对照组_fpkm.xlsx"))
rownames(datac) <- datac[, 1]  
datac <- datac[, -1] 
datac <- datac %>%  
  mutate(across(  
    .cols = where(~ !is.factor(.)),  
    .fns = ~ suppressWarnings(as.numeric(as.character(.)))  
  ))  
# 关键修改：log2转换 + 伪计数
pseudocount <- min(datac[datac > 0]) / 2
datac <- log2(datac + pseudocount)

# 计算相关性  
datac <- cor(datac, method = "spearman")  
datac <- round(datac, 3)  

# 写入相关性到文件  
write.table(datac, file = paste0("对照组相关性.txt"),  
            row.names = TRUE,   
            col.names = TRUE,  
            quote = FALSE) 
# 绘制相关性
# 生成一个包含足够多颜色值的向量，以覆盖相关性的范围（这里假设为100种颜色）
datac <- as.matrix(datac)
# 使用 corrplot 绘制相关性矩阵
library(corrplot)
library(RColorBrewer)
pdf(file = "c_corrplot.pdf", width = 8, height = 8)
# 接下来，使用 corrplot 函数  
corrplot(corr =datac,method = "circle",
         tl.pos="lt", tl.cex=1, tl.col="black",
         insig="label_sig",sig.level = c(.001, .01, .05),
         pch.cex = 0.8,type = "upper",pch.col = "black",col = brewer.pal(n = 10, name = 'Set3')) # 相关性系数范围为[-1,1]，间隔0.2变化颜色，所以选择10个颜色
dev.off()
# 打开一个png图形设备，指定文件名和路径  
pdf(file = "c_heatmap.pdf", width = 8, height = 6) 

# 创建热图  
p <- pheatmap(datac,  
              fontsize = 8,  
              angle_col = 45,  
              display_numbers = TRUE,  
              fontsize_number = 6,
              cluster_rows = FALSE,  # 取消行聚类
              cluster_cols = FALSE   # 取消列聚类
)  
dev.off()
datac_matrix <- as.matrix(datac)  

nc <- nrow(datac_matrix)  

# 创建一个颜色向量，这里简单使用1到n的整数作为示例  
grid_col_values <- 1:nc 

# 打开PDF设备，并指定文件名  
pdf(file = "c_和弦图.pdf", width = 8, height = 6)  

# 创建chordDiagram  
chordDiagram(datac_matrix,  
             grid.col = grid_col_values,  
             col = col_fun)  

dev.off()


data3 <- as.data.frame(read_excel("E:/R/my edgeR/1.基因表达量计算/data/前三组_fpkm.xlsx"))
rownames(data3) <- data3[, 1]  
data3 <- data3[, -1] 
data3 <- data3 %>%  
  mutate(across(  
    .cols = where(~ !is.factor(.)),  
    .fns = ~ suppressWarnings(as.numeric(as.character(.)))  
  ))  
# 关键修改：log2转换 + 伪计数
pseudocount <- min(data3[data3 > 0]) / 2
data3 <- log2(data3 + pseudocount)

# 计算相关性  
data3 <- cor(data3, method = "spearman")  
data3 <- round(data3, 3)  

# 写入相关性到文件  
write.table(data3, file = paste0("前三组相关性.txt"),  
            row.names = TRUE,   
            col.names = TRUE,  
            quote = FALSE) 
# 生成一个包含足够多颜色值的向量，以覆盖相关性的范围（这里假设为100种颜色）
data3 <- as.matrix(data3)
# 使用 corrplot 绘制相关性矩阵
library(corrplot)
library(RColorBrewer)
pdf(file = "3_corrplot.pdf", width = 8, height = 8)
# 接下来，使用 corrplot 函数  
corrplot(corr =data3,method = "circle",
         tl.pos="lt", tl.cex=1, tl.col="black",
         insig="label_sig",sig.level = c(.001, .01, .05),
         pch.cex = 0.8,type = "upper",pch.col = "black",col = brewer.pal(n = 10, name = 'Set3')) # 相关性系数范围为[-1,1]，间隔0.2变化颜色，所以选择10个颜色
dev.off()

# 打开一个png图形设备，指定文件名和路径  
pdf(file = "3_heatmap.pdf", width = 8, height = 6) 

# 创建热图  
p <- pheatmap(data3,  
              fontsize = 8,  
              angle_col = 45,  
              display_numbers = TRUE,  
              fontsize_number = 16,
              cluster_rows = FALSE,  # 取消行聚类
              cluster_cols = FALSE   # 取消列聚类
)  

# 关闭图形设备，保存图片  
dev.off()
data3_matrix <- as.matrix(data3)  

n3 <- nrow(data3_matrix)  

# 创建一个颜色向量，这里简单使用1到n的整数作为示例  
grid_col_values <- 1:n3 

# 打开PDF设备，并指定文件名  
pdf(file = "3_和弦图.pdf", width = 8, height = 6)  

# 创建chordDiagram  
chordDiagram(data3_matrix,  
             grid.col = grid_col_values,  
             col = col_fun)  

dev.off()




#导入数据
#datad <- as.data.frame(read_excel("E:/R/my edgeR/3.差异分析/对照组-实验组/距离/切比雪夫距离.xlsx"))
#rownames(datad) <- datad[, 1]  
#datad <- datad[, -1] 
# 转换为数值类型  
#datad <- datad %>%  
#  mutate(across(  
#    .cols = where(~ !is.factor(.)),  
#    .fns = ~ suppressWarnings(as.numeric(as.character(.)))  
#  ))  

# 计算相关性  
#datad <- cor(datad, method = "spearman")  
#datad <- round(datad, 3)  

# 写入相关性到文件  
#write.table(datad, file = paste0("差异相关性.txt"),  
#            row.names = TRUE,   
#            col.names = TRUE,  
            #            quote = FALSE)  
# 绘制相关性
# 生成一个包含足够多颜色值的向量，以覆盖相关性的范围（这里假设为100种颜色）
# datad <- as.matrix(datad)
# # 使用 corrplot 绘制相关性矩阵
# library(corrplot)
# library(RColorBrewer)
# pdf(file = "corrplot_D.pdf", width = 8, height = 8)
# # 接下来，使用 corrplot 函数  
# corrplot(corr =datad,method = "circle",
#          tl.pos="lt", tl.cex=1, tl.col="black",
#          insig="label_sig",sig.level = c(.001, .01, .05),
#          pch.cex = 0.8,type = "upper",pch.col = "black",col = brewer.pal(n = 10, name = 'Set3')) # 相关性系数范围为[-1,1]，间隔0.2变化颜色，所以选择10个颜色
# dev.off()
# 
# # 打开一个png图形设备，指定文件名和路径  
# pdf(file = "heatmap_D.pdf", width = 8, height = 6) 
# 
# p <- pheatmap(datad,  
#               fontsize = 8,  
#               angle_col = 45,  
#               display_numbers = TRUE,  
#               fontsize_number = 6,
#               cluster_rows = FALSE,  # 取消行聚类
#               cluster_cols = FALSE   # 取消列聚类
# )  
# # 关闭图形设备，保存图片  
# dev.off()
# 
# datad_matrix <- as.matrix(datad)  
# 
# na <- nrow(datad_matrix)  
# 
# # 创建一个颜色向量，这里简单使用1到n的整数作为示例  
# grid_col_values <- 1:na 
# 
# # 打开PDF设备，并指定文件名  
# pdf(file = "和弦图d.pdf", width = 8, height = 6)  
# 
# # 创建chordDiagram  
# chordDiagram(datad_matrix,  
#              grid.col = grid_col_values,  
#              col = col_fun)  
# 
# dev.off()

dataa <- as.data.frame(read_excel("E:/R/my edgeR/1.基因表达量计算/all_fpkm.xlsx"))
rownames(dataa) <- dataa[, 1]  
dataa <- dataa[, -1] 
dataa <- dataa %>%  
  mutate(across(  
    .cols = where(~ !is.factor(.)),  
    .fns = ~ suppressWarnings(as.numeric(as.character(.)))  
  ))  
# 关键修改：log2转换 + 伪计数
pseudocount <- min(dataa[dataa > 0]) / 2
dataa <- log2(dataa + pseudocount)

# 计算相关性  
dataa <- cor(dataa, method = "spearman")  
dataa <- round(dataa, 3)  

# 写入相关性到文件  
write.table(dataa, file = paste0("all相关性.txt"),  
            row.names = TRUE,   
            col.names = TRUE,  
            quote = FALSE) 