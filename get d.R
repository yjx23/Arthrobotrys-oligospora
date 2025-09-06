setwd("E:/R/my edgeR/1.1.1 d1=d0×fd1/")
library(openxlsx)
library(dplyr)

#得到d0值
d0 <- read.xlsx("E:/R/my edgeR/1.基因表达量计算/data/前三组.xlsx", sheet = 1, detectDates = TRUE)
# 假设df是你的数据框，要删除第2, 3, 5列
d0 <- d0[, -c(2, 3, 4)]
colnames(d0) <- c("id","d0")
#读取foldchange值
fd <- read.xlsx("E:/R/my edgeR/1.1减法/FC_difference_data.xlsx", sheet = 2, detectDates = TRUE)

# 假设两个数据框 df1 和 df2 都有 "GeneID" 列
d0_fd <- inner_join(d0, fd, by = "id")

# 假设您的原始数据框名为d0_df
# 首先复制原始数据框以避免修改原始数据
df <- d0_fd

# 计算d1到d15
for (i in 1:15) {
  current_d <- paste0("d", i)
  prev_d <- paste0("d", i-1)
  ratio_col <- colnames(df)[i+2]  # 比值列从第3列开始(0.vs.1)
  
  df[[current_d]] <- df[[prev_d]] * df[[ratio_col]]
}

# 现在df包含了从d0到d15的所有列
df <- df[, -c(3:16)]
final_comparison <- read.xlsx("d0-d15.xlsx", rowNames = TRUE)
write.table(df, file = "d0-d15.xlsx", sep = "\t", quote = FALSE, col.names = NA)
