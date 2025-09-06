#####两两对比
setwd('E:/R/my edgeR/4.1趋势分析/对照组/两两比对/')
library(data.table)
# 读取数据
data <- read.delim('E:/R/my edgeR/1.基因表达量计算/data/对照组.txt', row.names = 1, sep = '\t', check.names = FALSE)

# 样本组
sample_list <- colnames(data)
# 提取组名中的数字部分并转换为数值
group_numbers <- as.numeric(gsub("c", "", sample_list))
# 按数字大小排序组名
sample_list <- sample_list[order(group_numbers)]
# 检查排序后的组名
print(sample_list)
data <- rownames(data)
data <- as.data.frame(data)
names(data)[1] <- "IDname"

# 生成一系列配对样本比较的标识字符串，并存储在file_name变量中
file_name <- c()
for(i in 1:length(sample_list)){
  if(i == length(sample_list))
    break
  for(j in (i+1):length(sample_list)){
    med <- sprintf('%s_vs_%s',sample_list[i],sample_list[j])
    file_name <- c(file_name,med)
  }
}

#基因趋势变化 "n -> u/d/n"
for(item in file_name) {
  # 检查是否存在名为item的列，如果不存在则创建它（初始化为'n'）
  if (!(item %in% names(data))) {
    data[[item]] <- "n" # 初始化为'n'或其他默认值
  }
  
  # 读取上调基因文件
  up_file <- read.table(paste0("E:/R/my edgeR/3.1差异分析/对照组/", item, "_up_genes.txt"), header = TRUE, stringsAsFactors = FALSE)
  # 更新上调基因对应的行
  indices_to_update <- which(data$IDname %in% up_file$x)
  data[indices_to_update, item] <- "u" # 注意这里使用item而非"item"
  
  # 读取下调基因文件
  down_file <- read.table(paste0("E:/R/my edgeR/3.1差异分析/对照组/", item, "_down_genes.txt"), header = TRUE, stringsAsFactors = FALSE)
  # 更新下调基因对应的行，确保它们之前未被标记为上调
  indices_to_downdate <- which(data$IDname %in% down_file$x & data[[item]] != "u")
  data[indices_to_downdate, item] <- "d" # 同样使用item
}
#合并趋势
num <- length(file_name)
for (i in 1:nrow(data)) {
  data[i,"type"] <- paste(data[i,2:(num+1)],collapse = "")
}

#转至趋势基因.R

#提出freq > 10 的趋势
# 假设 data 是你的原始数据框
# 计算每个类型出现的频数
trend_group <- as.data.frame(table(data$type))

# 过滤出频数大于10的趋势
trend_group <- subset(trend_group, Freq > 10)

# 过滤出不是全是 'n' 的趋势
trend_group <- subset(trend_group, Var1 != paste(rep("n", num), collapse = ""))

# 按频数排序
trend_group <- trend_group[order(trend_group$Freq),]

# 查看结果
print(trend_group)
# 写入trend_group到文件
fwrite(trend_group, file = "E:/R/my edgeR/4.1趋势分析/对照组/两两比对/more_10_freq_C.txt")


# 遍历每一行并为每个类型创建单独的文件
for (i in 1:nrow(trend_group)) {
  item <- trend_group$Var1[i] # 获取当前行的Var1值
  nnnname <- paste0("E:/R/my edgeR/4.1趋势分析/对照组/两两比对/", "group_", i, ".txt") # 文件名动态变化
  
  # 获取当前趋势对应的基因ID
  selected_data <- data[data$type == item, "IDname"]
  
  # 创建一个临时数据框，包含基因ID
  temp_data <- data.frame(IDname = selected_data)
  
  # 计算基因数量
  num_genes <- nrow(temp_data)
  
  # 写入趋势信息和基因数量作为文件的第一行
  writeLines(paste0("Trend: ", item, " (", num_genes, " genes)\n"), con = nnnname)
  
  # 保存基因ID到文件
  write.table(temp_data, file = nnnname, append = TRUE,
              row.names = FALSE, 
              col.names = TRUE,  # 保存列名
              quote = F)
}



#####相邻俩对比
setwd('E:/R/my edgeR/4.1趋势分析/对照组/相邻两比对/')
library(data.table)
# 读取数据
data <- read.delim('E:/R/my edgeR/1.基因表达量计算/data/对照组.txt', row.names = 1, sep = '\t', check.names = FALSE)

# 样本组
sample_list <- colnames(data)
# 提取组名中的数字部分并转换为数值
group_numbers <- as.numeric(gsub("c", "", sample_list))
# 按数字大小排序组名
sample_list <- sample_list[order(group_numbers)]

data <- rownames(data)
data <- as.data.frame(data)
names(data)[1] <- "IDname"

# 生成一系列配对样本比较的标识字符串，并存储在file_name变量中
num <- length(sample_list)
file_name <- c()
for (j in 1:num-1) {
  name1 <- sample_list[j]
  name2 <- sample_list[j+1]
  med <- sprintf('%s_vs_%s',name1,name2)
  file_name <- c(file_name,med)
}

#基因趋势变化 "n -> u/d/n"
for(item in file_name) {
  # 检查是否存在名为item的列，如果不存在则创建它（初始化为'n'）
  if (!(item %in% names(data))) {
    data[[item]] <- "n" # 初始化为'n'或其他默认值
  }
  
  # 读取上调基因文件
  up_file <- read.table(paste0("E:/R/my edgeR/3.1差异分析/对照组/", item, "_up_genes.txt"), header = TRUE, stringsAsFactors = FALSE)
  # 更新上调基因对应的行
  indices_to_update <- which(data$IDname %in% up_file$x)
  data[indices_to_update, item] <- "u" # 注意这里使用item而非"item"
  
  # 读取下调基因文件
  down_file <- read.table(paste0("E:/R/my edgeR/3.1差异分析/对照组/", item, "_down_genes.txt"), header = TRUE, stringsAsFactors = FALSE)
  # 更新下调基因对应的行，确保它们之前未被标记为上调
  indices_to_downdate <- which(data$IDname %in% down_file$x & data[[item]] != "u")
  data[indices_to_downdate, item] <- "d" # 同样使用item
}
num <- length(sample_list)
#合并趋势
for (i in 1:nrow(data)) {
  data[i,"type"] <- paste(data[i,2:(num)],collapse = "")
}

#转至趋势基因.R

#提出freq > 10 的趋势
# 假设 data 是你的原始数据框
# 计算每个类型出现的频数
trend_group <- as.data.frame(table(data$type))

# 过滤出频数大于10的趋势
trend_group <- subset(trend_group, Freq > 10)

# 过滤出不是全是 'n' 的趋势
trend_group <- subset(trend_group, Var1 != paste(rep("n", num), collapse = ""))

# 按频数排序
trend_group <- trend_group[order(trend_group$Freq),]
###如果过滤出不是全是 'n' 的趋势没用在使用下面这个
trend_group <- trend_group[1:20,]
# 写入trend_group到文件
fwrite(trend_group, file = "E:/R/my edgeR/4.1趋势分析/对照组/相邻两比对/more_10_freq_C.txt")

# 遍历每一行并为每个类型创建单独的文件
for (i in 1:nrow(trend_group)) {
  item <- trend_group$Var1[i] # 获取当前行的Var1值
  nnnname <- paste0("E:/R/my edgeR/4.1趋势分析/对照组/相邻两比对/", "group_", i, ".txt") # 文件名动态变化
  
  # 获取当前趋势对应的基因ID
  selected_data <- data[data$type == item, "IDname"]
  
  # 创建一个临时数据框，包含基因ID
  temp_data <- data.frame(IDname = selected_data)
  
  # 计算基因数量
  num_genes <- nrow(temp_data)
  
  # 写入趋势信息和基因数量作为文件的第一行
  writeLines(paste0("Trend: ", item, " (", num_genes, " genes)\n"), con = nnnname)
  
  # 保存基因ID到文件
  write.table(temp_data, file = nnnname, append = TRUE,
              row.names = FALSE, 
              col.names = TRUE,  # 保存列名
              quote = F)
}



#####top

##### 使用Count数据的Top趋势分析 #####
setwd('E:/R/my edgeR/4.1趋势分析/对照组/top/')
library(data.table)
library(dplyr)
library(reshape2)
library(ggplot2)
library(edgeR)

# 1. 读取原始count数据
count_data <- as.data.frame(fread("E:/R/my edgeR/1.基因表达量计算/data/对照组.txt"))
rownames(count_data) <- count_data[,1]
count_data <- count_data[,-1, drop=FALSE]

# 2. 数据标准化（CPM）
cpm_data <- cpm(count_data, log=TRUE, prior.count=1)

# 3. 计算表达变化指标
count_stats <- data.frame(
  max = apply(cpm_data, 1, function(x) max(x)),
  min = apply(cpm_data, 1, function(x) min(x)),
  row.names = rownames(cpm_data)
)
count_stats$diff <- count_stats$max - count_stats$min
count_stats$log2FC <- count_stats$max - count_stats$min

# 4. 筛选Top基因
gene_trend_diff <- head(count_stats[order(-count_stats$diff), ], 20)
gene_trend_fc <- head(count_stats[order(-count_stats$log2FC), ], 20)

# 分开
plot_trend <- function(data, title_suffix, cpm_data) {
  common_genes <- intersect(rownames(data), rownames(cpm_data))
  plot_data <- as.data.frame(cpm_data[common_genes, , drop=FALSE])
  plot_data$gene <- rownames(plot_data)
  plot_data$rank <- match(plot_data$gene, rownames(data))
  
  melt_data <- reshape2::melt(plot_data, id.vars=c("gene", "rank"))
  
  ggplot(melt_data, aes(x=variable, y=value, group=gene, color=gene)) +
    geom_line(linewidth=0.8) +
    geom_point(size=1.5) +
    labs(title=paste("Top 20 Genes by", title_suffix),
         x="Samples", y="log2(CPM+1)") +
    theme_minimal() +
    theme(legend.position="none") +
    facet_wrap(~rank, ncol=4)
}

# 6. 绘制图形
pdf("div_top20_trend_plots.pdf", width=12, height=9)
plot_trend(gene_trend_diff, "Expression Difference", cpm_data)
plot_trend(gene_trend_fc, "Log2 Fold Change", cpm_data)
dev.off()

#整体
plot_trend <- function(data, title_suffix, cpm_data) {
  common_genes <- intersect(rownames(data), rownames(cpm_data))
  plot_data <- as.data.frame(cpm_data[common_genes, , drop=FALSE])
  plot_data$gene <- rownames(plot_data)
  
  melt_data <- reshape2::melt(plot_data, id.vars=c("gene"))
  
  ggplot(melt_data, aes(x=variable, y=value, group=gene, color=gene)) +
    geom_line(linewidth=0.8) +
    geom_point(size=1.5) +
    labs(title=paste("Top 20 Genes by", title_suffix),
         x="Samples", y="log2(CPM+1)") +
    theme_minimal() +
    theme(legend.position="right")
}

pdf("top20_trend_plots.pdf", width=12, height=9)
print(plot_trend(gene_trend_diff, "Expression Difference", cpm_data))
print(plot_trend(gene_trend_fc, "Log2 Fold Change", cpm_data))
dev.off()