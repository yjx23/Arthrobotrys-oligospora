setwd('E:/R/my edgeR/3.1差异分析/对照组/')
library(edgeR)
library(ggplot2)
library(gtools) 
library(writexl)
library(limma)
library(RColorBrewer)
library(gridExtra)
library(VennDiagram)
# 读取数据
countsData <- read.delim('E:/R/my edgeR/1.基因表达量计算/data/对照组.txt', row.names = 1, sep = '\t', check.names = FALSE)
# 将列名转换为因子，代表不同的样本组
groups <- colnames(countsData)
groups <- as.factor(groups)
# 获取因子水平的列表
levels_of_groups <- levels(groups)
# 获取因子水平的列表
# 提取组名中的数字部分并转换为数值
group_numbers <- as.numeric(gsub("c", "", levels_of_groups))
# 按数字大小排序组名
levels_of_groups <- levels_of_groups[order(group_numbers)]
# 检查排序后的组名
print(levels_of_groups)
# 生成顺序比较的组合（0 vs 1, 0 vs 2, 1 vs 2, 1 vs 3, ...）
groupCombinations <- combn(levels_of_groups, 2, simplify = FALSE)
groupCombinations <- sapply(groupCombinations, function(x) paste(x, collapse = " "))

# 检查输出
print(groupCombinations)
# 定义函数以进行单次两组比较并生成火山图
compareGroupsAndPlot <- function(groupA, groupB, countsData, groups) {
  idxA <- which(groups == groupA)
  idxB <- which(groups == groupB)
  
  if(length(idxA) == 0 || length(idxB) == 0) {
    message(paste("One or both groups (", groupA, ", ", groupB, ") not found in the data. Skipping this comparison."))
    return()
  }
  
  combinedIdx <- c(idxA, idxB)
  combinedGroups <- c(groups[idxA], groups[idxB])
  
  message(paste("Combining indices for groups:", groupA, "and", groupB))
  print(combinedIdx)
  print(combinedGroups)
  
  dge <- DGEList(counts = countsData[, combinedIdx], group = combinedGroups)
  
  print("DGEList created with:")
  print(dim(dge$counts))
  
  dge <- calcNormFactors(dge)
  
  bcv <- 0.1
  et <- exactTest(dge, dispersion = bcv^2)
  
  print("Exact test results summary:")
  print(summary(et))
  
  fc_cutoff <- 2
  pvalue_cutoff <- 0.05
  
  DEG_edgeR <- topTags(et, n = Inf)
  significant_DEGs <- DEG_edgeR$table[abs(DEG_edgeR$table$logFC) > fc_cutoff & DEG_edgeR$table$PValue < pvalue_cutoff, ]
  
  message(paste("Number of significant DEGs (", groupA, "vs", groupB, "):", nrow(significant_DEGs)))
  
  upGenes <- subset(DEG_edgeR$table, logFC > fc_cutoff)
  downGenes <- subset(DEG_edgeR$table, logFC < -fc_cutoff)
  
  write.table(rownames(upGenes), file = paste0(groupA, "_vs_", groupB, "_up_genes.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(rownames(downGenes), file = paste0(groupA, "_vs_", groupB, "_down_genes.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
  
  assignCategory <- function(logFC, fc_cutoff) {
    if(logFC > fc_cutoff) "Up"
    else if(logFC < -fc_cutoff) "Down"
    else "Nomol"
  }
  
  DEG_edgeR$table$Category <- sapply(DEG_edgeR$table$logFC, assignCategory, fc_cutoff = fc_cutoff)
  
  all_DEGs_labeled <- DEG_edgeR$table[!is.na(DEG_edgeR$table$Category), ]
  all_DEGs_with_labels <- cbind(RowNames = rownames(all_DEGs_labeled), all_DEGs_labeled)
  
  output_path <- paste0(groupA, "_vs_", groupB, "_DEGs.xlsx")
  write_xlsx(all_DEGs_with_labels, path = output_path)
  
  volcanoData <- data.frame(
    Gene = rownames(DEG_edgeR$table),
    logFC = DEG_edgeR$table$logFC,
    NegLogPvalue = -log10(DEG_edgeR$table$PValue),
    Category = DEG_edgeR$table$Category
  )
  
  volcanoPlot <- ggplot(volcanoData, aes(x = logFC, y = NegLogPvalue, color = Category)) +
    geom_point(alpha = 0.5) +
    scale_color_manual(name = "Regulation", values = c("Up" = "red", "Down" = "blue", "Nomol" = "gray")) +
    labs(title = paste0("Volcano Plot: ", groupA, " vs ", groupB), 
         x = "Log Fold Change", 
         y = "-log10(P-value)") +
    theme_bw() +
    theme(legend.position = "bottom") +
    geom_vline(xintercept = c(fc_cutoff, -fc_cutoff), linetype = "dashed") +
    geom_hline(yintercept = -log10(pvalue_cutoff), linetype = "dashed")
  
  ggsave(filename = paste0(groupA, "_vs_", groupB, "_volcano.pdf"),
         plot = volcanoPlot,
         width = 10, height = 8, units = "in", dpi = 300)
}

# 循环处理每一对组合
for (combo in groupCombinations) {
  groups <- unlist(strsplit(combo, " "))
  groupA <- groups[1]
  groupB <- groups[2]
  
  compareGroupsAndPlot(groupA, groupB, countsData, levels_of_groups)
}



# 主成分分析pca
countsData <- countsData[apply(countsData, 1, var) != 0, ]
data <- t(countsData)
dt <- scale(data)
head(dt)

dt <- dt[, colSums(is.na(dt)) == 0]
zero_cols <- apply(dt, 2, function(x) all(x == 0))
if (any(zero_cols, na.rm = TRUE)) {
  cat("全零列存在，列名为：\n")
  print(names(dt)[zero_cols])
}
dt <- dt[, !zero_cols]
pca <- prcomp(dt, center = TRUE, scale. = FALSE)
loadings <- pca$rotatio

N <-10
top_genes_PC1 <- rownames(loadings)[order(abs(loadings[, 1]), decreasing = TRUE)][1:N]
top_genes_PC2 <- rownames(loadings)[order(abs(loadings[, 2]), decreasing = TRUE)][1:N]
cat("对PC1贡献最大的前", N, "个基因：\n")
print(top_genes_PC1)
cat("对PC2贡献最大的前", N, "个基因：\n")
print(top_genes_PC2)
writeLines(top_genes_PC1, con = "./分析/主成分分析/10对PC1贡献最大的.txt")
writeLines(top_genes_PC2, con = "./分析/主成分分析/10对PC2贡献最大的.txt")

library(ggplot2)
library(ggrepel)
PC_scores <- pca$x
variance_explained <- pca$sdev^2 / sum(pca$sdev^2) * 100
sample_groups <- colnames(countsData)
PC_df <- data.frame(PC1 = PC_scores[, 1], PC2 = PC_scores[, 2], Group = sample_groups)
p <- ggplot(PC_df, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 5) +
  scale_color_discrete(name = "Sample Groups") +
  labs(title = "PCA of Transposed Gene Expression Data",
       x = paste0("PC1 (", round(variance_explained[1], 1), "% variance)"),
       y = paste0("PC2 (", round(variance_explained[2], 1), "% variance)"))
p_with_labels <- p + 
  geom_text_repel(aes(label = Group), size = 3, seed = 123)
ggsave("./分析/主成分分析/PCA_plot_C.pdf", plot = p_with_labels, width = 10, height = 8, dpi = 300)


####### To 数量总结.R Get 差异表达基因数量汇总



# 生成显著差异表达基因的合并列表并写入文件all_gene.txt
num <- length(levels_of_groups)
file_name <- character()

for (i in 1:(num-1)) {
  for (j in (i+1):num) {
    name1 <- levels_of_groups[i]
    name2 <- levels_of_groups[j]
    med <- sprintf('%s_vs_%s', name1, name2)
    file_name <- c(file_name, med)
  }
}

alldeg <- character()

for (item in file_name) {
  upFilePath <- paste0("E:/R/my edgeR/3.1差异分析/对照组/", item, "_up_genes.txt")
  downFilePath <- paste0("E:/R/my edgeR/3.1差异分析/对照组/", item, "_down_genes.txt")
  
  if (file.exists(upFilePath) && file.size(upFilePath) > 0) {
    cat("Reading up genes from: ", upFilePath, "\n")
    a <- read.table(upFilePath, header = FALSE, stringsAsFactors = FALSE)$V1
    cat("Read up genes: ", length(a), "\n")
  } else {
    cat("No valid up genes file found for: ", upFilePath, "\n")
    a <- character()
  }
  
  if (file.exists(downFilePath) && file.size(downFilePath) > 0) {
    cat("Reading down genes from: ", downFilePath, "\n")
    b <- read.table(downFilePath, header = FALSE, stringsAsFactors = FALSE)$V1
    cat("Read down genes: ", length(b), "\n")
  } else {
    cat("No valid down genes file found for: ", downFilePath, "\n")
    b <- character()
  }
  
  genelist <- unique(c(a, b))
  alldeg <- unique(c(alldeg, genelist))
  
  write.table(genelist, file = paste0("E:/R/my edgeR/3.1差异分析/对照组/", item, ".genelist"),
              quote = FALSE, col.names = FALSE, row.names = FALSE)
}

cat("Total number of unique genes: ", length(alldeg), "\n")
write.table(alldeg, file = './分析/all_gene.txt',
            quote = FALSE, col.names = FALSE, row.names = FALSE)




# 计算上调和下调基因的数量并去除重复
# 读取基因列表
read_gene_lists <- function(file_paths) {
  genes <- list()
  for (file_path in file_paths) {
    if (file.exists(file_path) && file.size(file_path) > 0) {
      # 读取文件，跳过第一行
      lines <- readLines(file_path)
      if (length(lines) > 1) {
        genes[[file_path]] <- as.character(lines[-1])
        if (length(genes[[file_path]]) == 0) {
          message(paste("Warning: No data read from file:", file_path))
        }
      } else {
        message(paste("Warning: File does not exist or is empty:", file_path))
        genes[[file_path]] <- character()
      }
    } else {
      message(paste("Warning: File does not exist or is empty:", file_path))
      genes[[file_path]] <- character()
    }
  }
  return(genes)
}

# 构建文件路径
get_file_paths <- function(base_dir, file_name) {
  up_files <- sapply(file_name, function(file_name) {
    paste0(base_dir, "/", file_name, "_up_genes.txt")
  })
  down_files <- sapply(file_name, function(file_name) {
    paste0(base_dir, "/", file_name, "_down_genes.txt")
  })
  return(list(up_files = up_files, down_files = down_files))
}


# 调用函数计算上调和下调基因的数量
base_dir <- "E:/R/my edgeR/3.1差异分析/对照组"

# 构建文件路径
file_paths <- get_file_paths(base_dir, file_name)

# 读取上调和下调基因
up_genes <- read_gene_lists(file_paths$up_files)
down_genes <- read_gene_lists(file_paths$down_files)

# 合并所有上调和下调基因
all_up_genes <- unique(unlist(up_genes))
all_down_genes <- unique(unlist(down_genes))

# 计算基因数量
up_count <- length(all_up_genes)
down_count <- length(all_down_genes)

# 输出结果
message(paste("Total number of unique up-regulated genes:", up_count))
message(paste("Total number of unique down-regulated genes:", down_count))


write.table(c("Total unique up-regulated genes:", up_count), file = './分析/unique_all_up_genes.txt',
            quote = FALSE, col.names = FALSE, row.names = FALSE, append = FALSE)
write.table(all_up_genes, file = './分析/unique_all_up_genes.txt',
            quote = FALSE, col.names = FALSE, row.names = FALSE, append = TRUE)

write.table(c("Total unique down-regulated genes:", down_count), file = './分析/unique_all_down_genes.txt',
            quote = FALSE, col.names = FALSE, row.names = FALSE, append = FALSE)
write.table(all_down_genes, file = './分析/unique_all_down_genes.txt',
            quote = FALSE, col.names = FALSE, row.names = FALSE, append = TRUE)

venn.plot <- draw.pairwise.venn(
  area1 = length(all_up_genes),
  area2 = length(all_down_genes),
  cross.area = length(intersect(all_up_genes, all_down_genes)),
  category = c("Up-regulated Genes", "Down-regulated Genes"),
  fill = c("red", "blue"),
  lty = c("blank", "blank"),
  cex = 2,
  cat.cex = 2,
  cat.pos = c(-27, 27),
  cat.dist = c(0.09, 0.09),
  ext.text = TRUE,
  ext.pos = 30,
  ext.dist = -0.05,
  ext.length = 0.85
)

pdf("./分析/up_vs_down_genes_venn.pdf", width = 10, height = 10)
grid.draw(venn.plot)
dev.off()

intersect_genes <- intersect(all_up_genes, all_down_genes)
intersect_count <- length(intersect_genes)
write.table(c("Total unique intersect genes:", intersect_count), file = './分析/intersect_genes.txt',
            quote = FALSE, col.names = FALSE, row.names = FALSE, append = FALSE)
write.table(intersect_genes, file = './分析/intersect_genes.txt',
            quote = FALSE, col.names = FALSE, row.names = FALSE, append = TRUE)

diff_genes_up_only <- setdiff(all_up_genes, all_down_genes)
diff_genes_down_only <- setdiff(all_down_genes, all_up_genes)

up_only_count <- length(diff_genes_up_only)
down_only_count <- length(diff_genes_down_only)

write.table(c("Total unique up-only genes:", up_only_count), file = './分析/up_only_genes.txt',
            quote = FALSE, col.names = FALSE, row.names = FALSE, append = FALSE)
write.table(diff_genes_up_only, file = './分析/up_only_genes.txt',
            quote = FALSE, col.names = FALSE, row.names = FALSE, append = TRUE)

write.table(c("Total unique down-only genes:", down_only_count), file = './分析/down_only_genes.txt',
            quote = FALSE, col.names = FALSE, row.names = FALSE, append = FALSE)
write.table(diff_genes_down_only, file = './分析/down_only_genes.txt',
            quote = FALSE, col.names = FALSE, row.names = FALSE, append = TRUE)