# 1. 读取原始count数据
count_data <- as.data.frame(fread("E:/R/my edgeR/1.1减法/FC_difference_data.txt"))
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