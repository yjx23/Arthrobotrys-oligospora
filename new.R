setwd("E:/R/my edgeR/8.1网络拓扑属性/对照组/")
library(igraph)
library(ggplot2)
library(reshape2)
library(readxl)
library(Matrix)
data <- as.data.frame(read_excel("E:/R/my edgeR/1.基因表达量计算/data/对照组_fpkm.xlsx"))
rownames(data) <- data[, 1]  
data <- data[, -1]
t_data<- t(data)
data <- as.data.frame(t_data)
write.csv(data, "t_data.csv", row.names = FALSE)

#————————————————————————————————————————#数据预处理
# 在第一步开始前，记录初始的基因ID列表
initial_gene_ids <- colnames(data)
# 获取 NA 值的位置
na_location <- which(is.na(data), arr.ind = TRUE)
if(nrow(na_location) > 0) { # 如果有 NA 值
  print("以下是NA值所在的行列位置：")
  print(na_location)
} else {
  cat("数据中不含有NA值。\n")
}
# 第一步：检查并删除含 NA 的基因
#data <- data[complete.cases(data), ]
# 第二步：计算标准差并过滤标准差过小的基因
gene_sds <- apply(data, 2, sd)
min_sd <- 1e-6
# 判断是否有标准差过小的基因
if(any(gene_sds < min_sd)) {
  cat("存在标准差过小的基因。\n")
  
  # 找出标准差过小的基因的逻辑向量
  small_sd_genes <- gene_sds < min_sd
  
  # 获取这些基因的名字或ID
  small_sd_gene_names <- names(small_sd_genes)[small_sd_genes]
  
  # 打印被标记为标准差过小的基因名
  print("以下是标准差过小的基因：")
  print(small_sd_gene_names)
  
  # 如果需要获取这些基因在原始数据框中的具体行列位置
  # 注意这里的行是基于基因名（即data的行名），列则是所有列
  for(gene_name in small_sd_gene_names) {
    row_index <- which(colnames(data) == gene_name)
    cat("基因", gene_name, "位于第", row_index, "列。\n")
  }
} else {
  cat("没有发现标准差过小的基因。\n")
}

# 从原始数据框中移除这些基因对应的列
data_filtered <- data[, !colnames(data) %in% small_sd_gene_names, drop = FALSE]

# 保存第二步后剩余的基因ID
gene_ids_after_sd_filter <- colnames(data_filtered)

#————————————————————————————————————#计算相关性
# 第三步：计算相关性矩阵
pcc_matrix <- cor(log2(data_filtered + 1), use = "complete.obs")
# 第四步：检查是否对称
is.symmetric <- function(mat, tol = .Machine$double.eps^0.5) {
  all(abs(mat - t(mat)) <= tol, na.rm = TRUE)
}
cat("pcc_matrix 是否对称:", is.symmetric(pcc_matrix), "\n")
write.csv(pcc_matrix, "pcc_matrix.csv", row.names = FALSE)


#————————————————————————————————————————————#确定最优阈值
# 定义阈值序列（更细密的间隔）
thresholds <- seq(0.7, 0.95, by = 0.05)
# 初始化结果存储
results <- data.frame(
  threshold = thresholds,
  edges = numeric(length(thresholds)),
  nodes = numeric(length(thresholds)),
  modularity = numeric(length(thresholds))
)

# 遍历每个阈值构建网络并计算参数
for (i in seq_along(thresholds)) {
  thr <- thresholds[i]
  
  # 创建邻接矩阵（稀疏矩阵）
  adj_matrix <- Matrix(abs(pcc_matrix) >= thr, sparse = TRUE)
  adj_matrix <- forceSymmetric(adj_matrix)  # 强制对称
  diag(adj_matrix) <- FALSE
  
  # 构建无向图
  net <- graph_from_adjacency_matrix(as.matrix(adj_matrix), mode = "undirected")
  
  # 移除孤立节点
  net <- delete_vertices(net, degree(net) == 0)
  
  # 存储边数和节点数
  results$edges[i] <- ecount(net)
  results$nodes[i] <- vcount(net)
  
  # 计算模块性（仅当有足够节点时）
  if (vcount(net) > 1) {
    fg <- cluster_fast_greedy(net)
    results$modularity[i] <- modularity(fg)
  } else {
    results$modularity[i] <- NA
  }
}

# 7. 绘制边数和节点数关系图
results_long <- melt(results, id.vars = "threshold", 
                     variable.name = "type", 
                     value.name = "value")

network_plot <- ggplot(results_long, aes(x = threshold, y = value, color = type)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  scale_color_manual(
    values = c("edges" = "red", "nodes" = "blue", "modularity" = "green3"),
    labels = c("edges" = "边数目", "nodes" = "节点数目", "modularity" = "模块性")
  ) +
  labs(
    title = "阈值与网络规模的关系",
    x = "相关系数阈值", 
    y = "数量",
    color = "参数类型"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "top",
    panel.grid.major = element_line(color = "gray90")
  ) +
  scale_x_continuous(breaks = thresholds) +
  facet_wrap(~ type, scales = "free_y", ncol = 1)


optimal_thr <- 0.85
cat("推荐最优阈值:", optimal_thr, "\n")

# 在图中标注最优阈值
network_plot <- network_plot + 
  geom_vline(xintercept = 0.85, linetype = "dashed", color = "black") +
  annotate("text", x = optimal_thr, y = Inf, 
           label = paste("推荐阈值:", 0.85), 
           vjust = 2, hjust = -0.1, color = "black")

# 9. 保存结果
print(network_plot)
ggsave("threshold.png", network_plot, 
       width = 8, height = 6, dpi = 300)
write.csv(results, "threshold.csv", row.names = FALSE)

# 清除所有图层
graphics.off()

# 使用最优阈值构建网络
adj_matrix_optimal <- Matrix(abs(pcc_matrix) >= optimal_thr, sparse = TRUE)
diag(adj_matrix_optimal) <- FALSE
net_optimal <- graph_from_adjacency_matrix(as.matrix(adj_matrix_optimal), mode = "undirected")
net_optimal <- delete_vertices(net_optimal, degree(net_optimal) == 0)

# 计算节点度
degrees <- degree(net_optimal)

# 度分布图
degree_distribution <- table(degrees) / length(degrees)
degree_distribution_df <- data.frame(degree = as.numeric(names(degree_distribution)), probability = as.numeric(degree_distribution))

ggplot(degree_distribution_df, aes(x = degree, y = probability)) +
  geom_point() +
  scale_x_continuous(limits = c(0, 1600), breaks = seq(0, 1600, by = 200)) +
  labs(title = "Degree Distribution", x = "Degree", y = "Probability") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# 对数尺度下的度分布
log_degree_distribution_df <- data.frame(log_degree = log(degree_distribution_df$degree), log_probability = log(degree_distribution_df$probability))

# 线性拟合
fit <- lm(log_probability ~ log_degree, data = log_degree_distribution_df)
summary(fit)

# 提取斜率和 R² 值
slope <- coef(fit)[2]
r_squared <- summary(fit)$r.squared

# R²-slope 图
ggplot(log_degree_distribution_df, aes(x = log_degree, y = log_probability)) +
  geom_point(color = "blue") +
  geom_abline(intercept = coef(fit)[1], slope = slope, color = "red", linetype = "dashed") +
  labs(title = "R²-slope Plot", x = "log Degree", y = "log Probability") +
  annotate("text", x = 0.5, y = -1, label = paste("Fit: slope=", round(slope, 2), ", R²=", round(r_squared, 2)), color = "black") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
library(gridExtra)

# 创建两个图形对象
library(ggplot2)

# 假设 df 已经被定义并包含 degree 和 probability 列
p1 <- ggplot(degree_distribution_df, aes(x = degree, y = probability)) +
  geom_area(fill = "lightblue", alpha = 0.8) +  
  labs(title = "Degree Distribution",
       x = "Degree",
       y = "Probability") +
  theme_classic() +  
  theme(plot.title = element_text(hjust = 0.5)) 

print(p1)
p2 <- ggplot(log_degree_distribution_df, aes(x = log_degree, y = log_probability)) +
  geom_point(color = "blue") +
  geom_abline(intercept = coef(fit)[1], slope = slope, color = "red", linetype = "dashed") +
  labs(title = "R²-slope Plot", x = "log Degree", y = "log Probability") +
  annotate("text", x = 0.5, y = -1, label = paste("Fit: slope=", round(slope, 2), ", R²=", round(r_squared, 2)), color = "black") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# 合并两个图形
c <- grid.arrange(p1, p2, ncol = 2)
ggsave("network.png", c,width = 10, height = 5, dpi = 300)

# ==================== 6. 拓扑属性计算 ====================
# ==================== 网络拓扑属性计算函数 ====================
calculate_topology_properties <- function(net) {
  # 计算基本属性
  properties <- list(
    # 节点和边数量
    num_nodes = vcount(net),
    num_edges = ecount(net),
    
    # 度相关指标
    avg_degree = mean(degree(net)),
    degree_distribution = table(degree(net))/vcount(net),
    
    # 网络结构指标
    clustering_coefficient = transitivity(net, type = "global"),
    avg_path_length = mean_distance(net, directed = FALSE),
    diameter = diameter(net),
    density = edge_density(net),
    
    # 社区结构
    modularity = modularity(cluster_fast_greedy(net)),
    
    # 连通性
    components = {
      comp <- components(net)
      list(
        num_components = comp$no,
        largest_component_size = max(comp$csize),
        component_sizes = table(comp$csize)
      )
    },
    
    # 中心性指标
    hub_genes = {
      deg <- degree(net)
      names(sort(deg, decreasing = TRUE))[1:5]
    },
    betweenness_centralization = centr_betw(net)$centralization,
    
    # 小世界特性
    small_world_ratio = {
      rand_net <- sample_gnm(vcount(net), ecount(net))
      (transitivity(net)/transitivity(rand_net)) / 
        (mean_distance(net)/mean_distance(rand_net))
    }
  )
  
  return(properties)
}

# 使用函数计算拓扑属性
topology_properties <- calculate_topology_properties(net_optimal)

# ==================== 结果整理与输出 ====================
# 创建简洁的数据框输出
topology_df <- data.frame(
  Metric = c(
    "节点数量", "边数量", "平均度", 
    "聚类系数", "平均路径长度", "网络直径",
    "网络密度", "模块度", "连通组件数目",
    "最大连通组件大小", "小世界系数"
  ),
  Value = c(
    topology_properties$num_nodes,
    topology_properties$num_edges,
    topology_properties$avg_degree,
    topology_properties$clustering_coefficient,
    topology_properties$avg_path_length,
    topology_properties$diameter,
    topology_properties$density,
    topology_properties$modularity,
    topology_properties$components$num_components,
    topology_properties$components$largest_component_size,
    topology_properties$small_world_ratio
  ),
  Description = c(
    "网络中的基因(节点)总数",
    "基因间共表达关系(边)的总数",
    "每个基因平均的连接数量",
    "衡量网络聚集程度的指标，0-1之间",
    "网络中任意两个基因间的最短路径平均长度",
    "网络中最长的最短路径长度",
    "实际边数与可能最大边数的比值",
    "衡量网络社区结构的指标，值越高社区结构越明显",
    "网络中互不连通的子网络数量",
    "最大连通子网络中的基因数量",
    "衡量小世界特性的指标，>1.5可认为具有小世界特性"
  )
)
# 查看结果
print(topology_df)

# 保存为 CSV 文件
write.csv(topology_df, "network_topology_properties.csv", row.names = FALSE)
write.csv(pcc_matrix, "pcc_matrix.csv", row.names = FALSE)
