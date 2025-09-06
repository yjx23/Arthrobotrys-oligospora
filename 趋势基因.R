# 使用 grepl 函数检查 'type' 是否以 'd' 开头
filtered_data <- data[grepl("^dd", data$type), c("IDname", "type")]
filtered_data$d_count <- sapply(strsplit(as.character(filtered_data$type), ""), function(x) sum(x == "d"))
filtered_data$n_count <- sapply(strsplit(as.character(filtered_data$type), ""), function(x) sum(x == "n"))
write.table(filtered_data , file = "./统计/dd.txt", row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
#dn
filtered_data <- data[grepl("^dn", data$type), c("IDname", "type")]
filtered_data$d_count <- sapply(strsplit(as.character(filtered_data$type), ""), function(x) sum(x == "d"))
filtered_data$n_count <- sapply(strsplit(as.character(filtered_data$type), ""), function(x) sum(x == "n"))
write.table(filtered_data , file = "./统计/dn.txt", row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
#du
filtered_data <- data[grepl("^du", data$type), c("IDname", "type")]
filtered_data$d_count <- sapply(strsplit(as.character(filtered_data$type), ""), function(x) sum(x == "d"))
filtered_data$n_count <- sapply(strsplit(as.character(filtered_data$type), ""), function(x) sum(x == "n"))
write.table(filtered_data , file = "./统计/du.txt", row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)


# 使用 grepl 函数检查 'type' 是否以 'u' 开头
filtered_data <- data[grepl("^ud", data$type), c("IDname", "type")]
filtered_data$d_count <- sapply(strsplit(as.character(filtered_data$type), ""), function(x) sum(x == "d"))
filtered_data$n_count <- sapply(strsplit(as.character(filtered_data$type), ""), function(x) sum(x == "n"))
write.table(filtered_data , file = "./统计/ud.txt", row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
#dn
filtered_data <- data[grepl("^un", data$type), c("IDname", "type")]
filtered_data$d_count <- sapply(strsplit(as.character(filtered_data$type), ""), function(x) sum(x == "d"))
filtered_data$n_count <- sapply(strsplit(as.character(filtered_data$type), ""), function(x) sum(x == "n"))
write.table(filtered_data , file = "./统计/un.txt", row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
#du
filtered_data <- data[grepl("^uu", data$type), c("IDname", "type")]
filtered_data$d_count <- sapply(strsplit(as.character(filtered_data$type), ""), function(x) sum(x == "d"))
filtered_data$n_count <- sapply(strsplit(as.character(filtered_data$type), ""), function(x) sum(x == "n"))
write.table(filtered_data , file = "./统计/uu.txt", row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)


# 使用 grepl 函数检查 'type' 是否以 'n' 开头
filtered_data <- data[grepl("^nd", data$type), c("IDname", "type")]
filtered_data$d_count <- sapply(strsplit(as.character(filtered_data$type), ""), function(x) sum(x == "d"))
filtered_data$n_count <- sapply(strsplit(as.character(filtered_data$type), ""), function(x) sum(x == "n"))
write.table(filtered_data , file = "./统计/nd.txt", row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
#dn
filtered_data <- data[grepl("^nn", data$type), c("IDname", "type")]
filtered_data$d_count <- sapply(strsplit(as.character(filtered_data$type), ""), function(x) sum(x == "d"))
filtered_data$n_count <- sapply(strsplit(as.character(filtered_data$type), ""), function(x) sum(x == "n"))
write.table(filtered_data , file = "./统计/nn.txt", row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
#du
filtered_data <- data[grepl("^nu", data$type), c("IDname", "type")]
filtered_data$d_count <- sapply(strsplit(as.character(filtered_data$type), ""), function(x) sum(x == "d"))
filtered_data$n_count <- sapply(strsplit(as.character(filtered_data$type), ""), function(x) sum(x == "n"))
write.table(filtered_data , file = "./统计/nu.txt", row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)

# 仅包含 'n' 的行
filtered_data_n <- data[grepl("^n+$", data$type), c("IDname", "type")]
n_count <- nrow(filtered_data_n) # 计算基因ID的数量
write.table(filtered_data_n, file = "./统计/n_only.txt", row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
cat("Number of genes with 'n' only: ", n_count, "\n", file = "./统计/n_count.txt", append = TRUE)

# 仅包含 'u' 的行
filtered_data_u <- data[grepl("^u+$", data$type), c("IDname", "type")]
u_count <- nrow(filtered_data_u) # 计算基因ID的数量
write.table(filtered_data_u, file = "./统计/u_only.txt", row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
cat("Number of genes with 'u' only: ", u_count, "\n", file = "./统计/u_count.txt", append = TRUE)

# 仅包含 'd' 的行
filtered_data_d <- data[grepl("^d+$", data$type), c("IDname", "type")]
d_count <- nrow(filtered_data_d) # 计算基因ID的数量
write.table(filtered_data_d, file = "./统计/d_only.txt", row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
cat("Number of genes with 'd' only: ", d_count, "\n", file = "./统计/d_count.txt", append = TRUE)