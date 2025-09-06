library(data.table)

# 1. 读取go-basic.obo文件
obo_file <- "E:/R/my edgeR/6.1基因注释/GO/富集数据/go-basic.obo"
obo_lines <- readLines(obo_file)

# 2. 初始化存储变量
go_data <- list()
current_id <- ""
current_name <- ""
current_namespace <- ""
is_obsolete <- FALSE

# 3. 解析OBO文件
for (line in obo_lines) {
  if (grepl("^\\[Term\\]", line)) {
    # 保存前一个term（非obsolete）
    if (current_id != "" && !is_obsolete) {
      go_data[[current_id]] <- data.table(
        GO = current_id,
        Term = current_name,
        Type = current_namespace
      )
    }
    # 重置变量
    current_id <- ""
    current_name <- ""
    current_namespace <- ""
    is_obsolete <- FALSE
  } else if (grepl("^id:\\s+(GO:\\d+)", line)) {
    current_id <- sub("^id:\\s+(GO:\\d+).*", "\\1", line)
  } else if (grepl("^name:\\s+(.+)", line)) {
    current_name <- sub("^name:\\s+(.+)$", "\\1", line)
  } else if (grepl("^namespace:\\s+(.+)", line)) {
    current_namespace <- sub("^namespace:\\s+(.+)$", "\\1", line)
  } else if (grepl("^is_obsolete:\\s+true", line)) {
    is_obsolete <- TRUE
  }
}

# 4. 处理最后一个term
if (current_id != "" && !is_obsolete) {
  go_data[[current_id]] <- data.table(
    GO = current_id,
    Term = current_name,
    Type = current_namespace
  )
}

# 5. 合并结果并标准化Type
go_info <- rbindlist(go_data)
go_info$Type <- factor(
  go_info$Type,
  levels = c("biological_process", "molecular_function", "cellular_component"),
  labels = c("BP", "MF", "CC")
)

# 6. 保存结果
output_file <- "E:/R/my edgeR/6.1基因注释/GO/富集数据/GO_Terms_Info.tsv"
fwrite(go_info, file = output_file, sep = "\t", quote = FALSE)
output_file <- "E:/R/my edgeR/6.1基因注释/GO/富集数据/GO_Terms_type.txt"
fwrite(go_info, file = output_file, sep = "\t", quote = FALSE)

# 7. 打印统计信息
cat(sprintf(
  "提取完成！共获取 %d 个有效GO term\n保存路径: %s\n前6行示例:\n",
  nrow(go_info),
  output_file
))
print(head(go_info))