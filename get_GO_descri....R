library(data.table)

# 读取go-basic.obo文件
obo_file <- "E:/R/my edgeR/6.1基因注释/GO/富集数据/go-basic.obo"  # 替换为你的文件路径
obo_lines <- readLines(obo_file)

# 初始化变量
go_terms <- list()
current_term <- NULL
obsolete_terms <- c()

# 解析OBO文件
for (line in obo_lines) {
  if (grepl("^\\[Term\\]", line)) {
    # 开始新term
    if (!is.null(current_term)) {
      go_terms[[length(go_terms) + 1]] <- current_term
    }
    current_term <- list(ID = NA, Name = NA, Namespace = NA, Definition = NA, Obsolete = FALSE)
  } else if (grepl("^id:\\s+(GO:\\d+)", line)) {
    current_term$ID <- sub("^id:\\s+(GO:\\d+).*", "\\1", line)
  } else if (grepl("^name:\\s+(.+)", line)) {
    current_term$Name <- sub("^name:\\s+(.+)$", "\\1", line)
  } else if (grepl("^namespace:\\s+(.+)", line)) {
    current_term$Namespace <- sub("^namespace:\\s+(.+)$", "\\1", line)
  } else if (grepl("^def:\\s+(.+)", line)) {
    current_term$Definition <- sub("^def:\\s+\"(.+?)\".*", "\\1", line)
  } else if (grepl("^is_obsolete:\\s+true", line)) {
    current_term$Obsolete <- TRUE
    obsolete_terms <- c(obsolete_terms, current_term$ID)
  }
}

# 添加最后一个term
if (!is.null(current_term)) {
  go_terms[[length(go_terms) + 1]] <- current_term
}

# 转换为数据框
go_df <- rbindlist(go_terms, fill = TRUE)

# 过滤掉废弃的term
go_df <- go_df[!(ID %in% obsolete_terms), ]

# 简化namespace
go_df$Type <- ifelse(go_df$Namespace == "biological_process", "BP",
                     ifelse(go_df$Namespace == "molecular_function", "MF",
                            ifelse(go_df$Namespace == "cellular_component", "CC", NA)))

# 选择需要的列并重命名
result <- go_df[, .(ID, Type, Definition)]
setnames(result, c("GO", "Type", "Description"))

# 写入输出文件
output_file <- "E:/R/my edgeR/6.1基因注释/GO/富集数据/GO_basic_Description.txt"
fwrite(result, file = output_file, sep = "\t", quote = FALSE)

cat(sprintf("成功提取 %d 个GO term信息到文件: %s\n", nrow(result), output_file))