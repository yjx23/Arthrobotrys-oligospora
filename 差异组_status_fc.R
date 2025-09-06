# 设置工作目录
setwd('E:/R/my edgeR/1.1减法/')

# 加载必要的包
library(edgeR)
library(ggplot2)
library(gtools) 
library(writexl)
library(limma)
library(RColorBrewer)
library(gridExtra)
library(VennDiagram)
library(openxlsx)

# ==================== 第一部分：数据准备和差异分析 ====================

# 1. 定义更健壮的数据读取函数
read_data_safely <- function(file_path) {
  tryCatch({
    data <- read.delim(file_path, row.names = 1, sep = '\t', check.names = FALSE)
    if(nrow(data) == 0) stop("Empty data frame after reading")
    return(data)
  }, error = function(e) {
    message(paste("Error reading file:", file_path))
    message("Error message:", e$message)
    return(NULL)
  })
}

# 2. 读取数据并检查
processedData <- read_data_safely('E:/R/my edgeR/1.基因表达量计算/data/对照组.txt')
testData <- read_data_safely('E:/R/my edgeR/1.基因表达量计算/data/实验组.txt')

# 检查数据是否成功读取
if(is.null(processedData)){ 
   stop("Failed to read control group data")
  }
if(is.null(testData)) {
  stop("Failed to read test group data")
  }

# 3. 改进的组名处理函数
process_group_names <- function(group_names, prefix) {
 # 移除前缀并转换为数字
 group_numbers <- as.numeric(gsub(paste0("^", prefix), "", group_names))
 # 按数字排序
 ordered_groups <- group_names[order(group_numbers)]
 return(ordered_groups)
}

# 处理对照组组名
combinedGroups <- colnames(processedData)
clevels_of_groups <- process_group_names(combinedGroups, "c")
print(paste("Control groups ordered:", paste(clevels_of_groups, collapse = ", ")))

# 处理实验组组名
tombinedGroups <- colnames(testData)
tlevels_of_groups <- process_group_names(tombinedGroups, "t")
print(paste("Test groups ordered:", paste(tlevels_of_groups, collapse = ", ")))

# 4. 创建DGEList对象并归一化
create_normalized_dge <- function(count_data, groups) {
 dge <- DGEList(counts = count_data, group = groups)
 dge <- calcNormFactors(dge)
 return(dge)
}

dge_control <- create_normalized_dge(processedData, combinedGroups)
dge_test <- create_normalized_dge(testData, tombinedGroups)

# ==================== 第二部分：差异表达分析 ====================

# 改进的差异分析函数
perform_differential_analysis <- function(dge_object, group1, group2, bcv = 0.1) {
 # 检查组名是否存在
 if(!all(c(group1, group2) %in% colnames(dge_object$counts))) {
   warning(paste("One or both groups (", group1, ",", group2, ") not found in data"))
   return(NULL)
 }
 
 # 执行精确检验
 et <- exactTest(dge_object, pair = c(group1, group2), dispersion = bcv^2)
 deGenes <- topTags(et, n = Inf)
 
 # 添加更严格的显著性标准
 deGenes$table$Status <- with(deGenes$table, {
   ifelse(logFC > 2 & FDR < 0.05, "U",
          ifelse(logFC < -2 & FDR < 0.05, "D", "N"))
 })
 
 return(deGenes$table)
}

# 生成所有组合对
generate_comparisons <- function(groups) {
 combn(groups, 2, simplify = FALSE)
}

# 执行所有比较并收集结果
run_all_comparisons <- function(dge_object, group_levels, prefix) {
 comparisons <- generate_comparisons(group_levels)
 fold_changes <- list()
 statuses <- list()
 
 for (comp in comparisons) {
   groupA <- comp[1]
   groupB <- comp[2]
   comp_name <- paste(groupA, "vs", groupB)
   
   result <- perform_differential_analysis(dge_object, groupA, groupB)
   
   if(!is.null(result)) {
     fold_changes[[comp_name]] <- result$logFC
     statuses[[comp_name]] <- result$Status
   }
 }
 
 # 转换为数据框
 fc_df <- as.data.frame(fold_changes)
 status_df <- as.data.frame(statuses)
 
 # 设置行名
 rownames(fc_df) <- rownames(dge_object$counts)
 rownames(status_df) <- rownames(dge_object$counts)
 
 return(list(fold_changes = fc_df, statuses = status_df))
}

# 执行对照组和实验组的分析
control_results <- run_all_comparisons(dge_control, clevels_of_groups, "c")
test_results <- run_all_comparisons(dge_test, tlevels_of_groups, "t")

# 保存结果
write_results <- function(results, base_path) {
 write.table(results$fold_changes, 
             file = paste0(base_path, "_fold_changes.txt"), 
             sep = "\t", quote = FALSE)
 write.table(results$statuses, 
             file = paste0(base_path, "_statuses.txt"), 
             sep = "\t", quote = FALSE)
}

write_results(control_results, "control")
write_results(test_results, "test")

# ==================== 第三部分：状态比较 ====================

# 改进的状态比较函数
compare_statuses <- function(exp_status, ctrl_status, exp_fc, ctrl_fc) {
  # 处理NA值
  if(any(is.na(c(exp_status, ctrl_status, exp_fc, ctrl_fc)))) {
    return("NA")
  }
  
  # 状态不同的情况（保持原逻辑）
  if(exp_status != ctrl_status) {
    if(ctrl_status == "U" && exp_status %in% c("N", "D")) {
      return("D")
    } else if(ctrl_status == "D" && exp_status %in% c("N", "U")) {
      return("U")
    } else if(ctrl_status == "N") {
      return(exp_status)
    }
  } 
  
  # 状态相同的情况（转换为原始FC再比较）
  original_exp_fc <- 2^exp_fc  # 转换回原始FC
  original_ctrl_fc <- 2^ctrl_fc
  
  # 避免除以0（当原始_ctrl_fc接近0时）
  if(original_ctrl_fc < 1e-10) return("N")
  
  fold_change_ratio <- original_exp_fc / original_ctrl_fc
  
  # 设置阈值（原始FC尺度）
  if(fold_change_ratio >= 2) {
    return("U")
  } else if(fold_change_ratio <= 0.5) {
    return("D")
  } else {
    return("N")
  }
}

# 主比较函数
perform_comparison_analysis <- function(test_fc, test_status, control_fc, control_status) {
 # 确保数据一致
 if(!identical(rownames(test_fc), rownames(control_fc)) || 
    !identical(colnames(test_fc), colnames(control_fc))) {
   stop("Row or column names do not match between test and control data")
 }
 
 comparison_matrix <- matrix(NA, nrow = nrow(test_status), ncol = ncol(test_status))
 rownames(comparison_matrix) <- rownames(test_status)
 colnames(comparison_matrix) <- colnames(test_status)
 
 for(i in 1:nrow(test_status)) {
   gene <- rownames(test_status)[i]
   
   for(j in 1:ncol(test_status)) {
     comparison <- colnames(test_status)[j]
     
     exp_status <- as.character(test_status[i, j])
     ctrl_status <- as.character(control_status[i, j])
     exp_fc <- as.numeric(test_fc[i, j])
     ctrl_fc <- as.numeric(control_fc[i, j])
     
     comparison_matrix[i, j] <- compare_statuses(exp_status, ctrl_status, exp_fc, ctrl_fc)
   }
 }
 
 return(as.data.frame(comparison_matrix))
}
colnames(test_results$fold_changes) <- colnames(control_results$fold_changes)
colnames(test_results$statuses) <- colnames(control_results$statuses)

# 执行比较
final_comparison <- perform_comparison_analysis(
 test_results$fold_changes, 
 test_results$statuses,
 control_results$fold_changes,
 control_results$statuses
)
# 修改列名，去掉所有的"c"
colnames(final_comparison) <- gsub("c", "", colnames(final_comparison))

# 检查修改后的列名
head(colnames(final_comparison))
# 保存最终结果
write.xlsx(final_comparison, "foldchange_status.xlsx",row.names=TRUE)



# ==================== 第四部分：差异数据生成 ====================

control_data <- read.delim('E:/R/my edgeR/1.1减法/control_fold_changes.txt', row.names = 1, sep = '\t', check.names = FALSE)
test_data <- read.delim('E:/R/my edgeR/1.1减法/test_fold_changes.txt', row.names = 1, sep = '\t', check.names = FALSE)


# 确保两组数据的基因ID顺序一致
if (!identical(rownames(control_data), rownames(test_data))) {
  stop("基因ID不匹配，请检查输入文件。")
}
# 计算实验组与对照组的差异
difference_data <- (2^test_data) / (2^control_data)
colnames(difference_data) <- gsub("t", "", colnames(difference_data))
# 将结果保存到新的TXT文件
write.table(difference_data, file = "FC_difference_data.txt", sep = "\t", quote = FALSE, col.names = NA)

#===================== 第五部分：总结差异基因 ========================
# 加载必要的包
library(openxlsx)
library(dplyr)

# 设置工作目录
setwd('E:/R/my edgeR/1.1减法/')

# 读取foldchange_status.xlsx
final_comparison <- read.xlsx("E:/R/my edgeR/1.1减法/foldchange_status.xlsx", rowNames = TRUE)

# 读取FC_difference_data.txt
difference_data <- read.delim("E:/R/my edgeR/1.1减法/FC_difference_data.txt", row.names = 1, sep = "\t", check.names = FALSE)

# 假设我们已经知道了哪些比较是感兴趣的，这里以所有列为例子
comparisons <- colnames(final_comparison)

# 初始化一个列表来存储显著差异基因的信息
sig_genes_info <- list()

for (comparison in comparisons) {
  # 获取当前比较的状态和折叠变化比率
  current_status <- final_comparison[[comparison]]
  current_fold_change <- difference_data[[comparison]]
  
  # 筛选出显著差异基因（状态为"U"且FoldChange > 2 或者 状态为"D"且FoldChange < 0.5）
  sig_genes_up <- which(current_status == "U" & current_fold_change > 2, arr.ind = TRUE)
  sig_genes_down <- which(current_status == "D" & current_fold_change < 0.5, arr.ind = TRUE)
  
  sig_genes <- c(sig_genes_up, sig_genes_down)
  
  if(length(sig_genes) > 0) {
    sig_genes_df <- data.frame(
      GeneID = rownames(final_comparison)[sig_genes],
      Status = current_status[sig_genes],
      FoldChange = current_fold_change[sig_genes],
      Comparison = comparison
    )
    
    # 将结果添加到列表中
    sig_genes_info[[comparison]] <- sig_genes_df
  }
}

# 合并所有比较的显著差异基因信息
all_sig_genes <- bind_rows(sig_genes_info)

# 去除重复的基因ID，保留每个基因在不同比较中的所有记录
unique_sig_genes <- all_sig_genes %>% distinct(GeneID, .keep_all = TRUE)

# 保存显著差异基因的信息
save_significant_genes <- function(df, filename) {
  write.table(df, file = filename, sep = "\t", quote = FALSE, row.names = FALSE)
}

# 调用保存函数
save_significant_genes(unique_sig_genes$GeneID, "consolidated_significant_genes.txt")

print("显著差异基因已成功提取、整合并保存！")