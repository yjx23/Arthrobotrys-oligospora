# 加载必要库
library(enrichplot)
library(data.table)
library(clusterProfiler)
library(openxlsx)
library(ggplot2)
library(dplyr)

setwd("E:/R/my edgeR/6.1基因注释/")

#=================================== GO 函数 =========================================
GO <- function(name, a, file) {
  df <- enricher(gene = a,
                 pvalueCutoff = 1,
                 qvalueCutoff = 1,
                 pAdjustMethod = "BH",
                 TERM2GENE = go2gene,
                 TERM2NAME = go2name)
  
  if (is.null(df)) {
    message(paste(name, "GO enricher 返回空值"))
    return(NULL)
  }
  
  ego <- as.data.frame(df)
  colnames(ego)[colnames(ego) == "ID"] <- "GO"
  ego <- merge(ego, go2type, by = "GO", all.x = TRUE)
  ego <- ego[order(ego$qvalue), ]
  
  write.table(ego, file = paste0(file, ".go.all.txt"), quote = FALSE, sep = "\t", row.names = FALSE)
  
  ego_filtered <- subset(ego, pvalue <= 0.05 & qvalue <= 0.05)
  if (nrow(ego_filtered) == 0) {
    message(paste(name, "GO没有满足 pvalue <= 0.05 且 qvalue <= 0.05 的结果"))
    return(list(all = ego))
  }
  
  write.table(ego_filtered, file = paste0(file, ".go.significant.txt"), quote = FALSE, sep = "\t", row.names = FALSE)
  
  return(list(all = ego, significant = ego_filtered))
}

#=================================== KEGG 函数 =======================================
KEGG <- function(name, a, file) {
  df <- enricher(gene = a,
                 pvalueCutoff = 1,
                 qvalueCutoff = 1,
                 pAdjustMethod = "BH",
                 TERM2GENE = ko2gene,
                 TERM2NAME = ko2name)
  
  if (is.null(df)) {
    message(paste(name, "KEGG enricher 返回空值"))
    return(NULL)
  }
  
  ego <- as.data.frame(df)
  colnames(ego)[colnames(ego) == "ID"] <- "PATHWAY"
  ego <- ego[order(ego$qvalue), ]
  
  write.table(ego, file = paste0(file, ".kegg.all.txt"), quote = FALSE, sep = "\t", row.names = FALSE)
  
  ego_filtered <- subset(ego, pvalue <= 0.05 & qvalue <= 0.05)
  if (nrow(ego_filtered) == 0) {
    message(paste(name, "KEGG没有满足 pvalue <= 0.05 且 qvalue <= 0.05 的结果"))
    return(list(all = ego))
  }
  
  write.table(ego_filtered, file = paste0(file, ".kegg.significant.txt"), quote = FALSE, sep = "\t", row.names = FALSE)
  
  return(list(all = ego, significant = ego_filtered))
}

#=============================== 数据准备：GO & KEGG 注释 =============================
### GO 数据
{
  gene_to_go <- fread("E:/R/my edgeR/6.1基因注释/（GO注释结果）out.emapper.annotations.GO.txt", header = FALSE)
  colnames(gene_to_go) <- c("gene_ID", "GO ID")
  go2gene <- gene_to_go
  go2name <- as.data.frame(fread("E:/R/my edgeR/6.1基因注释/GO/富集数据/GO_Terms_type.txt"))[, c(1, 2)]
  go2type <- as.data.frame(fread("E:/R/my edgeR/6.1基因注释/GO/富集数据/GO_Terms_type.txt"))[, c(1, 3)]
  
  obsolete_rows <- go2name[grep("obsolete", go2name$Term), ]
  obsolete_id <- obsolete_rows$GO
  go2gene <- go2gene[!(go2gene$`GO ID` %in% obsolete_id),]
  go2gene <- go2gene[go2gene$`GO ID` != "-"]
  go2gene <- go2gene[go2gene$`GO ID` %in% go2name$GO,]
  go2gene <- select(go2gene, `GO ID`, gene_ID)
}

### KEGG 数据
{
  ko2gene <- as.data.frame(fread("E:/R/my edgeR/6.1基因注释/（通路）out.emapper.annotations.KEGG_Pathway.txt", header = FALSE))
  colnames(ko2gene) <- c("gene_ID", "KEGG pathway ID")
  ko2name <- as.data.frame(fread("E:/R/my edgeR/6.1基因注释/KEGG/富集数据/pathway.txt", header = FALSE))
  colnames(ko2name) <- c("KEGG pathway ID", "Pathway Name")
  
  ko2gene <- ko2gene[ko2gene$`KEGG pathway ID` %in% ko2name$`KEGG pathway ID`, ]
  ko2gene <- ko2gene[!grepl("^map05", ko2gene$`KEGG pathway ID`), ]
  ko2gene <- select(ko2gene, `KEGG pathway ID`, gene_ID)
  ko2name <- ko2name[!grepl("^map05", ko2name$`KEGG pathway ID`), ]
}

#============================== 1.对照组——显著差异 ==============================
setwd("E:/R/my edgeR/3.1差异分析/对照组/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  
  genes <- read.table(file, header = TRUE)$x
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/对照组/GO富集结果/1.显著差异基因/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/对照组/KEGG富集结果/1.显著差异基因/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}


#============================== 1.实验组——显著差异=================================
setwd("E:/R/my edgeR/3.1差异分析/实验组/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  
  genes <- read.table(file, header = TRUE)$x
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/实验组/GO富集结果/1.显著差异基因/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/实验组/KEGG富集结果/1.显著差异基因/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}

#============================== 1.差异组——显著差异=================================
setwd("E:/R/my edgeR/1.1减法/显著差异基因/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[2]
  genes <- read.table(file, header = TRUE)$GeneID
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组/GO富集结果/1.显著差异基因/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组/KEGG富集分析/1.显著差异基因/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}
#============================== 1.差异组2——显著差异=================================
setwd("E:/R/my edgeR/3.1差异分析/差异组2/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[1]
  genes <- read.table(file, header = TRUE)$x
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/GO富集结果/1.显著差异基因/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/KEGG富集分析/1.显著差异基因/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}
#============================== 2.对照组——top20趋势 ==============================
setwd("E:/R/my edgeR/4.1趋势分析/对照组/top/")
file <- list.files(pattern = "top_20_gene_fc_genename.txt", full.names = TRUE)

  name <- tools::file_path_sans_ext(basename(file))
  
  genes <- read.table(file, header = TRUE)$x
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/对照组/GO富集结果/2.趋势基因/top20/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/对照组/KEGG富集结果/2.趋势基因/top20/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }



  
#============================== 2.实验组——top20趋势 ==============================
  setwd("E:/R/my edgeR/4.1趋势分析/实验组/top/")
  file <- list.files(pattern = "top_20_gene_fc_genename.txt", full.names = TRUE)
  
  name <- tools::file_path_sans_ext(basename(file))
  
  genes <- read.table(file, header = TRUE)$x
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/实验组/GO富集结果/2.趋势基因/top20/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/实验组/KEGG富集结果/2.趋势基因/top20/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
  
  
  
  
  
#============================== 2.差异组——top20趋势 ==============================
  setwd("E:/R/my edgeR/4.1趋势分析/差异组/top20/")
  file <- list.files(pattern = "top_20_gene_fc_genename.txt", full.names = TRUE)
  
  name <- tools::file_path_sans_ext(basename(file))
  
  genes <- read.table(file, header = TRUE)$x
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组/GO富集结果/2.趋势基因/top20/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组/KEGG富集结果/2.趋势基因/top20/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
  
  
  
  
  
  
#============================== 2.差异组2——top20趋势 ==============================
  setwd("E:/R/my edgeR/4.1趋势分析/差异组2/top/")
  file <- list.files(pattern = "top20_FC_genes.txt", full.names = TRUE)
  
  name <- tools::file_path_sans_ext(basename(file))
  
  genes <- read.table(file, header = TRUE)
  genes <- rownames(genes)
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/GO富集结果/2.趋势基因/top20/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/KEGG富集结果/2.趋势基因/top20/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
  
  
  
  
  
  
  
#============================== 2.1对照组——趋势——两两比对 ==============================
setwd("E:/R/my edgeR/4.1趋势分析/对照组/两两比对/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  
  genes <- read.table(file, skip = 3, header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/对照组/GO富集结果/2.趋势基因/1.两两对比/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/对照组/KEGG富集结果/2.趋势基因/1.两两对比/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}


#============================== 2.1实验组——趋势——两两比对=================================
setwd("E:/R/my edgeR/4.1趋势分析/实验组/两两比对/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  
  genes <- read.table(file, skip = 3, header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/实验组/GO富集结果/2.趋势基因/1.两两对比/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/实验组/KEGG富集结果/2.趋势基因/1.两两对比"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}

#============================== 2.1差异组——趋势=================================
setwd("E:/R/my edgeR/4.1趋势分析/差异组/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[2]
  genes <- read.table(file, skip = 3, header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组/GO富集结果/2.趋势基因/1.两两比对/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组/KEGG富集分析/2.趋势基因/1.两两比对/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}
#============================== 2.1差异组2——趋势——两两比对=================================
setwd("E:/R/my edgeR/4.1趋势分析/差异组2/两两比较/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[1]
  genes <- read.table(file, skip = 3, header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/GO富集结果/2.趋势基因/1.两两比对/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/KEGG富集分析/2.趋势基因/1.两两比对/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}
#============================== 2.2对照组——趋势——连续两组 ==============================
setwd("E:/R/my edgeR/4.1趋势分析/对照组/相邻两比对/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  
  genes <- read.table(file, skip = 3, header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/对照组/GO富集结果/2.趋势基因/2.连续两对比/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/对照组/KEGG富集结果/2.趋势基因/2.连续两对比/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}


#============================== 2.2实验组——趋势——连续两组=================================
setwd("E:/R/my edgeR/4.1趋势分析/实验组/相邻两比对/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  
  genes <- read.table(file, skip = 3, header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/实验组/GO富集结果/2.趋势基因/2.连续两对比/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/实验组/KEGG富集结果/2.趋势基因/2.连续两对比/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}

#============================== 2.2差异组2——趋势——连续两组=================================
setwd("E:/R/my edgeR/4.1趋势分析/差异组2/相邻俩比较/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  file <- filenames[1]
  genes <- read.table(file, skip = 3, header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/GO富集结果/2.趋势基因/2.连续两比对/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/KEGG富集结果/2.趋势基因/2.连续两比对/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}


#============================== 3.1对照组——聚类——模糊聚类 ==============================
setwd("E:/R/my edgeR/5.1聚类/对照组/模糊聚类/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.table(file, skip = 1, header = FALSE)$V2
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/对照组/GO富集结果/3.聚类集/1.模糊聚类/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/对照组/KEGG富集结果/3.聚类集/1.模糊聚类/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}


#============================== 3.1实验组——聚类——模糊聚类=================================
setwd("E:/R/my edgeR/5.1聚类/实验组/模糊聚类/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.table(file, skip = 1, header = FALSE)$V2
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/实验组/GO富集结果/3.聚类集/1.模糊聚类/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/实验组/KEGG富集结果/3.聚类集/1.模糊聚类/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}

#============================== 3.1差异组——聚类——模糊聚类=================================
setwd("E:/R/my edgeR/5.1聚类/差异组/模糊聚类/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.table(file, skip = 1, header = FALSE)$V2
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组/GO富集结果/3.聚类集/1.模糊聚类/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组/KEGG富集分析/3.聚类集/1.模糊聚类/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}
#============================== 3.1差异组2——聚类——模糊聚类=================================
setwd("E:/R/my edgeR/5.1聚类/差异组2/模糊聚类/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[1]
  genes <- read.table(file, skip = 1, header = FALSE)$V2
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/GO富集结果/3.聚类集/1.模糊聚类/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/KEGG富集结果/3.聚类集/1.模糊聚类/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}

#============================== 3.2对照组——聚类——双向聚类 ==============================
setwd("E:/R/my edgeR/5.1聚类/对照组/双向聚类/cluster/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.table(file, header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/对照组/GO富集结果/3.聚类集/2.双向聚类/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/对照组/KEGG富集结果/3.聚类集/2.双向聚类/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}


#============================== 3.2实验组——聚类——双向聚类=================================
setwd("E:/R/my edgeR/5.1聚类/实验组/双向聚类/cluster/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.table(file,  header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/实验组/GO富集结果/3.聚类集/2.双向聚类/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/实验组/KEGG富集结果/3.聚类集/2.双向聚类/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}

#============================== 3.2差异组——聚类——双向聚类=================================
setwd("E:/R/my edgeR/5.1聚类/差异组/双向聚类/cluster/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.table(file,  header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组/GO富集结果/3.聚类集/2.双向聚类/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组/KEGG富集结果/3.聚类集/2.双向聚类/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}
#============================== 3.2差异组2——聚类——双向聚类=================================
setwd("E:/R/my edgeR/5.1聚类/差异组2/双向聚类/cluster/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[1]
  genes <- read.table(file, header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/GO富集结果/3.聚类集/2.双向聚类/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/KEGG富集结果/3.聚类集/2.双向聚类/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}

#============================== 4.对照组——WGCNA ==============================
setwd("E:/R/my edgeR/13.wgcna/对照组/子模块/子模块/")
filenames <- list.files(pattern = "\\.csv$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.csv(file, header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/对照组/GO富集结果/4.WGCNA/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/对照组/KEGG富集结果/4.WGCNA/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}


#============================== 4.实验组——WGCNA=================================
setwd("E:/R/my edgeR/13.wgcna/实验组/子模块/子模块/")
filenames <- list.files(pattern = "\\.csv$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[1]
  genes <- read.csv(file,  header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/实验组/GO富集结果/4.WGCNA/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/实验组/KEGG富集结果/4.WGCNA/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}

#============================== 4.差异组——WGCNA=================================
setwd("E:/R/my edgeR/5.1聚类/差异组/双向聚类/cluster/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.table(file, header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组/GO富集结果/3.聚类集/2.双向聚类/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组/KEGG富集分析/3.聚类集/2.双向聚类/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}
#============================== 4.差异组2——WGCNA=================================
setwd("E:/R/my edgeR/13.wgcna/差异组2/子模块/子模块/")
filenames <- list.files(pattern = "\\.csv$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[1]
  genes <- read.csv(file,  header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/GO富集结果/4.WGCNA/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/KEGG富集结果/4.WGCNA/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}


#============================== 5.对照组——社区——all ==============================
setwd("E:/R/my edgeR/10.1社区划分/对照组/all/")
filenames <- list.files(pattern = "\\.csv$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.csv(file,skip = 2, header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/对照组/GO富集结果/5.社区/all/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/对照组/KEGG富集结果/5.社区/all/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}


#============================== 5.对照组——社区——deg ==============================
setwd("E:/R/my edgeR/10.1社区划分/对照组/deg/")
filenames <- list.files(pattern = "\\.csv$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.csv(file,skip = 2, header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/对照组/GO富集结果/5.社区/deg/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/对照组/KEGG富集结果/5.社区/deg/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}



#============================== 5.实验组——社区——all ==============================
setwd("E:/R/my edgeR/10.1社区划分/实验组/all/")
filenames <- list.files(pattern = "\\.csv$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.csv(file,skip = 2, header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/实验组/GO富集结果/5.社区/all/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/实验组/KEGG富集结果/5.社区/all/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}


#============================== 5.实验组——社区——deg ==============================
setwd("E:/R/my edgeR/10.1社区划分/实验组/deg/")
filenames <- list.files(pattern = "\\.csv$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.csv(file,skip = 2, header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/实验组/GO富集结果/5.社区/deg/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/实验组/KEGG富集结果/5.社区/deg/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}



#============================== 5.差异组——社区——all ==============================
setwd("E:/R/my edgeR/10.1社区划分/差异组/all/")
filenames <- list.files(pattern = "\\.csv$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.csv(file,skip = 2, header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组/GO富集结果/5.社区/all/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组/KEGG富集结果/5.社区/all/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}


#============================== 5.差异组——社区——deg ==============================
setwd("E:/R/my edgeR/10.1社区划分/差异组/deg/")
filenames <- list.files(pattern = "\\.csv$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.csv(file,skip = 2, header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组/GO富集结果/5.社区/deg/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组/KEGG富集结果/5.社区/deg/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}



#============================== 5.差异组2——社区——all ==============================
setwd("E:/R/my edgeR/10.1社区划分/差异组2/all/")
filenames <- list.files(pattern = "\\.csv$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.csv(file,skip = 2, header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/GO富集结果/5.社区/all/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/KEGG富集结果/5.社区/all/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}


#============================== 5.差异组2——社区——deg ==============================
setwd("E:/R/my edgeR/10.1社区划分/差异组2/deg/")
filenames <- list.files(pattern = "\\.csv$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.csv(file,skip = 2, header = FALSE)$V1
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/GO富集结果/5.社区/deg/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/KEGG富集结果/5.社区/deg/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}



#============================== 6.对照组——DNB ==============================
setwd("E:/R/my edgeR/20.1 网络标志物分析/control/analysis/")
filenames <- list.files(pattern = "^top_20_genes_.*\\.csv$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.csv(file,skip = 1, header = FALSE)$V2
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/对照组/GO富集结果/6.DNB/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/对照组/KEGG富集结果/6.DNB/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}



#============================== 6.实验组——DNB ==============================
setwd("E:/R/my edgeR/20.1 网络标志物分析/test/analysis/")
filenames <- list.files(pattern = "^top_20_genes_.*\\.csv$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.csv(file,skip = 1, header = FALSE)$V2
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/实验组/GO富集结果/6.DNB/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/实验组/KEGG富集结果/6.DNB/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}



#============================== 6.差异组——DNB ==============================
setwd("E:/R/my edgeR/20.1 网络标志物分析/diff_1/analysis/")
filenames <- list.files(pattern = "\\..csv$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.csv(file,skip = 1, header = FALSE)$V2
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组/GO富集结果/6.DNB/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组/KEGG富集结果/6.DNB/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}



#============================== 6.差异组2——DNB ==============================
setwd("E:/R/my edgeR/20.1 网络标志物分析/diff_2/analysis/")
filenames <- list.files(pattern = "^top_20_genes_.*\\.csv$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.csv(file,skip = 1, header = FALSE)$V2
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/GO富集结果/6.DNB/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/KEGG富集结果/6.DNB/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}



#============================== 7.对照组——RIF ==============================
setwd("E:/R/my edgeR/19.1转录因子/control/analysis/")
filenames <- list.files(pattern = "_both\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  # 🧪 检查文件是否为空（文件大小为 0）
  if (file.info(file)$size == 0) {
    message(sprintf("⛔ 文件为空，跳过：%s", file))
    next
  }
  #file <- filenames[5]
  genes <- read.table(file,header = FALSE)$V2
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/对照组/GO富集结果/7.RIF/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/对照组/KEGG富集结果/7.RIF/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}




#============================== 7.实验组——RIF ==============================
setwd("E:/R/my edgeR/19.1转录因子/test/analysis/")
filenames <- list.files(pattern = "_both\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  # 🧪 检查文件是否为空（文件大小为 0）
  if (file.info(file)$size == 0) {
    message(sprintf("⛔ 文件为空，跳过：%s", file))
    next
  }
  #file <- filenames[5]
  genes <- read.table(file,header = FALSE)$V2
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/实验组/GO富集结果/7.RIF/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/实验组/KEGG富集结果/7.RIF/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}




#============================== 7.差异组——RIF ==============================
setwd("E:/R/my edgeR/19.1转录因子/diff_1/analysis/")
filenames <- list.files(pattern = "_both\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  # 🧪 检查文件是否为空（文件大小为 0）
  if (file.info(file)$size == 0) {
    message(sprintf("⛔ 文件为空，跳过：%s", file))
    next
  }
  #file <- filenames[5]
  genes <- read.table(file,header = FALSE)$V2
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组/GO富集结果/7.RIF/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组/KEGG富集结果/7.RIF/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}




#============================== 7.差异组2——RIF ==============================
setwd("E:/R/my edgeR/19.1转录因子/diff_2/analysis/")
filenames <- list.files(pattern = "_both\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  # 🧪 检查文件是否为空（文件大小为 0）
  if (file.info(file)$size == 0) {
    message(sprintf("⛔ 文件为空，跳过：%s", file))
    next
  }
  #file <- filenames[5]
  genes <- read.table(file,header = FALSE)$V2
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/GO富集结果/7.RIF/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/KEGG富集结果/7.RIF/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}




#============================== 8.对照组——度分布——all ==============================
setwd("D:/动态网络分析/稳固网络/control/analysis/")
filenames <- list.files(pattern = "^mfuzz_genes_[0-9]+\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.table(file,header = TRUE)$x
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/对照组/GO富集结果/8.度分布/all/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/对照组/KEGG富集结果/8.度分布/all/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}





#============================== 8.对照组——度分布——deg ==============================
setwd("D:/动态网络分析/稳固网络/control_deg//analysis/")
filenames <- list.files(pattern = "^mfuzz_genes_[0-9]+\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.table(file,header = TRUE)$x
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/对照组/GO富集结果/8.度分布/deg/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/对照组/KEGG富集结果/8.度分布/deg/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}





#============================== 8.实验组——度分布——all ==============================
setwd("D:/动态网络分析/稳固网络/test/analysis/")
filenames <- list.files(pattern = "^mfuzz_genes_[0-9]+\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.table(file,header = TRUE)$x
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/实验组/GO富集结果/8.度分布/all/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/实验组/KEGG富集结果/8.度分布/all/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}





#============================== 8.实验组——度分布——deg ==============================
setwd("D:/动态网络分析/稳固网络/test_deg//analysis/")
filenames <- list.files(pattern = "^mfuzz_genes_[0-9]+\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.table(file,header = TRUE)$x
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/实验组/GO富集结果/8.度分布/deg/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/实验组/KEGG富集结果/8.度分布/deg/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}





#============================== 8.差异组——度分布——all ==============================
setwd("D:/动态网络分析/稳固网络/diff_1/analysis/")
filenames <- list.files(pattern = "^mfuzz_genes_[0-9]+\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.table(file,header = TRUE)$x
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组/GO富集结果/8.度分布/all/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组/KEGG富集结果/8.度分布/all/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}





#============================== 8.差异组——度分布——deg ==============================
setwd("D:/动态网络分析/稳固网络/diff_1_deg//analysis/")
filenames <- list.files(pattern = "^mfuzz_genes_[0-9]+\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.table(file,header = TRUE)$x
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组/GO富集结果/8.度分布/deg/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组/KEGG富集结果/8.度分布/deg/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}






#============================== 8.差异组2——度分布——all ==============================
setwd("D:/动态网络分析/稳固网络/diff_2/analysis/")
filenames <- list.files(pattern = "^mfuzz_genes_[0-9]+\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.table(file,header = TRUE)$x
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/GO富集结果/8.度分布/all/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/KEGG富集结果/8.度分布/all/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}





#============================== 8.差异组2——度分布——deg ==============================
setwd("D:/动态网络分析/稳固网络/diff_2_deg//analysis/")
filenames <- list.files(pattern = "^mfuzz_genes_[0-9]+\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.table(file,header = TRUE)$x
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/GO富集结果/8.度分布/deg/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/KEGG富集结果/8.度分布/deg/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}






#============================== 9.对照组——特殊基因——all ==============================
setwd("D:/动态网络分析/稳固网络/control/")
file <- list.files(pattern = "seldom_appearing_genes.csv", full.names = TRUE)

  name <- tools::file_path_sans_ext(basename(file))
  genes <- read.csv(file,header = TRUE)$Gene
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/对照组/GO富集结果/9.特殊基因/all/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/对照组/KEGG富集结果/9.特殊基因/all/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }






#============================== 9.对照组——特殊基因——deg ==============================
setwd("D:/动态网络分析/稳固网络/control_deg/")
file <- list.files(pattern = "seldom_appearing_genes.csv", full.names = TRUE)

  name <- tools::file_path_sans_ext(basename(file))
  genes <- read.table(file,header = TRUE)$Gene
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/对照组/GO富集结果/9.特殊基因/deg/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/对照组/KEGG富集结果/9.特殊基因/deg/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }






#============================== 9.实验组——特殊基因——all ==============================
setwd("D:/动态网络分析/稳固网络/test/")
file <- list.files(pattern = "seldom_appearing_genes.csv", full.names = TRUE)

name <- tools::file_path_sans_ext(basename(file))
genes <- read.csv(file,header = TRUE)$Gene
genes <- as.character(genes)

# 设置输出路径
go_dir <- "E:/R/my edgeR/7.1富集分析/实验组/GO富集结果/9.特殊基因/all/"
kegg_dir <- "E:/R/my edgeR/7.1富集分析/实验组/KEGG富集结果/9.特殊基因/all/"

dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)

go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))

# 执行富集分析
go_results <- GO(name, genes, go_out)
kegg_results <- KEGG(name, genes, kegg_out)

# 绘制 GO 图
if (!is.null(go_results) && !is.null(go_results$significant)) {
go_sig <- go_results$significant
go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
go_sig <- arrange(go_sig, desc(GeneRatio_num))

p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
  geom_point(aes(size = Count, color = -log10(qvalue))) +
  scale_color_gradient(low = "blue", high = "red") +
  labs(
    color = "-log10(FDR)",
    size = "Gene Count",
    x = "GeneRatio",
    y = "GO Term",
    title = paste0("GO Enrichment Analysis: ", name)
  ) +
  theme_bw() +
  theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))

ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
}

# 绘制 KEGG 图
if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
kegg_sig <- kegg_results$significant
kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))

p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
  geom_point(aes(size = Count, color = -log10(qvalue))) +
  scale_color_gradient(low = "blue", high = "red") +
  labs(
    color = "-log10(FDR)",
    size = "Gene Count",
    x = "GeneRatio",
    y = "KEGG Pathway",
    title = paste0("KEGG Enrichment Analysis: ", name)
  ) +
  theme_bw() +
  theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))

ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
}






#============================== 9.实验组——特殊基因——deg ==============================
setwd("D:/动态网络分析/稳固网络/test_deg/")
file <- list.files(pattern = "seldom_appearing_genes.csv", full.names = TRUE)

name <- tools::file_path_sans_ext(basename(file))
genes <- read.table(file,header = TRUE)$Gene
genes <- as.character(genes)

# 设置输出路径
go_dir <- "E:/R/my edgeR/7.1富集分析/实验组/GO富集结果/9.特殊基因/deg/"
kegg_dir <- "E:/R/my edgeR/7.1富集分析/实验组/KEGG富集结果/9.特殊基因/deg/"

dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)

go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))

# 执行富集分析
go_results <- GO(name, genes, go_out)
kegg_results <- KEGG(name, genes, kegg_out)

# 绘制 GO 图
if (!is.null(go_results) && !is.null(go_results$significant)) {
go_sig <- go_results$significant
go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
go_sig <- arrange(go_sig, desc(GeneRatio_num))

p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
  geom_point(aes(size = Count, color = -log10(qvalue))) +
  scale_color_gradient(low = "blue", high = "red") +
  labs(
    color = "-log10(FDR)",
    size = "Gene Count",
    x = "GeneRatio",
    y = "GO Term",
    title = paste0("GO Enrichment Analysis: ", name)
  ) +
  theme_bw() +
  theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))

ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
}

# 绘制 KEGG 图
if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
kegg_sig <- kegg_results$significant
kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))

p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
  geom_point(aes(size = Count, color = -log10(qvalue))) +
  scale_color_gradient(low = "blue", high = "red") +
  labs(
    color = "-log10(FDR)",
    size = "Gene Count",
    x = "GeneRatio",
    y = "KEGG Pathway",
    title = paste0("KEGG Enrichment Analysis: ", name)
  ) +
  theme_bw() +
  theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))

ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
}


  
  
  
  
#============================== 9.差异组——特殊基因——all ==============================
setwd("D:/动态网络分析/稳固网络/diff_1/")
file <- list.files(pattern = "seldom_appearing_genes.csv", full.names = TRUE)

name <- tools::file_path_sans_ext(basename(file))
genes <- read.csv(file,header = TRUE)$Gene
genes <- as.character(genes)

# 设置输出路径
go_dir <- "E:/R/my edgeR/7.1富集分析/差异组/GO富集结果/9.特殊基因/all/"
kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组/KEGG富集结果/9.特殊基因/all/"

dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)

go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))

# 执行富集分析
go_results <- GO(name, genes, go_out)
kegg_results <- KEGG(name, genes, kegg_out)

# 绘制 GO 图
if (!is.null(go_results) && !is.null(go_results$significant)) {
  go_sig <- go_results$significant
  go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
  go_sig <- arrange(go_sig, desc(GeneRatio_num))
  
  p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
    geom_point(aes(size = Count, color = -log10(qvalue))) +
    scale_color_gradient(low = "blue", high = "red") +
    labs(
      color = "-log10(FDR)",
      size = "Gene Count",
      x = "GeneRatio",
      y = "GO Term",
      title = paste0("GO Enrichment Analysis: ", name)
    ) +
    theme_bw() +
    theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
  
  ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
  write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
  write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
}

# 绘制 KEGG 图
if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
  kegg_sig <- kegg_results$significant
  kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
  kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
  
  p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
    geom_point(aes(size = Count, color = -log10(qvalue))) +
    scale_color_gradient(low = "blue", high = "red") +
    labs(
      color = "-log10(FDR)",
      size = "Gene Count",
      x = "GeneRatio",
      y = "KEGG Pathway",
      title = paste0("KEGG Enrichment Analysis: ", name)
    ) +
    theme_bw() +
    theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
  
  ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
  write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
  write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
}






#============================== 9.差异组——特殊基因——deg ==============================
setwd("D:/动态网络分析/稳固网络/diff_1_deg/")
file <- list.files(pattern = "seldom_appearing_genes.csv", full.names = TRUE)

name <- tools::file_path_sans_ext(basename(file))
genes <- read.table(file,header = TRUE)$Gene
genes <- as.character(genes)

# 设置输出路径
go_dir <- "E:/R/my edgeR/7.1富集分析/差异组/GO富集结果/9.特殊基因/deg/"
kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组/KEGG富集结果/9.特殊基因/deg/"

dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)

go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))

# 执行富集分析
go_results <- GO(name, genes, go_out)
kegg_results <- KEGG(name, genes, kegg_out)

# 绘制 GO 图
if (!is.null(go_results) && !is.null(go_results$significant)) {
  go_sig <- go_results$significant
  go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
  go_sig <- arrange(go_sig, desc(GeneRatio_num))
  
  p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
    geom_point(aes(size = Count, color = -log10(qvalue))) +
    scale_color_gradient(low = "blue", high = "red") +
    labs(
      color = "-log10(FDR)",
      size = "Gene Count",
      x = "GeneRatio",
      y = "GO Term",
      title = paste0("GO Enrichment Analysis: ", name)
    ) +
    theme_bw() +
    theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
  
  ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
  write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
  write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
}

# 绘制 KEGG 图
if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
  kegg_sig <- kegg_results$significant
  kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
  kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
  
  p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
    geom_point(aes(size = Count, color = -log10(qvalue))) +
    scale_color_gradient(low = "blue", high = "red") +
    labs(
      color = "-log10(FDR)",
      size = "Gene Count",
      x = "GeneRatio",
      y = "KEGG Pathway",
      title = paste0("KEGG Enrichment Analysis: ", name)
    ) +
    theme_bw() +
    theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
  
  ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
  write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
  write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
}






#============================== 9.差异组2——特殊基因——all ==============================
setwd("D:/动态网络分析/稳固网络/diff_2/")
file <- list.files(pattern = "seldom_appearing_genes.csv", full.names = TRUE)

name <- tools::file_path_sans_ext(basename(file))
genes <- read.csv(file,header = TRUE)$Gene
genes <- as.character(genes)

# 设置输出路径
go_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/GO富集结果/9.特殊基因/all/"
kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/KEGG富集结果/9.特殊基因/all/"

dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)

go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))

# 执行富集分析
go_results <- GO(name, genes, go_out)
kegg_results <- KEGG(name, genes, kegg_out)

# 绘制 GO 图
if (!is.null(go_results) && !is.null(go_results$significant)) {
  go_sig <- go_results$significant
  go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
  go_sig <- arrange(go_sig, desc(GeneRatio_num))
  
  p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
    geom_point(aes(size = Count, color = -log10(qvalue))) +
    scale_color_gradient(low = "blue", high = "red") +
    labs(
      color = "-log10(FDR)",
      size = "Gene Count",
      x = "GeneRatio",
      y = "GO Term",
      title = paste0("GO Enrichment Analysis: ", name)
    ) +
    theme_bw() +
    theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
  
  ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
  write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
  write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
}

# 绘制 KEGG 图
if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
  kegg_sig <- kegg_results$significant
  kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
  kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
  
  p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
    geom_point(aes(size = Count, color = -log10(qvalue))) +
    scale_color_gradient(low = "blue", high = "red") +
    labs(
      color = "-log10(FDR)",
      size = "Gene Count",
      x = "GeneRatio",
      y = "KEGG Pathway",
      title = paste0("KEGG Enrichment Analysis: ", name)
    ) +
    theme_bw() +
    theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
  
  ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
  write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
  write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
}






#============================== 9.差异组2——特殊基因——deg ==============================
setwd("D:/动态网络分析/稳固网络/diff_2_deg/")
file <- list.files(pattern = "seldom_appearing_genes.csv", full.names = TRUE)

name <- tools::file_path_sans_ext(basename(file))
genes <- read.table(file,header = TRUE)$Gene
genes <- as.character(genes)

# 设置输出路径
go_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/GO富集结果/9.特殊基因/deg/"
kegg_dir <- "E:/R/my edgeR/7.1富集分析/差异组2/KEGG富集结果/9.特殊基因/deg/"

dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)

go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))

# 执行富集分析
go_results <- GO(name, genes, go_out)
kegg_results <- KEGG(name, genes, kegg_out)

# 绘制 GO 图
if (!is.null(go_results) && !is.null(go_results$significant)) {
  go_sig <- go_results$significant
  go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
  go_sig <- arrange(go_sig, desc(GeneRatio_num))
  
  p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
    geom_point(aes(size = Count, color = -log10(qvalue))) +
    scale_color_gradient(low = "blue", high = "red") +
    labs(
      color = "-log10(FDR)",
      size = "Gene Count",
      x = "GeneRatio",
      y = "GO Term",
      title = paste0("GO Enrichment Analysis: ", name)
    ) +
    theme_bw() +
    theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
  
  ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
  write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
  write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
}

# 绘制 KEGG 图
if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
  kegg_sig <- kegg_results$significant
  kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
  kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
  
  p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
    geom_point(aes(size = Count, color = -log10(qvalue))) +
    scale_color_gradient(low = "blue", high = "red") +
    labs(
      color = "-log10(FDR)",
      size = "Gene Count",
      x = "GeneRatio",
      y = "KEGG Pathway",
      title = paste0("KEGG Enrichment Analysis: ", name)
    ) +
    theme_bw() +
    theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
  
  ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
  write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
  write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
}






#============================== 10.对照组——稳固网络——all ==============================
setwd("D:/动态网络分析/稳固网络/control/analysis/")
filenames <- list.files(pattern = "^mfuzz_genes_[0-9]+\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.table(file,header = TRUE)$x
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/对照组/GO富集结果/8.度分布/all/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/对照组/KEGG富集结果/8.度分布/all/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}



  
  
#============================== 11.string==============================
setwd("E:/R/my edgeR/17.1string网络/连接组件/")
filenames <- list.files(pattern = "\\.txt$", full.names = TRUE)

for (file in filenames) {
  name <- tools::file_path_sans_ext(basename(file))
  #file <- filenames[5]
  genes <- read.table(file,header = FALSE)
  genes <- unique(c(as.character(genes$V1), as.character(genes$V2)))
  genes <- as.character(genes)
  
  # 设置输出路径
  go_dir <- "E:/R/my edgeR/7.1富集分析/string/go/"
  kegg_dir <- "E:/R/my edgeR/7.1富集分析/string/kegg/"
  
  dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)
  
  go_out <- file.path(go_dir, paste0(name, "_GO_anno"))
  kegg_out <- file.path(kegg_dir, paste0(name, "_KEGG_anno"))
  
  # 执行富集分析
  go_results <- GO(name, genes, go_out)
  kegg_results <- KEGG(name, genes, kegg_out)
  
  # 绘制 GO 图
  if (!is.null(go_results) && !is.null(go_results$significant)) {
    go_sig <- go_results$significant
    go_sig$GeneRatio_num <- sapply(strsplit(as.character(go_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    go_sig <- arrange(go_sig, desc(GeneRatio_num))
    
    p_go <- ggplot(go_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "GO Term",
        title = paste0("GO Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(go_dir, paste0(name, "_GO_anno.pdf")), plot = p_go, width = 20, height = 10, units = "in")
    write.xlsx(go_sig, file = file.path(go_dir, paste0(name, "_sig_GO_anno.xlsx")), rowNames = FALSE)
    write.xlsx(go_results$all, file = file.path(go_dir, paste0(name, "_all_GO_anno.xlsx")), rowNames = FALSE)
  }
  
  # 绘制 KEGG 图
  if (!is.null(kegg_results) && !is.null(kegg_results$significant)) {
    kegg_sig <- kegg_results$significant
    kegg_sig$GeneRatio_num <- sapply(strsplit(as.character(kegg_sig$GeneRatio), "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    kegg_sig <- arrange(kegg_sig, desc(GeneRatio_num))
    
    p_kegg <- ggplot(kegg_sig, aes(y = reorder(Description, GeneRatio_num), x = GeneRatio_num)) +
      geom_point(aes(size = Count, color = -log10(qvalue))) +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        color = "-log10(FDR)",
        size = "Gene Count",
        x = "GeneRatio",
        y = "KEGG Pathway",
        title = paste0("KEGG Enrichment Analysis: ", name)
      ) +
      theme_bw() +
      theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12))
    
    ggsave(file.path(kegg_dir, paste0(name, "_KEGG_anno.pdf")), plot = p_kegg, width = 20, height = 10, units = "in")
    write.xlsx(kegg_sig, file = file.path(kegg_dir, paste0(name, "_sig_KEGG_anno.xlsx")), rowNames = FALSE)
    write.xlsx(kegg_results$all, file = file.path(kegg_dir, paste0(name, "_all_KEGG_anno.xlsx")), rowNames = FALSE)
  }
}






