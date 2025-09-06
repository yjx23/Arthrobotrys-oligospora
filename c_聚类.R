setwd("E:/R/my edgeR/5.1聚类/对照组/")
library(biclust)
library(data.table)
library(pheatmap)
library(writexl)
suppressMessages(library(data.table))
suppressMessages(library(biclust))
suppressMessages(library(pheatmap))
options(warn = -1)
#==============================================双向聚类=====================================
# 参数处理
arg <- commandArgs(T)
file_path <- arg[1]
setwd("E:/R/my edgeR/5.1聚类/对照组/")

# 数据加载
data <- as.data.frame(fread("E:/R/my edgeR/1.基因表达量计算/data/对照组_fpkm.txt"))
rownames(data) <- data$V1
data <- data[,-1]
data <- as.matrix(data)

# 双向聚类分析
res <- biclust(data, method=BCCC(), number=15)  # 设置期望的最大聚类数

# 保存结果
writeBiclusterResults("./双向聚类/results.txt", res, 
                      "CC with delta 1.5", 
                      dimnames(data)[[1]], dimnames(data)[[2]])

# 创建输出目录
dir.create("./双向聚类/cluster/", showWarnings=FALSE, recursive=TRUE)
dir.create("./双向聚类/parallel/", showWarnings=FALSE, recursive=TRUE)

# 聚类可视化
for(i in 1:min(30, res@Number)) {  # 不超过实际聚类数量
  tryCatch({
    # 获取当前聚类
    b <- biclust::bicluster(data, res, i)
    x2 <- b[[1]]
    
    # 保存基因列表
    write.table(rownames(x2), 
                file=paste0("./双向聚类/cluster/genes_",i,".txt"),
                quote=FALSE, row.names=FALSE, col.names=FALSE)
    
    # 热图
    pheatmap(x2, cluster_rows=FALSE, cluster_cols=FALSE, show_rownames=FALSE,
             filename=paste0("./双向聚类/cluster/cluster_",i,".pdf"))
    
    # 平行坐标图
    pdf(file=paste0("./双向聚类/parallel/parallel_",i,".pdf"), 
        width=7, height=5)
    parallelCoordinates(x=data, bicResult=res, number=i, plotcol=FALSE)
    dev.off()
    
  }, error=function(e) {
    message(paste("Error processing cluster", i, ":", e$message))
  })
}

# 添加聚类统计信息
cluster_stats <- data.frame(
  Cluster=1:res@Number,
  Genes=colSums(res@RowxNumber),
  Samples=rowSums(res@NumberxCol)
)
write.csv(cluster_stats, "./双向聚类/cluster_stats.csv")

message(paste("Analysis completed. Found", res@Number, "biclusters."))


#================================================模糊聚类=======================================
library(Biobase)
data <- new('ExpressionSet',exprs = data)
library(Mfuzz)
data <- filter.std(data,min.std=0)
data <- standardise(data)

n <- 16
m <- mestimate(data)
set.seed(2023)
cl <- mfuzz(data,c=n,m=m)
pdf(file = "E:/R/my edgeR/5.1聚类/对照组/模糊聚类/mfuzz.pdf")
mfuzz.plot(
  data,
  cl,
  mfrow=c(4,4),
  new.window = F)
dev.off()

gene_cluster <- cbind(cl$cluster, cl$membership)
colnames(gene_cluster)[1] <- 'cluster'
write.table(gene_cluster, 'E:/R/my edgeR/5.1聚类/对照组/模糊聚类/cluster_mfuzz.txt', sep = '\t', col.names = NA, quote = FALSE)
write.table(cl$size, 'E:/R/my edgeR/5.1聚类/对照组/模糊聚类/gene_num.txt', sep = '\t', col.names = NA, quote = FALSE)


cl$size

cl.thres <- acore(data,cl,min.acore=0.8) 
unlist(lapply(cl.thres, nrow))
sum(unlist(lapply(cl.thres, nrow)))
result <- sapply(cl.thres, function(x) x[1])
df_a <- data.frame(Column1 = NA, Column2 = NA)

for (i in 1:length(result)) {
  df <- data.frame(Column1 = result[[i]], Column2 = i)
  df_a <- rbind(df_a,df)
}
df_a <- df_a[-1,]
write.table(df_a,file = 'E:/R/my edgeR/5.1聚类/对照组/模糊聚类/gene.txt',quote = F,row.names = F)

# 循环遍历每一个cluster并保存其高membership基因
for (i in seq_along(cl.thres)) {
  # 获取当前cluster中membership >= min_mem_threshold的基因
  high_membership_genes <- rownames(cl.thres[[i]])
  
  if(length(high_membership_genes) > 0) { # 只有在存在满足条件的基因时才进行保存
    output_file <- paste0('E:/R/my edgeR/5.1聚类/对照组/模糊聚类/mfuzz_genes_', i, '.txt')
    
    # 将基因名写入文件
    write.table(high_membership_genes, file = output_file, sep = "\t", quote = FALSE, col.names = NA)
  }
}

table(df_a$Column2)
sum(table(df_a$Column2))
