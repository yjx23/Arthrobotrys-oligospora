library(data.table)
setwd("E:/R/my edgeR/13.wgcna/对照组/")

gene_no_cut <- fread('E:/R/my edgeR/3.1差异分析/对照组/分析/all_gene.txt')
colnames(gene_no_cut) <- c('x')
data <- as.data.frame(fread('E:/R/my edgeR/1.基因表达量计算/data/对照组_fpkm.txt'))
data <- data[which(data$V1 %in% gene_no_cut$x), ]
rownames(data) <- data[, 1]
data <- data[, -1]

#数据预处理
library(WGCNA)
datExpr <- log2(data + 1) # 取log，减小数据动态范围，更接近正态分布
datExpr <- as.data.frame(t(datExpr)) # 转置


####质量控制
# 加载必要的库
library(matrixStats)  # 用于计算行/列统计

# 将 datExpr 转换为矩阵
if (!is.matrix(datExpr)) {
  datExpr <- as.matrix(datExpr)
}
# 运行 goodSamplesGenes 函数
gsg <- goodSamplesGenes(datExpr, verbose = 3)
# 检查 gsg$allOK
if (!gsg$allOK) {
  cat("gsg$allOK is FALSE. Diagnosing the issue...\n")
  
  # 获取被排除的基因列表
  excluded_genes <- gsg$excludedGenes
  if (length(excluded_genes) > 0) {
    cat("Excluded genes:\n")
    print(excluded_genes)
  } else {
    cat("No genes were excluded.\n")
  }
  
  # 检查所有基因的方差
  gene_variances <- colVars(datExpr, na.rm = TRUE)
  zero_variance_genes <- names(gene_variances[gene_variances == 0])
  if (length(zero_variance_genes) > 0) {
    cat("Genes with zero variance:\n")
    print(zero_variance_genes)
  } else {
    cat("No genes with zero variance.\n")
  }
  
  # 检查所有基因的缺失值
  gene_missing_values <- colSums(is.na(datExpr))
  high_missing_genes <- names(gene_missing_values[gene_missing_values > 0])
  if (length(high_missing_genes) > 0) {
    cat("Genes with missing values:\n")
    print(high_missing_genes)
  } else {
    cat("No genes with missing values.\n")
  }
  
  # 检查所有样本的缺失值
  sample_missing_values <- rowSums(is.na(datExpr))
  high_missing_samples <- names(sample_missing_values[sample_missing_values > 0])
  if (length(high_missing_samples) > 0) {
    cat("Samples with missing values:\n")
    print(high_missing_samples)
  } else {
    cat("No samples with missing values.\n")
  }
} else {
  cat("gsg$allOK is TRUE. No issues detected.\n")
}



####过滤数据，在平均FPKM值大于这个阈值的样本或基因会被保留。
meanFPKM= 1  ####--过滤标准，可以修改 
n=nrow(datExpr) 
# 计算每列的平均值
column_means <- apply(datExpr, 2, mean)
# 动态扩展数据框并添加平均值行
datExpr <- rbind(datExpr, column_means)
#进一步过滤数据
filtered_datExpr <- datExpr[, datExpr[n + 1, ] > meanFPKM]
# 转置数据框
filtered_fpkm <- t(filtered_datExpr)
# 转换为数据框并命名
filtered_fpkm <- data.frame(rownames(filtered_fpkm), filtered_fpkm)
names(filtered_fpkm)[1] <- "sample"
write.table(filtered_fpkm, file="meanfpkm_1.txt", 
            row.names=F, col.names=T,quote=FALSE,sep="\t")




# 获取数据框的行数
n <- nrow(filtered_datExpr)
# 删除最后两行
filtered_datExpr <- filtered_datExpr[-c(n), ]



####样本聚类树
sampleTree = hclust(dist(filtered_datExpr), method = "average")
sizeGrWindow(12, 9)
par(cex = 0.6)
par(mar = c(0, 4, 2, 0))
pdf(file = "E:/R/my edgeR/13.wgcna/对照组/样本聚类树状图.pdf", width = 20, height = 12)
plot(sampleTree, main = "Sample clustering to detect outliers", sub = "", xlab = "", cex.lab = 1.5, cex.axis = 1.5, cex.main = 2)
dev.off()



####样本层次聚类树状图热图
allTraits <- matrix(0, nrow = 16, ncol = 16)
rownames(allTraits) <- rownames(filtered_datExpr)
colnames(allTraits) <- c("N_c0", "N_c1",
                         "N_c2","N_c4",
                         "N_c6","N_c8",
                         "N_c10","N_c12",
                         "N_c14","N_c16",
                         "N_c18","N_c20",
                         "N_c22","N_c24",
                         "N_c26","N_c28")#设置列名
allTraits <- as.data.frame(allTraits)
allTraits$name <- rownames(allTraits)

# 遍历每一行，根据样本名和特征名列名的关系填充特征值
allTraits <- as.data.frame(t(apply(allTraits, 1, function(x) {
  row_name <- x[17] 
  col_name <- substr(names(x)[-17], 3, nchar(names(x)[-17]))
  x[col_name == row_name] <- 1 
  return(x)
}))) 

allTraits$name <- rownames(allTraits)
# 获取datExpr中的样本名
femaleSamples <- rownames(filtered_datExpr)
traitRows <- match(femaleSamples, allTraits$name)
datTraits <- allTraits[traitRows, 1:ncol(allTraits)-1]
datTraits <- as.data.frame(lapply(datTraits, as.numeric))
traitColors = numbers2colors(datTraits);#函数numbers2colors，，将datTraits中的数值转换为颜色表示
pdf(file="E:/R/my edgeR/13.wgcna/对照组/样本层次聚类树状图以及样本对应的特征热图.pdf",width=20,height=12) 
plotDendroAndColors(sampleTree, traitColors,
                    groupLabels =names(datTraits),
                    main ="Sample dendrogramand trait heatmap")
dev.off()





###### 绘制软阈值曲线图
# 可能的软阈值（即幂指数）
powers = c(c(1:20), seq(from = 22, to=30, by=2))
# 使用 pickSoftThreshold 函数选择最佳软阈值
sft = pickSoftThreshold(filtered_datExpr, powerVector = powers, verbose = 5)
library(openxlsx)
# 将 fitIndices 数据转换为数据框
fit_indices_df <- data.frame(
  Power = sft$fitIndices[,1],
  SFT.R.sq = -sign(sft$fitIndices[,3]) * sft$fitIndices[,2],
  slope = sft$fitIndices[,3],
  truncated.R.sq = sft$fitIndices[,4],
  mean.k. = sft$fitIndices[,5],
  median.k. = sft$fitIndices[,6],
  max.k. = sft$fitIndices[,7]
)

# 保存为 Excel 文件
write.xlsx(fit_indices_df, file = "软阈值测试.xlsx")
# 设置绘图区域为 1 行 2 列
par(mfrow = c(1,2))
# 设置文本标签的大小
cex1 = 0.9
# 创建 PDF 文件并绘制图表
pdf(file="拟合指标图表.pdf", width=20, height=12)
# 绘制尺度自由拓扑模型拟合指标图表
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2], type="b",
     xlab="Soft Threshold (power)", ylab="Scale Free Topology Model Fit, signed R^2",
     main = "Scale independence")
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers, cex=cex1, col="red")
# 绘制参考线
abline(h=0.9, col="red")

# 绘制平均连接度图表
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)", ylab="Mean Connectivity", type="b",
     main = "Mean connectivity")
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1, col="red")

# 关闭 PDF 设备
dev.off()





softPower <- 12
# 构建基因共表达网络模块
net = blockwiseModules(#函数blockwiseModules，，构建基因共表达网络模块
  filtered_datExpr,
  power = softPower,
  maxBlockSize = 6000,
  TOMType = "unsigned", minModuleSize = 30,
  reassignThreshold = 0, mergeCutHeight = 0.25,
  numericLabels = TRUE, pamRespectsDendro = FALSE,
  saveTOMs = F, 
  verbose = 3
)

# 可视化模块
sizeGrWindow(12, 9)
# 将标签转换为颜色
moduleColors <- labels2colors(net$colors)
table(moduleColors)
# 绘制树状图和模块颜色图
pdf(file="树状图和模块颜色图.pdf",width=20,height=12)
plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
                    "Modulecolors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
dev.off()
table(net$colors)
# 保存 net$colors 为 Excel 文件
write.xlsx(data.frame(Gene = names(net$colors), ModuleLabel = net$colors), 
           file = "soft12_module11_labels.xlsx")





#####模块间相关性，并进行模块合并（基于模块特征向量（Module Eigengenes, MEs）之间的相似性）
MEList <- moduleEigengenes(filtered_datExpr, colors = moduleColors)#计算每个模块的特征向量（module eigengenes）。特征向量是每个模块中所有基因表达谱的主成分，代表了模块的主要表达趋势。
MEs <- MEList$eigengenes  # 作为每个模块的基因表达趋势的展示
MEDiss <- 1 - cor(MEs) # 计算模块间的距离
#构建模块特征向量的层次聚类树
METree <- hclust(as.dist(MEDiss), method = "average")
#as.dist 函数：将距离矩阵转换为距离对象。hclust 函数：进行层次聚类分析。method = "average"：使用平均链接法进行聚类。
#定义模块合并的阈值
MEDissThres <- 0.32
#绘原始模块的聚类关系制模块特征向量的聚类树
pdf(file = "原始模块的聚类关系_模块_特征向量_的聚类树.pdf", width = 20, height = 12)
plot(METree,
     main = "Clustering of module eigengenes",
     xlab = "", sub = "")
abline(h = MEDissThres, col = "red")
dev.off()
#合并相似模块
merge <- mergeCloseModules(filtered_datExpr, moduleColors, cutHeight = MEDissThres, verbose = 3)
mergedColors <- merge$colors
mergedMEList <- moduleEigengenes(filtered_datExpr, colors = mergedColors)  
mergedMEs <- mergedMEList$eigengenes  
# 计算合并后模块间的距离  
mergedMEDiss <- 1 - cor(mergedMEs)  

# 构建合并后模块特征向量的层次聚类树  
mergedMETree <- hclust(as.dist(mergedMEDiss), method = "average")  

# 绘制合并后的模块聚类关系（模块特征向量的聚类树）  
pdf(file = "合并后的模块聚类关系_模块_特征向量的聚类树.pdf", width = 20, height = 12)  
plot(mergedMETree,  
     main = "Clustering of module eigengenes (after merging)",  
     xlab = "", sub = "")  
abline(h = MEDissThres, col = "red")  # 注意：这里的阈值线可能不再具有实际意义，因为它是基于原始模块距离计算的  
dev.off() 
moduleDissimilarityBefore <- 1 - cor(MEs, use = "pairwise.complete.obs")
moduleDissimilarityAfter <- 1 - cor(mergedMEs, use = "pairwise.complete.obs")
library(pheatmap)
# 绘制模块间的距离热图
pdf(file = "模块间距离热图_合并前.pdf", width = 10, height = 8)
pheatmap(moduleDissimilarityBefore, color = colorRampPalette(c("white", "blue"))(50),
         main = "Module Dissimilarity Heatmap (Before Merging)")
dev.off()

pdf(file = "模块间距离热图_合并后.pdf", width = 10, height = 8)
pheatmap(moduleDissimilarityAfter, color = colorRampPalette(c("white", "blue"))(50),
         main = "Module Dissimilarity Heatmap (After Merging)")
dev.off()
#统计每个模块的基因数量
table(mergedColors)
#检查 net$dendrograms 的结构
str(net$dendrograms)
print(net$dendrograms)
# 提取 hclust 对象
dendrogram <- net$dendrograms[[1]]  
library(WGCNA)
# 检查 dendrogram 是否为 hclust 对象
if (inherits(dendrogram, "hclust")) {
  cat("dendrogram 是一个 hclust 对象。\n")
} else {
  cat("dendrogram 不是一个 hclust 对象。\n")
  stop("请确保 dendrogram 是一个 hclust 对象。")
}

#原始动态树切割算法划分的基因模块与经过一定阈值合并后的模块差异
#它会生成一个包含基因聚类树和模块颜色条的图形，以便直观地比较两种模块划分方法的结果。
# 绘制树状图和颜色条
pdf(file = "比较基因聚类树状图.pdf", width = 16, height = 12)
plotDendroAndColors(dendrogram, cbind(moduleColors, mergedColors),
                    c("Dynamic Tree Cut", "Merged dynamic"),
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
dev.off()
# 输出模块基因
# 获取模块颜色
color1 <- as.character(mergedColors)
# 计算基因与模块特征向量的相关性
datKME <- signedKME(filtered_datExpr, mergedMEs)
# 转换基因表达数据
dataExpr1 <- as.data.frame(t(filtered_datExpr))
# 获取基因名称
datSummary <- rownames(dataExpr1)
# 创建输出数据框
datout <- data.frame(GeneName = datSummary, ModuleColor = color1, datKME)
# 写入CSV文件
write.csv(datout, "module_gene.csv", row.names = FALSE, quote = FALSE)






#带标签的热力图
allTraits <- as.data.frame(fread("E:/R/my edgeR/13.wgcna/对照组/alltraits.txt"))
rownames(allTraits) <- allTraits[,1]
allTraits <- allTraits[,-1]
femaleSamples =rownames(filtered_datExpr)
traitRows = match(femaleSamples, rownames(allTraits))
datTraits = allTraits[traitRows, 1:ncol(allTraits)]
datTraits1 <- datTraits
datTraits <- as.data.frame(lapply(datTraits, as.numeric))

# 使用合并后的模块颜色
nGenes <- ncol(filtered_datExpr)
nSamples <- nrow(filtered_datExpr)
# 计算模块特异性表达模式（Module Eigengenes，MEs）
MEs0 <- moduleEigengenes(filtered_datExpr, mergedColors)$eigengenes  # 计算每个模块的特征向量
MEs <- orderMEs(MEs0)  # 对特征向量进行排序
# 计算模块特征向量与表型变量的相关系数矩阵
moduleTraitCor <- cor(MEs, datTraits, use = "p")
# 计算相关系数的双尾学生t检验p值
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples)
# 设置图形窗口大小
sizeGrWindow(10, 6)
# 创建包含相关系数和p值的文本矩阵
textMatrix <- paste(signif(moduleTraitCor, 2), "\n(",
                    signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) <- dim(moduleTraitCor)

# 创建 PDF 文件并绘制热力图
pdf(file="module_lable_热图.pdf", width=18, height=12)
par(mar = c(6, 10, 3, 3))
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = names(datTraits),
               yLabels = names(MEs),
               ySymbols = names(MEs),
               colorLabels = FALSE,
               colors = blueWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.5,
               zlim = c(-1, 1),
               main = paste("Module-lable relationships"))
dev.off()





#####计算加权邻接矩阵和TOM矩阵
# 计算加权邻接矩阵
adjacency <- adjacency(filtered_datExpr, power = softPower)
# 计算拓扑Overlap矩阵
TOM <- TOMsimilarity(adjacency)
#TOM不仅考虑了两个基因之间的直接相似性，还考虑了它们共享的邻居基因的数量和相似度，因此能够更好地反映基因在网络中的全局相互作用。
# 重命名TOM矩阵的行名和列名，使其与预处理后的基因表达数据的基因名称一致
rownames(TOM) <- colnames(filtered_datExpr)
colnames(TOM) <- colnames(filtered_datExpr)
# 将TOM矩阵写入CSV文件
fwrite(TOM, file = "TOM.csv", quote = F, col.names = T, row.names = T)



#提取每个模块的子矩阵
# 获取所有不同的模块颜色
color_group1 <- unique(mergedColors)
# 遍历每个模块颜色
for (color in color_group1) {
  modules1 <- color
  probes1 <- colnames(filtered_datExpr)  # 获得基因名
  
  # TRUE表示基因属于模块1，FALSE表示基因不属于模块1
  inModule1 <- is.finite(match(mergedColors, modules1))
  
  # 提取指定模块的基因名
  modProbes1 <- probes1[inModule1]
  
  # 提取指定模块的TOM子矩阵
  modTOM1 <- TOM[inModule1, inModule1]
  
  # 设置TOM子矩阵的行名和列名
  dimnames(modTOM1) <- list(modProbes1, modProbes1)
  
  # 导出TOM子矩阵到Cytoscape格式的文件
  cyt <- exportNetworkToCytoscape(
    modTOM1,
    edgeFile = paste("./子模块/CytoscapeInput-edges-1", paste(modules1, collapse = "-"), ".txt", sep = ""),
    weighted = TRUE,
    threshold = 0.03,
    nodeNames = modProbes1, 
    nodeAttr = mergedColors[inModule1]
  )
}

# 计算向量 mergedColors 中各元素（即各颜色类别）出现的频数
table(mergedColors)





#散点图（找出哪些基因会影响某个特定的生理或病理特征。）
# 加载必要的包
library(dplyr)
library(writexl)
library(ggplot2)
rownames(allTraits) <- rownames(datTraits)

# 计算基因与性状的相关性
geneTraitSignificance <- cor(filtered_datExpr, datTraits, use = "p")

# 计算基因在各个模块的成员资格度
geneModuleMembership <- as.data.frame(cor(filtered_datExpr, MEs, use = "p"))
MMPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples))

# 修改列名
modNames <- substring(names(MEs), 3)  # 从第三个字符开始提取子串
names(geneModuleMembership) <- paste("MM", modNames, sep="")
names(MMPvalue) <- paste("p.MM", modNames, sep="")

# 创建输出目录
output_dir <- "./子模块/"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# 检查 mergedColors 中的模块标签
print("mergedColors 中的模块标签频数:")
print(table(mergedColors))


GS_cut <- 0.75
get_mm_gs_plot <- function(module){
  column = match(module, modNames);
  moduleGenes = moduleColors==module;
  pdf(file=paste0("./子模块/子模块/",module,"_",colnames(geneTraitSignificance)[1],".pdf"),width=12,height=12)
  par(mfrow = c(1,1));
  verboseScatterplot(abs(geneModuleMembership[moduleGenes, column]),
                     abs(geneTraitSignificance[moduleGenes, 1]),
                     xlab = paste("Module Membership in", module, "module"),
                     ylab = "Gene significance for body weight",
                     main = paste("Module membership vs. gene significance\n"),
                     cex.main = 1.2, cex.lab = 1.2, cex.axis = 1.2, col = module)
  abline(h=GS_cut,col="red")
  abline(v=0.8,col="red")
  dev.off()
  #提取基因
  MMmodule <- paste0("MM",module)
  hub_g<- cbind(geneTraitSignificance,
                geneModuleMembership[,MMmodule])
  hub_g <- hub_g[moduleGenes,]
  hub_g <- hub_g[abs(hub_g[,1])>GS_cut&abs(hub_g[,2])>0.8,]
  write.csv(hub_g, paste0("./子模块/子模块/",module,"_",colnames(geneTraitSignificance)[1],"_hubgene.csv"),quote = F)
}

# stage1
# 假设 datTraits 是你的原始数据框
# 提取选定的列
stage_1 = as.data.frame(datTraits$stage_1.c0.c1.);
names(stage_1) = "stage_1"
geneTraitSignificance = as.data.frame(cor(filtered_datExpr, stage_1, use = "p"));
GSPvalue = as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples));
names(geneTraitSignificance) = paste("GS.", names(stage_1), sep="");
names(GSPvalue) = paste("p.GS.", names(stage_1), sep="")

get_mm_gs_plot("turquoise")
get_mm_gs_plot("brown")
get_mm_gs_plot("red")
get_mm_gs_plot("blue")
get_mm_gs_plot("green")
get_mm_gs_plot("black")
get_mm_gs_plot("grey")
get_mm_gs_plot("magenta")

#stage2
# 假设 datTraits 是你的原始数据框
# 提取选定的列
stage_2= as.data.frame(datTraits$stage_2.c2.c6.);
names(stage_2) = "stage_2"
geneTraitSignificance = as.data.frame(cor(filtered_datExpr, stage_2, use = "p"));
GSPvalue = as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples));
names(geneTraitSignificance) = paste("GS.", names(stage_2), sep="");
names(GSPvalue) = paste("p.GS.", names(stage_2), sep="")


get_mm_gs_plot("turquoise")
get_mm_gs_plot("brown")
get_mm_gs_plot("red")
get_mm_gs_plot("blue")
get_mm_gs_plot("green")
get_mm_gs_plot("black")
get_mm_gs_plot("grey")
get_mm_gs_plot("magenta")

#stage3
# 假设 datTraits 是你的原始数据框
# 提取选定的列
stage_3 = as.data.frame(datTraits$stage_3.c8.c16.);
names(stage_3) = "stage_3"
geneTraitSignificance = as.data.frame(cor(filtered_datExpr, stage_3, use = "p"));
GSPvalue = as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples));
names(geneTraitSignificance) = paste("GS.", names(stage_3), sep="");
names(GSPvalue) = paste("p.GS.", names(stage_3), sep="")

get_mm_gs_plot("turquoise")
get_mm_gs_plot("brown")
get_mm_gs_plot("red")
get_mm_gs_plot("blue")
get_mm_gs_plot("green")
get_mm_gs_plot("black")
get_mm_gs_plot("grey")
get_mm_gs_plot("magenta")


#stage4
# 假设 datTraits 是你的原始数据框
# 提取选定的列
stage_4 = as.data.frame(datTraits$stage_4.c18.c28.);
names(stage_4) = "stage_4"
geneTraitSignificance = as.data.frame(cor(filtered_datExpr, stage_4, use = "p"));
GSPvalue = as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples));
names(geneTraitSignificance) = paste("GS.", names(stage_4), sep="");
names(GSPvalue) = paste("p.GS.", names(stage_4), sep="")

get_mm_gs_plot("turquoise")
get_mm_gs_plot("brown")
get_mm_gs_plot("red")
get_mm_gs_plot("blue")
get_mm_gs_plot("green")
get_mm_gs_plot("black")
get_mm_gs_plot("grey")
get_mm_gs_plot("magenta")
