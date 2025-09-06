setwd("E:/R/my edgeR/1.基因表达量计算/data/")
library(data.table)
alldata <- read.table("E:/R/my edgeR/_all.txt",row.name = 1,header=1,stringsAsFactors=FALSE)
gene_length <- data.frame(V1 = rownames(alldata), Length = alldata$Length, row.names = NULL)

#.......

#match
data <- alldata[,6:37]
library(edgeR)
data <- read.table("E:/R/my edgeR/1.基因表达量计算/count.txt",row.name = 1,header=1,stringsAsFactors=FALSE)
data1 <- data
data1$V1 <- rownames(data)  # 将数据框data的行名存储在V1列
data1 <- merge(data1, gene_length, by = 'V1')  # 将数据框data与另一个数据框len基于V1列进行合并
kb <- as.numeric(data1$Length)/1000

data_rpk <- data/kb
data_fpkm <- t(t(data_rpk)/colSums(data) * 10^6)
write.table(data_fpkm, file = "all_fpkm.txt", sep = "\t", col.names = TRUE, row.names = TRUE, quote = FALSE)

#.......

control_data <- read.table("E:/R/my edgeR/1.基因表达量计算/对照组.txt",row.name = 1,header=1,stringsAsFactors=FALSE)
control_data1 <- control_data
control_data1$V1 <- rownames(control_data)  # 将数据框data的行名存储在V1列
control_data1 <- merge(control_data1, gene_length, by = 'V1')  # 将数据框data与另一个数据框len基于V1列进行合并

kb <- as.numeric(control_data1$Length)/1000

control_rpk <- control_data/kb
control_fpkm <- t(t(control_rpk)/colSums(control_data) * 10^6)
write.table(control_fpkm, file = "对照组_fpkm.txt", sep = "\t", col.names = TRUE, row.names = TRUE, quote = FALSE)

#.......

test_data <- read.table("E:/R/my edgeR/1.基因表达量计算/实验组.txt",row.name = 1,header=1,stringsAsFactors=FALSE)
test_data1 <- test_data
test_data1$V1 <- rownames(test_data)  # 将数据框data的行名存储在V1列
test_data1 <- merge(test_data1, gene_length, by = 'V1')  # 将数据框data与另一个数据框len基于V1列进行合并

kb <- as.numeric(test_data1$Length)/1000

test_rpk <- test_data/kb
test_fpkm <- t(t(test_rpk)/colSums(test_data) * 10^6)
write.table(test_fpkm, file = "实验组_fpkm.txt", sep = "\t", col.names = TRUE, row.names = TRUE, quote = FALSE)

#.......

three_data <- read.table("E:/R/my edgeR/1.基因表达量计算/data/前三组.txt",row.name = 1,header=1,stringsAsFactors=FALSE)
three_data1 <- three_data
three_data1$V1 <- rownames(three_data)  # 将数据框data的行名存储在V1列
three_data1 <- merge(three_data1, gene_length, by = 'V1')  # 将数据框data与另一个数据框len基于V1列进行合并

kb <- as.numeric(three_data1$Length)/1000

three_rpk <- three_data/kb
three_fpkm <- t(t(three_rpk)/colSums(three_data) * 10^6)
write.table(three_fpkm, file = "前三组_fpkm.txt", sep = "\t", col.names = TRUE, row.names = TRUE, quote = FALSE)


#.......

FC_data <- read.table("E:/R/my edgeR/1.1减法/FC_difference_data.txt",row.name = 1,header=1,stringsAsFactors=FALSE)
FC_data1 <- FC_data
FC_data1$V1 <- rownames(FC_data)  # 将数据框data的行名存储在V1列
FC_data1 <- merge(FC_data1, gene_length, by = 'V1')  # 将数据框data与另一个数据框len基于V1列进行合并

kb <- as.numeric(FC_data1$Length)/1000

FC_rpk <- FC_data/kb
FC_fpkm <- t(t(FC_rpk)/colSums(FC_data) * 10^6)
write.table(FC_fpkm, file = "E:/R/my edgeR/1.1减法/FC_difference_data_fpkm.txt", sep = "\t", col.names = TRUE, row.names = TRUE, quote = FALSE)


#.......

diff_data <- read.table("E:/R/my edgeR/1.1.1 d1=d0×fd1/d0-d15.txt",
                        header = TRUE, sep = "\t", fileEncoding = "UTF-16", 
                        row.names = 1, check.names = FALSE)
diff_data1 <- diff_data
diff_data1$V1 <- rownames(diff_data)  # 将数据框data的行名存储在V1列
diff_data1 <- merge(diff_data1, gene_length, by = 'V1')  # 将数据框data与另一个数据框len基于V1列进行合并

kb <- as.numeric(diff_data1$Length)/1000

diff_rpk <- diff_data/kb
diff_fpkm <- t(t(diff_rpk)/colSums(diff_data) * 10^6)
write.table(diff_fpkm, file = "E:/R/my edgeR/1.1.1 d1=d0×fd1/d0-d15_fpkm.txt", sep = "\t", col.names = TRUE, row.names = TRUE, quote = FALSE)
