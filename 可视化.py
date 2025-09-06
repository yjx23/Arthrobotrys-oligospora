import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# 读取结果文件
centrality_df = pd.read_csv('E:/R/my edgeR/9.1hub基因/对照组/all/centrality_results.csv')
lr_df = pd.read_csv('E:/R/my edgeR/9.1hub基因/对照组/all/leaderrank_results.csv')

# 定义需要使用的列名
degree_col = 'Degree'
leader_col = 'LeaderRank'

# 合并两个结果文件
merged = pd.merge(centrality_df, lr_df, on='Gene')
merged.to_csv("./all/combined_results.csv", index=False)

# 选择 LeaderRank 前10 的基因（从 merged 中选取）
hub_genes = merged.nlargest(10, leader_col)
# 将这10个hub基因的数据保存到新的CSV文件中
hub_genes.to_csv('./all/top_10_hub_genes.csv', index=False)
# 创建一个新的图形，包含两个子图
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(20, 6))

# 在第一个子图中绘制所有基因的散点图
ax1.scatter(merged[degree_col], merged[leader_col], alpha=0.5)
ax1.set_xlabel('Degree')
ax1.set_ylabel('LeaderRank Score')
ax1.set_title('Hub Gene Identification')

# 添加趋势线到第一个子图
z = np.polyfit(merged[degree_col], merged[leader_col], 1)
p = np.poly1d(z)
ax1.plot(merged[degree_col], p(merged[degree_col]), "r--")

# 标记出 LeaderRank 前10的基因（注意这里要使用 merged 而不是 lr_df）
for i, row in hub_genes.iterrows():
    ax1.text(row[degree_col], row[leader_col], row['Gene'], fontsize=9, ha='right')

# 在第二个子图中单独列出前10个LeaderRank基因的信息
ax2.axis('off')  # 关闭坐标轴
# 创建一个表格显示hub基因的信息
cell_text = []
for _, row in hub_genes.iterrows():
    cell_text.append([row['Gene'], row[degree_col], row[leader_col]])
table = ax2.table(cellText=cell_text, 
                  colLabels=['Gene', 'Degree', 'LeaderRank'],
                  cellLoc='center',
                  loc='center')
table.auto_set_font_size(False)
table.set_fontsize(9)
table.scale(1.2, 1.5)  # 调整表格大小以适应空间

# 保存图表
plt.tight_layout()  # 自动调整子图参数,使之填充整个图像区域
plt.savefig('./all/hub_gene_plot_with_table.png')
plt.show()
