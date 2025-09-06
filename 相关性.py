import seaborn as sns
import matplotlib.pyplot as plt
import pandas as pd

# 读取结果文件
results= pd.read_csv("./all/combined_results.csv")

# 提取数值列
correlation_matrix = results[['Degree', 'Betweenness', 'Closeness', 'LeaderRank']].corr(method='pearson')

# 可视化热图
plt.figure(figsize=(8, 6))
sns.heatmap(correlation_matrix, annot=True, cmap='coolwarm', center=0)
plt.title("Pearson Correlation Between Four Centrality Measures")

# 保存图像，指定合适的文件路径和格式
output_path = "./all/pearson_correlation_heatmap.png"  # 你可以根据需要更改文件名和路径
plt.savefig(output_path, dpi=300, bbox_inches='tight')  # 使用 bbox_inches='tight' 来确保标签不被裁剪

plt.show() 
