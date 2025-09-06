import networkx as nx
import community as community_louvain
import pandas as pd

# 构建网络
def build_network(gene_expression, threshold=0.8):
    corr_matrix = gene_expression.corr(method='pearson').values
    n_genes = corr_matrix.shape[0]
    
    G = nx.Graph()
    for i in range(n_genes):
        for j in range(i + 1, n_genes):
            if abs(corr_matrix[i, j]) >= threshold:
                G.add_edge(gene_expression.columns[i], gene_expression.columns[j], weight=abs(corr_matrix[i, j]))
    return G

# 社区检测
def detect_communities(G):
    partition = community_louvain.best_partition(G)
    return partition

# 保存社区结果
def save_community_results(partition, filename='community_detection_results.csv'):
    community_dict = {}
    for node, community_id in partition.items():
        if community_id not in community_dict:
            community_dict[community_id] = []
        community_dict[community_id].append(node)
    
    community_list = [{'CommunityID': f'C{community_id + 1}', 'Gene': gene} 
                      for community_id, genes in community_dict.items() 
                      for gene in genes]
    
    community_df = pd.DataFrame(community_list)
    community_df.to_csv(filename, index=False)
    return community_dict

# 分开保存社区文件
def save_community_files(community_dict):
    summary_data = []
    for community_id, genes in community_dict.items():
        num_genes = len(genes)
        # 添加到汇总信息
        summary_data.append({
            'CommunityID': f'C{community_id + 1}',
            'NumGenes': num_genes,
            'Genes': ', '.join(genes)  # 将基因列表合并为字符串以便于阅读
        })

        # 保存单个社区文件
        community_filename = f'./差异组2/all/community_{community_id + 1}.csv'
        with open(community_filename, 'w') as f:
            f.write(f"Number of Genes: {num_genes}\n")
            f.write("Gene List:\n")
            for gene in genes:
                f.write(f"{gene}\n")

    # 构建汇总 DataFrame 并添加一列显示所有基因（以逗号分隔）
    summary_df = pd.DataFrame(summary_data)
    summary_df.to_csv('./差异组2/all/community_summary.csv', index=False)


if __name__ == "__main__":
    # 加载数据
    expr_data = pd.read_csv(r"E:\R\my edgeR\8.1网络拓扑属性\差异组2\t_data.csv", index_col=0)
    
    # 基因筛选（示例：前2000个高变异基因）
    top_genes = expr_data.var().nlargest(2000).index
    expr_data = expr_data[top_genes]
    
    # 构建网络
    print("构建网络中...")
    G = build_network(expr_data, threshold=0.8)
    
    # 社区检测
    print("开始社区检测...")
    partition = detect_communities(G)
    
    # 转换社区结果并保存
    print("转换社区结果...")
    community_dict = save_community_results(partition)  # 确保此行调用正确
    
    # 分开保存社区
    print("分开保存社区...")
    save_community_files(community_dict)
    
    print("分析完成！结果已保存")
