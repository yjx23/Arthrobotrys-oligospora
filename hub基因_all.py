import numpy as np
import pandas as pd
import networkx as nx
from scipy.sparse import lil_matrix
from itertools import combinations
import psutil
import os

# ================== 内存优化配置 ==================
os.environ['NETWORKX_NO_IMPORT_ARRAY'] = '1'  # 减少numpy内存占用

# ================== Step 1: 稀疏矩阵构建网络 ==================

def build_sparse_network(gene_expression, threshold=0.85):
    """内存优化的网络构建"""
    # 计算相关系数（分块处理）
    corr_matrix = gene_expression.corr(method='pearson').values
    n_genes = corr_matrix.shape[0]
    
    # 创建稀疏邻接矩阵（只存储上三角）
    adj_matrix = lil_matrix((n_genes, n_genes))
    
    # 填充非零元素
    for i, j in combinations(range(n_genes), 2):
        if abs(corr_matrix[i,j]) >= threshold:
            adj_matrix[i,j] = abs(corr_matrix[i,j])
    
    # 转换为无向图
    G = nx.from_scipy_sparse_array(adj_matrix + adj_matrix.T)
    G = nx.relabel_nodes(G, dict(enumerate(gene_expression.columns)))
    
    print(f"内存使用: {psutil.virtual_memory().percent:.1f}% | 边数: {G.number_of_edges()}")
    return G

# ================== Step 2: 优化的中心性计算 ==================

def compute_centralities(G):
    """分块计算中心性指标"""
    nodes = list(G.nodes())
    results = {
        'Gene': nodes,
        'Degree': [v for _, v in nx.degree_centrality(G).items()],
    }
    
    # 介数中心性（分块计算）
    print("计算介数中心性...")
    betweenness = {}
    chunk_size = 200  # 每次计算200个节点
    for i in range(0, len(nodes), chunk_size):
        chunk_nodes = nodes[i:i+chunk_size]
        betweenness.update(nx.betweenness_centrality_subset(
            G, 
            sources=chunk_nodes,
            targets=nodes,
            weight='weight'
        ))
    results['Betweenness'] = [betweenness.get(node, 0) for node in nodes]
    
    # 接近中心性（新增）
    print("计算接近中心性...")
    closeness = nx.closeness_centrality(G, distance='weight')  # 若不加权可省略distance参数
    results['Closeness'] = [closeness.get(node, 0) for node in nodes]

    return pd.DataFrame(results)

# ================== Step 3: 优化的LeaderRank ==================

def sparse_leader_rank(G, threshold=0.85,alpha=0.85,max_iter=50):
    """稀疏矩阵实现的LeaderRank"""
    from scipy.sparse import csr_matrix
    
    nodes = list(G.nodes())
    n = len(nodes)
    node_idx = {n: i for i, n in enumerate(nodes)}
    
    # 构建转移矩阵
    A = lil_matrix((n+1, n+1))  # 增加背景节点
    
    # 添加普通边
    for u, v, data in G.edges(data=True):
        i, j = node_idx[u], node_idx[v]
        A[i,j] = data['weight']
        A[j,i] = data['weight']
    
    # 添加背景节点连接
    bg_idx = n
    strong_counts = {n: 0 for n in nodes}
    for u, v, data in G.edges(data=True):
        if abs(data.get('pearson_corr', 0)) >= threshold:
            strong_counts[u] += 1
            strong_counts[v] += 1
    
    for node, cnt in strong_counts.items():
        i = node_idx[node]
        A[i, bg_idx] = cnt / (G.degree(node) + 1e-6)
        A[bg_idx, i] = A[i, bg_idx]
    
    # 归一化
    A = csr_matrix(A)
    out_degree = A.sum(axis=1).A1
    out_degree[out_degree == 0] = 1
    A_norm = A.multiply(1 / out_degree[:, None])
    
    # 迭代计算
    LR = np.ones(n+1) / (n+1)
    for _ in range(max_iter):
        LR_new = A_norm.T @ LR
        if np.linalg.norm(LR_new - LR) < 1e-6:
            break
        LR = LR_new
    
    # 分配背景节点值
    LR[:-1] += LR[-1] / n
    return dict(zip(nodes, LR[:n]))

# ================== 主程序 ==================
if __name__ == "__main__":
    # 1. 加载数据
    expr_data = pd.read_csv(r"E:\R\my edgeR\8.1网络拓扑属性\对照组\t_data.csv", index_col=0)
    
    # 2. 基因筛选（示例：前2000个高变异基因）
    top_genes = expr_data.var().nlargest(2000).index
    expr_data = expr_data[top_genes]
    
    # 3. 构建网络（提高阈值减少边数）
    print("构建网络中...")
    G = build_sparse_network(expr_data, threshold=0.85)
    
    # 4. 计算中心性
    print("计算中心性指标...")
    centrality_df = compute_centralities(G)
    
    # 5. 计算LeaderRank
    print("计算LeaderRank...")
    lr_result = sparse_leader_rank(G, threshold=0.85)
    lr_df = pd.DataFrame(lr_result.items(), columns=['Gene', 'LeaderRank'])
    
    # 6. 保存结果
    centrality_df.to_csv("./all/centrality_results.csv", index=False)
    lr_df.to_csv("./all/leaderrank_results.csv", index=False)
    print("分析完成！结果已保存")
