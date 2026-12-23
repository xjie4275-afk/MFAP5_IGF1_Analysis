import os
import sys
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
import celloracle as co

os.chdir("/public/home/oj0197/celloracle")

adata = sc.read_h5ad("c01总细胞.h5ad")

###Load Base GRN data
base_GRN = co.data.load_human_promoter_base_GRN()

import scipy.sparse as sp
cell_sum = np.array(adata.X.sum(axis=1)).flatten() if not sp.issparse(adata.X) else np.array(adata.X.sum(axis=1)).flatten()
adata = adata[cell_sum > 0].copy()

# 去掉总表达为 0 的基因
gene_sum = np.array(adata.X.sum(axis=0)).flatten() if not sp.issparse(adata.X) else np.array(adata.X.sum(axis=0)).flatten()
adata = adata[:, gene_sum > 0].copy()

# 1. 先找高变基因
sc.pp.highly_variable_genes(adata, n_top_genes=2000, flavor="seurat_v3")

# 2. 获取 TF 列表
tf_list = base_GRN.columns[2:].tolist()

# 3. 标记 TF
tf_list_filtered = [g for g in tf_list if g in adata.var_names]
tf_mask = adata.var_names.isin(tf_list_filtered)

# 4. 合并 HVG + TF
adata = adata[:, adata.var.highly_variable | tf_mask].copy()

adata_use = adata.raw.to_adata().copy()

###Make Oracle object
oracle = co.Oracle()
oracle.import_anndata_as_raw_count(adata=adata_use, 
                                   cluster_column_name="celltype",
                                   embedding_name="X_umap")
oracle.import_TF_data(TF_info_matrix=base_GRN)

###KNN imputation
oracle.perform_PCA()
n_comps = np.where(np.diff(np.diff(np.cumsum(oracle.pca.explained_variance_ratio_))>0.002))[0][0]

n_comps = min(n_comps, 50)
print(n_comps)
n_cell = oracle.adata.shape[0]
print(f"cell number is :{n_cell}")
k = int(0.01*n_cell)
print(f"Auto-selected k is :{k}")
oracle.knn_imputation(n_pca_dims=n_comps, k=k, balanced=True, b_sight=k*8,
                      b_maxl=k*4, n_jobs=4)

###Save object
oracle.to_hdf5("wound.celloracle.oracle")

###GRN calculation
links = oracle.get_links(cluster_name_for_GRN_unit="celltype", alpha=10, verbose_level=10)
links.to_hdf5(file_path="wound.celloracle.links")














