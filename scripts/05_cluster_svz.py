# -*- coding: utf-8 -*-
"""SVZ 数据聚类: normalize -> HVG -> PCA -> neighbors -> leiden -> cluster markers
输入: data/processed/svz_qc.h5ad
输出: data/processed/svz_annotated.h5ad + results/svz_cluster_markers.csv
"""
import warnings
warnings.simplefilter("ignore")
import scanpy as sc
import pandas as pd
# 注: 已降级 scipy 1.14.1 + numpy 2.2.6，无需 csr_array 补丁

A = sc.read_h5ad(r"D:\code\bioinformatics\yinguojiyintiaokongwangluo\data\processed\svz_qc.h5ad")
print("loaded:", A.shape, flush=True)

A.layers["counts"] = A.X.copy()
sc.pp.normalize_total(A, target_sum=1e4)
sc.pp.log1p(A)
sc.pp.highly_variable_genes(A, n_top_genes=3000, batch_key="lane")
sc.pp.pca(A, n_comps=30, use_highly_variable=True)
sc.pp.neighbors(A, n_neighbors=15, n_pcs=30)
sc.tl.leiden(A, resolution=0.6, key_added="leiden", flavor="igraph", n_iterations=2)
print(A.obs["leiden"].value_counts().sort_index(), flush=True)

sc.tl.rank_genes_groups(A, "leiden", method="wilcoxon")
mg = sc.get.rank_genes_groups_df(A, group=None)
mg.to_csv(r"D:\code\bioinformatics\yinguojiyintiaokongwangluo\results\svz_cluster_markers.csv", index=False)

top = mg.groupby("group").head(10)[["group", "names", "scores"]]
print(top.to_string(index=False), flush=True)

A.write_h5ad(r"D:\code\bioinformatics\yinguojiyintiaokongwangluo\data\processed\svz_annotated.h5ad", compression="gzip")
print("saved annotated h5ad.", flush=True)
