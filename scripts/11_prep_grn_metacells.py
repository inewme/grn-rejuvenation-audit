# -*- coding: utf-8 -*-
"""SVZ 逐细胞类型 x 条件 metacell 准备 (供 NetID GRN).

每个 (cell_type, condition): counts 子集 -> 基因过滤 -> kmeans metacell -> h5ad
root = 最低增殖评分的 metacell. 输出 manifest 供 R 管线循环.
"""
import warnings
warnings.simplefilter("ignore")
import os

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from sklearn.cluster import KMeans

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
OUT = os.path.join(BASE, "data", "metacells")
os.makedirs(OUT, exist_ok=True)

CYCLE = ["Mki67", "Top2a", "Pcna", "Mcm2", "Ube2c", "Ccnd1", "Birc5"]

A = sc.read_h5ad(os.path.join(BASE, "data", "processed", "svz_annotated.h5ad"))
# PR "Neuron" 簇 = 身份漂移组, GRN 主分析排除; Neutrophil 注释不可靠, 并入 Immune_other
A.obs["cell_type"] = A.obs["cell_type"].astype(str).replace({"Neutrophil": "Immune_other"})
types_keep = ["Astrocyte_qNSC", "OPC", "Oligodendrocyte", "Microglia", "Neuroblast", "Endothelial", "Cycling"]

rows = []
for ct in types_keep:
    for cond in ["old_control", "old_svz_PR"]:
        m = (A.obs["cell_type"] == ct) & (A.obs["condition"] == cond)
        n = int(m.sum())
        if n < 100:
            print(f"skip {ct}/{cond}: n={n}", flush=True)
            continue
        sub = A[m.values].copy()
        X = sub.layers["counts"] if "counts" in sub.layers else sub.X
        X = sp.csr_matrix(X)
        # 基因过滤: >=3% 细胞检出
        detect = np.asarray((X > 0).sum(axis=0)).ravel()
        keep = detect >= max(3, int(0.03 * n))
        X = X[:, keep]
        genes = sub.var_names[keep]
        # 关键: 预先做与 palantir 完全一致的 filter_genes(min_counts=10),
        # 保证 FateRes 与 R 侧 X 基因集一致 (否则 X[g,] 下标越界)
        A_tmp = ad.AnnData(X=X.copy(), var=pd.DataFrame(index=genes))
        sc.pp.filter_genes(A_tmp, min_counts=10)
        X = sp.csr_matrix(A_tmp.X)
        genes = A_tmp.var_names.astype(str)
        # root: 最低增殖评分的真实细胞
        cidx = [i for i, g in enumerate(genes) if g in CYCLE]
        cyc = np.asarray(X[:, cidx].mean(axis=1)).ravel() if cidx else np.zeros(n)
        root_i = int(np.argmin(cyc))
        obs_names = sub.obs_names.astype(str).values
        mc_obs = pd.DataFrame(index=obs_names)
        mc_obs["root"] = [j == root_i for j in range(n)]
        mc_obs["celltype"] = ct
        B = ad.AnnData(X=X, obs=mc_obs, var=pd.DataFrame(index=genes))
        B.obs_names = obs_names
        fn = f"{ct}_{cond}_cells.h5ad"
        B.write(os.path.join(OUT, fn))
        rows.append({"label": f"{ct}|{cond}", "h5ad": os.path.join(OUT, fn), "n_cells": n, "n_meta": n, "root": obs_names[root_i]})
        print(f"{ct}/{cond}: n={n} cells, root={obs_names[root_i]}", flush=True)

pd.DataFrame(rows).to_csv(os.path.join(OUT, "manifest.csv"), index=False)
print("manifest saved:", len(rows), "runs", flush=True)
