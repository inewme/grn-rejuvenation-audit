# -*- coding: utf-8 -*-
"""Roux screen pasta 评分: 每种因子组合的实测年龄响应 (回验 ground truth).

用法: python 09_roux_pasta.py adipo_screen   (msc_screen 待 scNym 训练完后跑)

输出: results/roux_{ds}_pasta.csv (逐细胞) + 控制台组合汇总
"""
import warnings
warnings.simplefilter("ignore")
import os
import sys

import anndata as ad
import numpy as np
import pandas as pd
import pyaging as pg
import scanpy as sc
import scipy.sparse as sp

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
ds = sys.argv[1] if len(sys.argv) > 1 else "adipo_screen"

print(f"=== {ds} ===", flush=True)
A = sc.read_h5ad(os.path.join(BASE, "data", "raw", f"GSE176206_{ds}.h5ad"))
X = A.X
if sp.issparse(X):
    X = X.tocsr()
    mx = X.data.max()
else:
    X = np.asarray(X, dtype=np.float32)
    mx = X.max()
if mx > 30:  # 原始 counts -> log-normalized 存 layer 供后续使用
    sc.pp.normalize_total(A, target_sum=1e4)
    sc.pp.log1p(A)
    A.layers["counts"] = X
    X = A.X  # log 后矩阵

# pasta: 只建轻量 AnnData (X + obs 子集), 避免全量 copy
gid_col = next((c for c in ["gene_id", "gene_id-0", "gene_id-1"] if c in A.var.columns), None)
gene_ids = A.var[gid_col].astype(str).values if gid_col else A.var_names.astype(str)
print("gene id source:", gid_col or "var_names", flush=True)
keep = ~pd.Series(gene_ids).duplicated().values  # 去重, 保留首个
n_dup = int((~keep).sum())
if n_dup:
    print(f"dropping {n_dup} duplicate gene-id rows", flush=True)
X = X[:, keep]
gene_ids = gene_ids[keep]
obs_sub = A.obs[["age", "combination_short"]].copy()
B = ad.AnnData(X=X, obs=obs_sub, var=pd.DataFrame(index=gene_ids))
assert not B.var_names.duplicated().any(), "duplicate Ensembl IDs"
pg.predict.predict_age(B, clock_names="pastamouse")
A.obs["pastamouse"] = B.obs["pastamouse"].values

A.obs[["age", "combination_short", "pastamouse"]].to_csv(
    os.path.join(BASE, "results", f"roux_{ds}_pasta.csv")
)

summ = (
    A.obs.groupby(["combination_short", "age"])["pastamouse"]
    .agg(["median", "mean", "count"])
    .round(3)
)
print(summ, flush=True)

# 每组合相对 NT 的偏移 (同 age 内)
nt = A.obs[A.obs["combination_short"] == "NT"]
nt_med = nt.groupby("age")["pastamouse"].median()
pivot = A.obs.pivot_table(
    index="combination_short", columns="age", values="pastamouse", aggfunc="median"
)
for c in pivot.columns:
    pivot[c] = pivot[c] - nt_med[c]
print("\n== 每组合 pasta 相对 NT 的偏移 (负值 = 比 NT 更年轻) ==")
print(pivot.round(2).sort_values("Aged"), flush=True)
pivot.round(3).to_csv(os.path.join(BASE, "results", f"roux_{ds}_pasta_shift.csv"))
print("saved.", flush=True)
