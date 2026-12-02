# -*- coding: utf-8 -*-
"""Roux screen 身份漂移轴: 每组合 pseudobulk 与同年龄 NT 的 1-Pearsonr.

输出: results/roux_ground_truth.csv (每组合: pasta_shift + identity_drift, Aged 优先)
"""
import warnings
warnings.simplefilter("ignore")
import os
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import spearmanr

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"


def identity_drift(ds):
    A = sc.read_h5ad(os.path.join(BASE, "data", "raw", f"GSE176206_{ds}.h5ad"))
    X = A.X
    if sp.issparse(X):
        X = X.tocsr()
        mx = X.data.max()
    else:
        X = np.asarray(X, dtype=np.float32)
        mx = X.max()
    if mx > 30:
        sc.pp.normalize_total(A, target_sum=1e4)
        sc.pp.log1p(A)
    X = A.X
    gid = next((c for c in ["gene_id", "gene_id-0"] if c in A.var.columns), None)
    ids = A.var[gid].astype(str).values if gid else A.var_names.astype(str)
    keep = ~pd.Series(ids).duplicated().values
    ids = ids[keep]
    X = X[:, keep]

    # pseudobulk per (combination_short, age) — 只用 pasta 模型里的 1600 基因? 不, 用全部去重基因
    groups = {}
    combos = A.obs["combination_short"].astype(str).values
    ages = A.obs["age"].astype(str).values
    pairs = pd.DataFrame({"cb": combos, "age": ages}).drop_duplicates()
    for _, row in pairs.iterrows():
        cb_g, age_g = row.cb, row.age
        m = (combos == cb_g) & (ages == age_g)
        groups[(cb_g, age_g)] = np.asarray(X[np.where(m)[0]].mean(axis=0)).ravel()

    rows = []
    for (cb, age), v in groups.items():
        nt = groups.get(("NT", age))
        if nt is None:
            continue
        r = np.corrcoef(v, nt)[0, 1]
        rows.append({"combination": cb, "age": age, "pearson_to_NT": round(float(r), 4)})
    df = pd.DataFrame(rows)
    df["identity_drift"] = (1 - df["pearson_to_NT"]).round(4)
    df["dataset"] = ds
    del A, X
    return df


all_df = pd.concat([identity_drift(ds) for ds in ["adipo_screen", "msc_screen"]])
all_df.to_csv(os.path.join(BASE, "results", "roux_identity_drift.csv"), index=False)

# 合并 pasta 偏移 -> 2D ground truth (Aged)
truth = {}
for ds in ["adipo_screen", "msc_screen"]:
    p = pd.read_csv(os.path.join(BASE, "results", f"roux_{ds}_pasta_shift.csv"), index_col=0)
    for cb in p.index:
        truth[(ds, cb)] = {"pasta_shift_aged": p.loc[cb, "Aged"] if "Aged" in p.columns else np.nan}
d = all_df[all_df.age == "Aged"].set_index(["dataset", "combination"])["identity_drift"]
for k in truth:
    truth[k]["identity_drift_aged"] = d.get(k, np.nan)
gt = pd.DataFrame(truth).T.reset_index().rename(columns={"level_0": "dataset", "level_1": "combination"})
gt.to_csv(os.path.join(BASE, "results", "roux_ground_truth.csv"), index=False)
print(gt.to_string(), flush=True)

# 组织间一致性
for col in ["pasta_shift_aged", "identity_drift_aged"]:
    a = gt[gt.dataset == "adipo_screen"].set_index("combination")[col]
    m = gt[gt.dataset == "msc_screen"].set_index("combination")[col]
    common = a.index.intersection(m.index)
    rho, pv = spearmanr(a[common], m[common])
    print(f"\n{col}: adipo vs msc Spearman rho={rho:.3f} (p={pv:.3f}, n={len(common)})", flush=True)
print("DONE", flush=True)
