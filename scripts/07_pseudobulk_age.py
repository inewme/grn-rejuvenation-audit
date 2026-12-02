# -*- coding: utf-8 -*-
"""Pseudobulk pastamouse 打分: cell_type x condition 聚合后重新评分
同时计算细胞周期评分作为协变量参考
"""
import gzip, warnings
warnings.simplefilter("ignore")
import numpy as np
import pandas as pd
import scanpy as sc

F = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo\data\processed\svz_annotated.h5ad"
A = sc.read_h5ad(F)
A = A[A.obs["cell_type"] != "LowQuality"]

# 细胞周期评分（去混淆用）
cycle_genes = [g for g in ["Mcm2","Mcm4","Mcm5","Mcm6","Pcna","Tyms","Ung","Ube2c",
                           "Top2a","Ccnb1","Ccnb2","Ccna2","Mki67"] if g in A.var_names]
sc.tl.score_genes(A, cycle_genes, score_name="cycle_score")

# pseudobulk: 每组求平均 counts（sum 后归一化）
X = A.layers["counts"]
obs = A.obs[["cell_type", "condition"]].copy()
obs["_pos"] = np.arange(A.n_obs)
groups = obs.groupby(["cell_type", "condition"])["_pos"].apply(list)
rows, meta = [], []
for (ct, cond), idx in groups.items():
    if len(idx) < 30:
        continue
    v = np.asarray(X[idx].sum(axis=0)).ravel()
    rows.append(v)
    meta.append({"cell_type": ct, "condition": cond, "n_cells": len(idx)})
pb = pd.DataFrame(rows, columns=A.var_names, index=pd.MultiIndex.from_frame(pd.DataFrame(meta)))
# CPM 归一化
pb = pb.div(pb.sum(axis=1), axis=0) * 1e6
print("pseudobulk groups:", len(pb), flush=True)

# 写临时 h5ad 给 pyaging
import anndata as ad
B = ad.AnnData(X=pb.values.astype(np.float32), obs=pb.index.to_frame(index=None))
B.var_names = pb.columns.astype(str)

import gzip
sym2ens = {}
for l in gzip.open(r"D:\code\bioinformatics\yinguojiyintiaokongwangluo\data\raw\GSE224438\GSM7022371_3-1_features.tsv.gz", "rt"):
    p = l.strip().split("\t")
    if len(p) >= 2 and p[0].startswith("ENSMUSG") and p[1] not in sym2ens:
        sym2ens[p[1]] = p[0]
B.var_names = [sym2ens.get(g, g) for g in B.var_names]

import pyaging as pg
pg.predict.predict_age(B, clock_names="pastamouse", verbose=False)

res = B.obs[["cell_type", "condition", "n_cells", "pastamouse"]].copy()
# 加入平均 cycle score
cyc = obs.assign(cs=A.obs["cycle_score"].values).groupby(["cell_type","condition"])["cs"].median()
res["cycle_med"] = [cyc[(r.cell_type, r.condition)] for r in res.itertuples()]
res = res.sort_values(["cell_type", "condition"])
res.to_csv(r"D:\code\bioinformatics\yinguojiyintiaokongwangluo\results\pseudobulk_pastamouse.csv", index=False)
print(res.to_string(index=False), flush=True)

# 关键检验: old_PR vs old_control 的差值（负=PR 更年轻）
print("\n== PR rejuvenation delta (old_control - old_PR, 正值=PR 更年轻) ==")
for ct, sub in res.groupby("cell_type"):
    try:
        o = sub[sub.condition=="old_control"]["pastamouse"].values[0]
        p = sub[sub.condition=="old_svz_PR"]["pastamouse"].values[0]
        print(f"{ct:22s} delta={o-p:+.3f}")
    except IndexError:
        pass
