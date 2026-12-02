# -*- coding: utf-8 -*-
"""Roux 身份轴 (单细胞版): 每组合的 leiden 簇构成相对 NT 的变化.

度量: 每簇 log2 富集 (combo 占比 / NT 占比), 汇总为 L2 距离 + 最大偏移簇.
输出: results/roux_identity_composition.csv
"""
import warnings
warnings.simplefilter("ignore")
import os

import anndata as ad
import numpy as np
import pandas as pd

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"

rows = []
for ds in ["adipo_screen", "msc_screen"]:
    A = ad.read_h5ad(os.path.join(BASE, "data", "raw", f"GSE176206_{ds}.h5ad"), backed="r")
    cl_col = "leiden" if "leiden" in A.obs.columns else "_scvi_labels"
    obs = A.obs[[cl_col, "age", "combination_short"]].copy()
    A.file.close()
    obs["leiden"] = obs[cl_col].astype(str)
    for age in obs["age"].astype(str).unique():
        sub = obs[obs["age"].astype(str) == age]
        ct = pd.crosstab(sub["leiden"], sub["combination_short"])
        if "NT" not in ct.columns:
            continue
        nt_prop = (ct["NT"] / ct["NT"].sum()).reindex(ct.index)
        for cb in ct.columns:
            if cb == "NT":
                continue
            cb_prop = (ct[cb] / ct[cb].sum()).reindex(ct.index)
            lfe = np.log2((cb_prop + 1e-4) / (nt_prop + 1e-4))
            rows.append({
                "dataset": ds, "age": age, "combination": cb, "n": int(ct[cb].sum()),
                "composition_L2": round(float(np.sqrt(((cb_prop - nt_prop) ** 2).sum())), 4),
                "max_lfe_cluster": lfe.idxmax(), "max_lfe": round(float(lfe.max()), 3),
                "min_lfe_cluster": lfe.idxmin(), "min_lfe": round(float(lfe.min()), 3),
            })

df = pd.DataFrame(rows)
df.to_csv(os.path.join(BASE, "results", "roux_identity_composition.csv"), index=False)
aged = df[(df.age == "Aged") & (df.combination != "NT")].sort_values(["dataset", "composition_L2"], ascending=[True, False])
print(aged[["dataset", "combination", "n", "composition_L2", "max_lfe_cluster", "max_lfe", "min_lfe_cluster", "min_lfe"]].to_string(index=False), flush=True)
print("saved.", flush=True)
