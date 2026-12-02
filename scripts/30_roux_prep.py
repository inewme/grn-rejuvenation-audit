# -*- coding: utf-8 -*-
"""Roux 回验 GRN 数据准备: tissue x age x combination 子集 -> cells h5ad + manifest.

每个 label: 组合 x 年龄细胞子集(cap 600, seed 固定) -> 基因过滤(>=3% 检出 + min_counts=10)
-> var 名去后缀去重 -> root = 最低增殖评分细胞. 输出 manifest_roux.csv 供 R 管线循环.
label 规则: {msc|adipo}_{Aged|Young}_{combo}; Aged 全 15 组合 + Young 仅 NT(参照).
n < 60 的组合跳过并记录 (palantir/pruneKnn knn=30 与 L=30 的硬下限).
"""
import warnings
warnings.simplefilter("ignore")
import os
import re

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
OUT = os.path.join(BASE, "data", "roux_grn")
os.makedirs(OUT, exist_ok=True)

CYCLE = ["Mki67", "Top2a", "Pcna", "Mcm2", "Ube2c", "Ccnd1", "Birc5"]
CAP = 600
FLOOR = 60
SAMPLE_SEED = 42
COMBOS = ["NT", "O", "M", "K", "S", "OM", "SM", "OK", "SO", "SK", "KM",
          "SOM", "SKM", "SOK", "OKM", "SOKM"]

FILES = {
    "msc": os.path.join(BASE, "data", "raw", "GSE176206_msc_screen.h5ad"),
    "adipo": os.path.join(BASE, "data", "raw", "GSE176206_adipo_screen.h5ad"),
}

rows = []
for tissue, path in FILES.items():
    A = sc.read_h5ad(path, backed="r")   # backed: 只读需要的行, 防 8GB 机器 OOM
    combos_age = [(c, "Aged") for c in COMBOS] + [("NT", "Young")]
    for combo, age in combos_age:
        label = f"{tissue}_{age}_{combo}"
        out_fn = os.path.join(OUT, f"{label}_cells.h5ad")
        m = ((A.obs["combination_short"].astype(str) == combo) &
             (A.obs["age"].astype(str) == age)).values
        n = int(m.sum())
        if n < FLOOR:
            print(f"SKIP {label}: n={n} < {FLOOR}", flush=True)
            rows.append({"label": label, "h5ad": "", "n_cells": n,
                         "root": "", "skip": f"n<{FLOOR}"})
            continue
        rng = np.random.RandomState(SAMPLE_SEED)
        idx_all = np.where(m)[0]
        if len(idx_all) > CAP:
            idx_all = rng.choice(idx_all, CAP, replace=False)
        n = len(idx_all)
        if os.path.exists(out_fn):
            # 断点续跑: 已有产出, 只补 manifest 行
            import h5py
            with h5py.File(out_fn, "r") as f:
                obs_root = [x.decode() if isinstance(x, bytes) else x
                            for x in f["obs/root"][:]]
                obs_names = [x.decode() if isinstance(x, bytes) else x
                             for x in f["obs/_index"][:]]
            root_i = obs_root.index(True)
            rows.append({"label": label, "h5ad": out_fn, "n_cells": n,
                         "root": obs_names[root_i], "skip": ""})
            print(f"SKIP (done) {label}: n={n}", flush=True)
            continue
        X = sp.csr_matrix(A[idx_all].X)   # 仅读子集行
        genes = A.var_names.astype(str).to_numpy()
        # 基因过滤: >=3% 细胞检出
        detect = np.asarray((X > 0).sum(axis=0)).ravel()
        keep = detect >= max(3, int(0.03 * n))
        X, genes = X[:, keep], genes[keep]
        # palantir 一致的 filter_genes(min_counts=10)
        tmp = ad.AnnData(X=X.copy(), var=pd.DataFrame(index=genes))
        sc.pp.filter_genes(tmp, min_counts=10)
        X, genes = sp.csr_matrix(tmp.X), tmp.var_names.astype(str).to_numpy()
        # var 名去 -数字 后缀并去重 (Rp1-1 -> Rp1), 保留首次出现
        base_names = np.array([re.sub(r"-\d+$", "", g) for g in genes])
        _, first = np.unique(base_names, return_index=True)
        first = np.sort(first)
        X, genes = X[:, first], base_names[first]
        # root: 最低增殖评分
        cidx = [i for i, g in enumerate(genes) if g in CYCLE]
        cyc = np.asarray(X[:, cidx].mean(axis=1)).ravel() if cidx else np.zeros(n)
        root_i = int(np.argmin(cyc))
        obs_names = A.obs_names.astype(str).to_numpy()[idx_all]
        obs = pd.DataFrame(index=obs_names)
        obs["root"] = [j == root_i for j in range(n)]
        obs["celltype"] = combo
        B = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))
        B.obs_names = obs_names
        fn = f"{label}_cells.h5ad"
        B.write(os.path.join(OUT, fn))
        rows.append({"label": label, "h5ad": os.path.join(OUT, fn),
                     "n_cells": n, "root": obs_names[root_i], "skip": ""})
        print(f"{label}: n={n} cells, genes={X.shape[1]}, root={obs_names[root_i]}", flush=True)
    del A

man = pd.DataFrame(rows)
man.to_csv(os.path.join(OUT, "manifest_roux.csv"), index=False)
done = man[man["skip"] == ""]
print(f"manifest saved: {len(done)} runs ({len(man)-len(done)} skipped small)", flush=True)
