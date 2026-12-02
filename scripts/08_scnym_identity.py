# -*- coding: utf-8 -*-
"""scNym 身份基线 (进程内 API): young_control 作 reference,
预测 old_control / old_svz_PR 的细胞身份及置信度.

输出:
  data/processed/svz_scnym.h5ad        (每细胞 identity_pred / identity_conf)
  results/scnym_identity_summary.csv   (每 cell_type x condition 平均置信度)
"""
import sys

import numpy as np
import os
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import scnym.api as sa

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
RAW = BASE + r"\data\processed\svz_annotated.h5ad"

print("UNLABELED_TOKEN =", sa.UNLABELED_TOKEN, flush=True)
config = dict(sa.CONFIGS["default"])
config.update({
    "groupby": "cell_type",
    "domain_groupby": "condition",
    "out_path": BASE + r"\data\processed\scnym_model",
    "key_added": "scNym",
    "trained_model": None,
    "model_weights": None,
    "split_number": 0,
    "search_number": 0,
    "save_freq": 100,
    "tensorboard": False,
})
os.makedirs(config["out_path"], exist_ok=True)

print("loading annotated data ...", flush=True)
A = sc.read_h5ad(RAW)

ref_mask = (A.obs["condition"] == "young_control").values
lab = A.obs["cell_type"].astype(str).values.copy()
lab[~ref_mask] = sa.UNLABELED_TOKEN
A.obs["cell_type"] = pd.Categorical(lab)

# HVG 子集降低 CPU 负担
sc.pp.highly_variable_genes(A, n_top_genes=4000)
A = A[:, A.var["highly_variable"]].copy()
print(f"subset: {A.shape}", flush=True)

# log-normalized
X = A.X
mx = X.data.max() if sp.issparse(X) else X.max()
if mx > 30:
    sc.pp.normalize_total(A, target_sum=1e4)
    sc.pp.log1p(A)

before_cols = set(A.obs.columns)
sa.scnym_train(A, config)
sa.scnym_predict(A, config)

new_cols = [c for c in A.obs.columns if c not in before_cols]
print("new obs columns:", new_cols, flush=True)
pred_col = [c for c in new_cols if "pred" in c.lower() and "conf" not in c.lower()][0]
conf_col = [c for c in new_cols if "conf" in c.lower()][0]

A.obs = A.obs.rename(columns={pred_col: "identity_pred", conf_col: "identity_conf"})
keep = ["cell_type", "condition", "lane", "age", "identity_pred", "identity_conf"]
A.obs = A.obs[keep]
A.write_h5ad(BASE + r"\data\processed\svz_scnym.h5ad")

q = A.obs[~ref_mask]
summ = (
    q.groupby(["cell_type", "condition"])["identity_conf"]
    .agg(["mean", "median", "count"])
    .round(4)
)
summ.to_csv(BASE + r"\results\scnym_identity_summary.csv")
print(summ, flush=True)
print("SCNYM DONE", flush=True)
