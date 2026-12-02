# -*- coding: utf-8 -*-
"""scNym predict-only: 加载已训练模型, 对全部细胞输出身份预测+置信度.
预处理必须与 08 脚本完全一致 (同样 HVG/log).
"""
import warnings
warnings.simplefilter("ignore")
import os

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import scnym.api as sa

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
RAW = BASE + r"\data\processed\svz_annotated.h5ad"
MODEL_DIR = BASE + r"\data\processed\scnym_model"

config = dict(sa.CONFIGS["default"])
config.update({
    "groupby": "cell_type",
    "domain_groupby": "condition",
    "out_path": MODEL_DIR,
    "key_added": "scNym",
    "trained_model": MODEL_DIR,  # 目录: 含 scnym_train_results.pkl + 权重
    "tensorboard": False,
})

print("rebuilding input (same as training) ...", flush=True)
A = sc.read_h5ad(RAW)
ref_mask = (A.obs["condition"] == "young_control").values
lab = A.obs["cell_type"].astype(str).values.copy()
lab[~ref_mask] = sa.UNLABELED_TOKEN
A.obs["cell_type"] = pd.Categorical(lab)

sc.pp.highly_variable_genes(A, n_top_genes=4000)
A = A[:, A.var["highly_variable"]].copy()
X = A.X
mx = X.data.max() if sp.issparse(X) else X.max()
if mx > 30:
    sc.pp.normalize_total(A, target_sum=1e4)
    sc.pp.log1p(A)
print(f"subset: {A.shape}", flush=True)

sa.scnym_predict(A, config)

print("obs columns after predict:", list(A.obs.columns), flush=True)
print("obsm keys:", list(A.obsm.keys()), flush=True)
A.write_h5ad(BASE + r"\data\processed\svz_scnym.h5ad")

# 汇总: query 组 (old) 的置信度对比
conf_col = [c for c in A.obs.columns if "scNym" in c and c != "scNym_pred"] or None
print("candidate conf columns:", conf_col, flush=True)
q = A.obs[~ref_mask]
num_cols = q.select_dtypes(include=[np.number]).columns
print("numeric new cols:", list(num_cols), flush=True)
summ = q.groupby(["cell_type", "condition"])[list(num_cols)].mean().round(4)
summ.to_csv(BASE + r"\results\scnym_identity_summary.csv")
print(summ, flush=True)
print("SCNYM PREDICT DONE", flush=True)
