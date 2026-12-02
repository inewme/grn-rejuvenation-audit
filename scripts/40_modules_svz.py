# -*- coding: utf-8 -*-
"""SVZ 模块划分 (研究计划 4.1): 衰老驱动模块 + 身份维持模块.

衰老驱动基因: 在衰老中上调 (old_ctrl > young) 且在重编程中下调 (PR < old_ctrl),
Gladyshev 反向基因策略, 分离 rejuvenation 相关调控而非泛 pluripotency 程序.
身份基因: 类型特异 marker (old_control 内 type vs rest, pseudobulk log2FC).
输出: results/modules_svz/<type>_modules.csv (gene, log2fc_age, log2fc_pr, log2fc_marker, module)
"""
import warnings
warnings.simplefilter("ignore")
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
OUT = f"{BASE}\\results\\modules_svz"
import os; os.makedirs(OUT, exist_ok=True)

TYPES = ["Astrocyte_qNSC", "OPC", "Oligodendrocyte", "Microglia",
         "Neuroblast", "Endothelial", "Cycling"]
A = sc.read_h5ad(f"{BASE}\\data\\processed\\svz_annotated.h5ad")
X = sp.csr_matrix(A.raw.X) if A.raw is not None else sp.csr_matrix(A.X)
genes = np.asarray(A.raw.var_names if A.raw is not None else A.var_names).astype(str)
ct = A.obs["cell_type"].astype(str).to_numpy()
cond = A.obs["condition"].astype(str).to_numpy()
print("conditions:", pd.Series(cond).value_counts().to_dict(), flush=True)

# 全局 pseudobulk (类型 x 条件 sums), 一次性矩阵运算, 避免 OOM
groups = pd.Series(list(zip(ct, cond)))
uniq = groups.unique()
pb = {}
for g in uniq:
    sel = np.where(groups == g)[0]
    pb[g] = np.asarray(X[sel].sum(axis=0)).ravel()
# type vs rest (仅 old_control 内)
old_mask = cond == "old_control"
rows = []
for ty in TYPES:
    def get(c):
        k = (ty, c)
        return pb[k] if k in pb else None
    y, o, p = get("young_control"), get("old_control"), get("old_svz_PR")
    if y is None or o is None or p is None:
        print(f"SKIP {ty}: missing condition"); continue
    lfc_age = np.log2((o + 1) / (y + 1))
    lfc_pr = np.log2((p + 1) / (o + 1))
    rest = np.zeros_like(o)
    other_types = [t for t in TYPES if t != ty]
    for t2 in other_types:
        k2 = (t2, "old_control")
        if k2 in pb:
            rest += pb[k2]
    sel_ty = np.where((ct == ty) & old_mask)[0]
    n_ty, n_rest = len(sel_ty), max(int(old_mask.sum()) - len(sel_ty), 1)
    lfc_marker = np.log2((o / max(n_ty, 1) + 1) / (rest / n_rest + 1))
    aging = (lfc_age > 0.5) & (lfc_pr < -0.25)
    marker = lfc_marker > 1.0
    df = pd.DataFrame({"gene": genes, "log2fc_age": lfc_age, "log2fc_pr": lfc_pr,
                       "log2fc_marker": lfc_marker})
    df["module"] = np.where(aging, "aging_driver",
                    np.where(marker, "identity", ""))
    df = df[df["module"] != ""]
    df.to_csv(f"{OUT}\\{ty}_modules.csv", index=False)
    rows.append({"type": ty, "n_aging_driver": int(aging.sum()),
                 "n_identity": int(marker.sum()),
                 "n_both": int((aging & marker).sum())})
    print(f"{ty}: aging_driver={aging.sum()} identity={marker.sum()} both={(aging & marker).sum()}", flush=True)

pd.DataFrame(rows).to_csv(f"{OUT}\\modules_summary.csv", index=False)
print("MODULES_DONE", flush=True)
