# -*- coding: utf-8 -*-
"""GSE224438 SVZ-targeted 实验预处理
- 读取 6 个 SVZ lane（跳过 whole-body 4 lane，因其无法解复用）
- 转基因特征（rtTA/OSKM/A2A,P2A,T2A/Cre/NeoR）单独保存到 obs，不进基因矩阵
- QC: counts 500-60000, genes 200-7000, mt<10%
- 按 lane 贴处理组标签并合并保存
输出: data/processed/svz_qc.h5ad + QC 统计表
"""
import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp
import anndata as ad

RAW = Path(r"D:\code\bioinformatics\yinguojiyintiaokongwangluo\data\raw\GSE224438")
OUT = Path(r"D:\code\bioinformatics\yinguojiyintiaokongwangluo\data\processed")
OUT.mkdir(parents=True, exist_ok=True)

# lane -> 处理组（依据 GSM 元数据，2026-11-29 确认）
LANE_CONDITION = {
    "GSM7022371_3-1": "young_control",
    "GSM7022374_3-4": "young_control",
    "GSM7022372_3-2": "old_control",
    "GSM7022375_3-5": "old_control",
    "GSM7022373_3-3": "old_svz_PR",
    "GSM7022376_3-6": "old_svz_PR",
}

TRANS_PAT = re.compile(
    r"^(rtTA-IRES-EGFP|M2rtTAADDGENE20342FULL|FUW-M2rtTA.fulllength|"
    r"A2A|P2A|T2A|E2A|Cre|NeoR)$", re.I)

adatas = []
qc_rows = []
for lane, cond in LANE_CONDITION.items():
    bc_file = RAW / f"{lane}_barcodes.tsv.gz"
    feat_file = RAW / f"{lane}_features.tsv.gz"
    mtx_file = RAW / f"{lane}_matrix.mtx.gz"

    bc = [l.strip() for l in gzip.open(bc_file, "rt")]
    feat = pd.read_csv(feat_file, sep="\t", header=None, names=["ens", "sym", "type"])
    m = sp.csr_matrix(sio.mmread(mtx_file).T)  # cells x genes

    is_trans = feat["sym"].astype(str).str.match(TRANS_PAT).values
    trans = pd.DataFrame(
        m[:, is_trans].toarray(),
        index=[f"{lane}:{b}" for b in bc],
        columns=[f"transgene_{s}" for s in feat.loc[is_trans, "sym"]],
    )

    X = m[:, ~is_trans]
    genes = feat.loc[~is_trans, "sym"].astype(str).values
    X = sp.csr_matrix(X)
    # 去重基因名（取总和）：一次性稀疏聚合矩阵
    uniq, inv = np.unique(genes, return_inverse=True)
    agg = sp.csr_matrix((np.ones(len(inv)), (np.arange(len(inv)), inv)),
                        shape=(len(genes), len(uniq)))
    X = sp.csr_matrix(X @ agg)

    A = ad.AnnData(X=X, obs=pd.DataFrame(index=[f"{lane}:{b}" for b in bc]),
                   var=pd.DataFrame(index=uniq))
    A.obs["lane"] = lane
    A.obs["condition"] = cond
    A.obsm["transgene"] = trans.loc[A.obs_names]

    # QC
    totals = np.asarray(A.X.sum(axis=1)).ravel()
    nnz = np.asarray((A.X > 0).sum(axis=1)).ravel()
    mt_mask = pd.Series(A.var_names).str.match(r"(?i)^mt-").values
    mt_frac = np.asarray(A.X[:, mt_mask].sum(axis=1)).ravel() / np.maximum(totals, 1)
    A.obs["total_counts"] = totals
    A.obs["n_genes"] = nnz
    A.obs["mt_frac"] = mt_frac
    qc_rows.append(pd.DataFrame({
        "lane": lane, "condition": cond, "n_raw": A.n_obs,
        "pass": (totals >= 500) & (totals <= 60000) & (nnz >= 200) & (nnz <= 7000) & (mt_frac < 0.10),
    }))

    adatas.append(A)
    print(f"{lane} ({cond}): {A.n_obs} cells", flush=True)

merged = ad.concat(adatas, axis=0, join="outer", merge="same")
merged.X = sp.csr_matrix(merged.X)
print("merged:", merged.shape, flush=True)

merged = merged[merged.obs["mt_frac"] < 0.10]
merged = merged[(merged.obs["total_counts"] >= 500) & (merged.obs["total_counts"] <= 60000)]
merged = merged[(merged.obs["n_genes"] >= 200) & (merged.obs["n_genes"] <= 7000)]
print("after QC:", merged.shape, flush=True)
print(merged.obs.groupby("condition").size(), flush=True)

merged.write_h5ad(OUT / "svz_qc.h5ad", compression="gzip")
qc = pd.concat(qc_rows)
qc.to_csv(r"D:\code\bioinformatics\yinguojiyintiaokongwangluo\results\qc_svz_filter.csv", index=False)
print("saved.", flush=True)
