# -*- coding: utf-8 -*-
"""GSE224438 (Xu et al. Nat Aging 2024, SVZ + OSKM) QC 概览
逐样本读取 10x mtx，统计细胞数、基因数、counts 中位数、线粒体比例等。
输出: results/qc_gse224438_summary.csv
"""
import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio

RAW = Path(r"D:\code\bioinformatics\yinguojiyintiaokongwangluo\data\raw\GSE224438")
OUT = Path(r"D:\code\bioinformatics\yinguojiyintiaokongwangluo\results")
OUT.mkdir(parents=True, exist_ok=True)

rows = []
for bc_file in sorted(RAW.glob("*_barcodes.tsv.gz")):
    stem = bc_file.name[: -len("_barcodes.tsv.gz")]
    mtx_file = RAW / f"{stem}_matrix.mtx.gz"
    feat_file = RAW / f"{stem}_features.tsv.gz"

    bc = [l.strip() for l in gzip.open(bc_file, "rt")]
    feat = pd.read_csv(feat_file, sep="\t", header=None)
    m = sio.mmread(mtx_file)  # genes x cells
    X = m.tocsr()

    # 线粒体基因比例
    feats = feat.iloc[:, 1].astype(str).values if feat.shape[1] > 1 else feat.iloc[:, 0].astype(str).values
    mt_mask = np.array([bool(re.match(r"^mt-", g, flags=re.I)) for g in feats])
    totals = np.asarray(X.sum(axis=0)).ravel()
    mt_frac = (np.asarray(X[mt_mask].sum(axis=0)).ravel() / np.maximum(totals, 1)) if mt_mask.any() else np.zeros_like(totals)

    genes_per_cell = np.diff(X.indptr) if X.shape[0] == X.shape[0] else None
    # mtx 是 genes x cells: 每个细胞的非零基因数 = 列的非零数
    nnz_per_cell = np.asarray((X > 0).sum(axis=0)).ravel()

    rows.append({
        "sample": stem,
        "n_cells": X.shape[1],
        "n_genes_detected": X.shape[0],
        "median_counts": float(np.median(totals)),
        "median_genes": float(np.median(nnz_per_cell)),
        "median_mt_frac": float(np.median(mt_frac)),
        "p90_mt_frac": float(np.percentile(mt_frac, 90)),
    })
    print(rows[-1], flush=True)

df = pd.DataFrame(rows)
df.to_csv(OUT / "qc_gse224438_summary.csv", index=False)
print("\n== 汇总 ==")
print(df.to_string(index=False))
