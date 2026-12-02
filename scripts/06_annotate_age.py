# -*- coding: utf-8 -*-
"""SVZ 细胞类型注释 + pastamouse 年龄评分（数据质量 go/no-go 验证）"""
import warnings
warnings.simplefilter("ignore")
import scanpy as sc
import pandas as pd
import anndata as ad

F = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo\data\processed\svz_annotated.h5ad"
A = sc.read_h5ad(F)

MAP = {
    "0": "Microglia", "1": "Microglia", "2": "Microglia", "14": "Microglia", "16": "Microglia",
    "3": "Cycling", "4": "Neuroblast", "5": "Astrocyte_qNSC", "12": "Astrocyte_qNSC",
    "6": "Immune_other", "7": "T_cell", "8": "Neuron", "21": "Neuron",
    "9": "Pericyte", "10": "Oligodendrocyte", "17": "Oligodendrocyte", "11": "OPC",
    "13": "Endothelial", "15": "Endothelial", "18": "Neutrophil", "19": "ChoroidPlexus",
    "20": "LowQuality",
}
A.obs["cell_type"] = A.obs["leiden"].astype(str).map(MAP).fillna("Unknown")
print(A.obs.groupby(["cell_type", "condition"]).size().unstack(fill_value=0), flush=True)

# pastamouse 年龄评分（用原始 counts 层；时钟特征是 Ensembl ID，需映射）
import gzip
sym2ens = {}
for l in gzip.open(r"D:\code\bioinformatics\yinguojiyintiaokongwangluo\data\raw\GSE224438\GSM7022371_3-1_features.tsv.gz", "rt"):
    parts = l.strip().split("\t")
    if len(parts) >= 2 and parts[0].startswith("ENSMUSG") and parts[1] not in sym2ens:
        sym2ens[parts[1]] = parts[0]
B = A.copy()
B.X = B.layers["counts"]
B.var_names = [sym2ens.get(g, g) for g in B.var_names]
import pyaging as pg
pg.predict.predict_age(B, clock_names="pastamouse")
A.obs["pastamouse"] = B.obs["pastamouse"].values

summ = A.obs.groupby("condition")["pastamouse"].agg(["median", "mean", "count"])
print("\n== pastamouse 年龄评分（go/no-go 检验: young < PR < old?）==")
print(summ, flush=True)

# 分细胞类型 x 条件（核心细胞类型）
for ct in ["Astrocyte_qNSC", "Neuroblast", "Oligodendrocyte", "OPC", "Microglia", "Endothelial"]:
    sub = A.obs[A.obs["cell_type"] == ct]
    if len(sub) > 30:
        print(f"\n[{ct}] n={len(sub)}")
        print(sub.groupby("condition")["pastamouse"].median(), flush=True)

A.write_h5ad(F, compression="gzip")
print("\nsaved.", flush=True)
