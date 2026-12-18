# -*- coding: utf-8 -*-
"""上游调控子推断 (研究计划 4.1 "模块基因及其上游调控子"): TF x 模块基因表达相关.

GRN 是 TF x TF 骨架; 模块基因(多为非 TF)的上游调控子用表达相关推断:
spearman(log1p counts) |rho|>=0.3, 每基因取 top-k=5 TF -> 模块调控边 (regulator, gene, rho)
输出: results/modules_svz/<type>_module_tf_edges.csv
"""
import warnings
warnings.simplefilter("ignore")
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import spearmanr
import os

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
OUT = f"{BASE}\\results\\modules_svz"
TYPES = ["Astrocyte_qNSC", "OPC", "Oligodendrocyte", "Microglia",
         "Neuroblast", "Endothelial", "Cycling"]
TF = pd.read_csv(f"{BASE}\\tools\\NetID_package\\vignettes\\mouse-tfs.csv", header=0)
tf_set = set(TF.iloc[:, 0].astype(str))

A = sc.read_h5ad(f"{BASE}\\data\\processed\\svz_annotated.h5ad")
X = sp.csr_matrix(A.raw.X) if A.raw is not None else sp.csr_matrix(A.X)
genes = np.asarray(A.raw.var_names if A.raw is not None else A.var_names).astype(str)
ct = A.obs["cell_type"].astype(str).to_numpy()

for ty in TYPES:
    mod = pd.read_csv(f"{OUT}\\{ty}_modules.csv")
    mod_genes = mod["gene"].to_numpy()
    mod_names = mod["module"].to_numpy()
    tf_idx = np.array([i for i, g in enumerate(genes) if g in tf_set])
    mod_idx = np.array([np.where(genes == g)[0][0] for g in mod_genes if (genes == g).any()])
    mod_keep = np.array([g for g in mod_genes if (genes == g).any()])
    mod_mod = np.array([m for g, m in zip(mod_genes, mod_names) if (genes == g).any()])
    sel = np.where(ct == ty)[0]
    sub = X[sel].toarray().astype(np.float32)
    sub = np.log1p(sub)
    tf_mat = sub[:, tf_idx]                      # cells x TFs
    md_mat = sub[:, mod_idx]                     # cells x module genes
    tfs = genes[tf_idx]
    # spearman 秩相关 (矩阵化: 先转秩)
    from scipy.stats import rankdata
    r_tf = np.apply_along_axis(rankdata, 0, tf_mat)
    r_md = np.apply_along_axis(rankdata, 0, md_mat)
    r_tf = (r_tf - r_tf.mean(0)) / (r_tf.std(0) + 1e-9)
    r_md = (r_md - r_md.mean(0)) / (r_md.std(0) + 1e-9)
    corr = (r_md.T @ r_tf) / r_tf.shape[0]       # module genes x TFs
    abs_c = np.abs(corr)
    rows = []
    for j, (g, mname) in enumerate(zip(mod_keep, mod_mod)):
        cand = np.where(abs_c[j] >= 0.3)[0]
        cand = cand[tfs[cand] != g]  # exclude self-pairs: a module gene that is
        # itself a TF correlates rho = 1 with itself by construction, seeding
        # trivial self-loops into the propagation graph and inflating the
        # module-member TF's own master-regulator/propagation score
        if len(cand) == 0:
            continue
        top = cand[np.argsort(-abs_c[j, cand])][:5]
        for t in top:
            rows.append({"module_gene": g, "module": mname,
                         "regulator": tfs[t], "rho": float(corr[j, t])})
    df = pd.DataFrame(rows)
    df.to_csv(f"{OUT}\\{ty}_module_tf_edges.csv", index=False)
    print(f"{ty}: module genes={len(mod_keep)}, edges={len(df)}, "
          f"unique regs={df['regulator'].nunique() if len(df) else 0}", flush=True)

print("MODULE_TF_EDGES_DONE", flush=True)
