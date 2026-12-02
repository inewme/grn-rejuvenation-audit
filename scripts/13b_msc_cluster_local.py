# 13b_msc_cluster_local.py: msc_screen self-clustering locally (memory-conscious).
# Kernel v1-v3 failed on unreliable NCBI download; file is local already.
# 10021 x 19321 -> HVG3000 -> PCA -> leiden(0.6/1.0) -> composition axis vs NT.
# Output: results/msc_identity_composition_local.csv + cell_clusters csv
import warnings
warnings.simplefilter("ignore")
import os
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
h5 = os.path.join(BASE, "data", "raw", "GSE176206_msc_screen.h5ad")

A = sc.read_h5ad(h5)
print("loaded", A.shape, "X type:", type(A.X).__name__, flush=True)
if not sp.issparse(A.X):
    A.X = sp.csr_matrix(A.X.astype(np.float32))
mx = A.X.data.max()
if mx > 30:
    sc.pp.normalize_total(A, target_sum=1e4)
    sc.pp.log1p(A)
print("normalized", flush=True)

# dedup genes by gene_id
gid = next((c for c in ["gene_id", "gene_id-0"] if c in A.var.columns), None)
ids = A.var[gid].astype(str).values if gid else A.var_names.astype(str)
keep = ~pd.Series(ids).duplicated().values
A = A[:, keep]
A.var_names = pd.Index([str(v).rsplit("-", 1)[0] if str(v).rsplit("-", 1)[-1] in ("0", "1") else str(v)
                        for v in A.var_names])
print("genes ->", A.n_vars, flush=True)

sc.pp.highly_variable_genes(A, n_top_genes=3000, flavor="cell_ranger", subset=True)
print("HVG ->", A.n_vars, flush=True)
sc.pp.scale(A, max_value=10)
sc.tl.pca(A, n_comps=50, svd_solver="arpack")
sc.pp.neighbors(A, n_neighbors=30, n_pcs=30)
for res in (0.6, 1.0):
    sc.tl.leiden(A, resolution=res, key_added=f"leiden_{res}", flavor="igraph", n_iterations=2)
print("clustered:", {c: A.obs[c].nunique() for c in A.obs.columns if c.startswith("leiden")}, flush=True)

meta = A.obs[["age", "combination_short"] + [c for c in A.obs.columns if c.startswith("leiden")]]
meta.to_csv(os.path.join(BASE, "results", "msc_screen_cell_clusters.csv"))
print("cell clusters saved", flush=True)

rows = []
for age in meta["age"].astype(str).unique():
    sub = meta[meta["age"].astype(str) == age]
    for res in (0.6, 1.0):
        cl = f"leiden_{res}"
        ct = pd.crosstab(sub[cl].astype(str), sub["combination_short"])
        if "NT" not in ct.columns:
            continue
        nt_prop = (ct["NT"] / ct["NT"].sum()).reindex(ct.index)
        for cb in ct.columns:
            if cb == "NT":
                continue
            cb_prop = (ct[cb] / ct[cb].sum()).reindex(ct.index)
            lfe = np.log2((cb_prop + 1e-4) / (nt_prop + 1e-4))
            rows.append({"dataset": "msc_screen", "age": age, "combination": cb, "leiden_res": res,
                         "n": int(ct[cb].sum()),
                         "composition_L2": round(float(np.sqrt(((cb_prop - nt_prop) ** 2).sum())), 4),
                         "max_lfe_cluster": lfe.idxmax(), "max_lfe": round(float(lfe.max()), 3),
                         "min_lfe_cluster": lfe.idxmin(), "min_lfe": round(float(lfe.min()), 3)})
df = pd.DataFrame(rows)
df.to_csv(os.path.join(BASE, "results", "msc_identity_composition_local.csv"), index=False)
aged = df[(df.age == "Aged") & (df.combination != "NT")]
print(aged.sort_values("composition_L2", ascending=False).to_string(index=False), flush=True)

# robustness: composition-based identity axis vs expression-correlation version,
# and vs framework-predicted identity influence
try:
    gt = pd.read_csv(os.path.join(BASE, "results", "roux_ground_truth.csv"))
    g = gt[gt.dataset == "msc_screen"].set_index("combination")["identity_drift_aged"]
    for res in (0.6, 1.0):
        d = aged[aged.leiden_res == res].set_index("combination")["composition_L2"]
        common = d.index.intersection(g.index)
        from scipy.stats import spearmanr
        rho, pp = spearmanr(d[common], g[common])
        print(f"composition_L2 vs expr identity_drift (res {res}): rho={rho:.3f} p={pp:.3f} n={len(common)}", flush=True)
    pv = pd.read_csv(os.path.join(BASE, "results", "roux_validation", "all_predictions.csv"))
    pv = pv[pv.dataset == "msc_screen"].set_index("combination")["drift_mag"]
    for res in (0.6, 1.0):
        d = aged[aged.leiden_res == res].set_index("combination")["composition_L2"]
        common = d.index.intersection(pv.index)
        from scipy.stats import spearmanr
        rho, pp = spearmanr(d[common], pv[common])
        print(f"framework drift_mag vs composition_L2 (res {res}): rho={rho:.3f} p={pp:.3f} n={len(common)}", flush=True)
except Exception as e:
    print("robustness check skipped:", e, flush=True)
print("MSC_CLUSTER_LOCAL_DONE", flush=True)
