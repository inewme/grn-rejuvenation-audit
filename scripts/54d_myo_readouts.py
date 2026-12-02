# 54d_myo_readouts.py: measured identity readouts for the myo_msx1 experiment
# (independent of the GRN chain). Per source (AdipoA/LungMyo) x treatment:
# pasta, pseudobulk expr drift vs same-source Tg- baseline, per-cell drift,
# leiden-composition L2, and drift along dpt_pseudotime within Tg+ cells.
import warnings
warnings.simplefilter("ignore")
import os
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import scipy.sparse as sp

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
RESD = os.path.join(BASE, "results", "myo_validation")
os.makedirs(RESD, exist_ok=True)

obs = pd.read_csv(os.path.join(RESD, "myo_percell_obs.csv"), index_col=0)
A = sc.read_h5ad(os.path.join(BASE, "data", "raw", "GSE176206_myo_msx1.h5ad"))
A = A[obs.index.intersection(A.obs_names)]
A.obs = obs.loc[A.obs_names].copy()
A.obs["treatment"] = A.obs["sample_treatment"].astype(str)
A.obs["source"] = np.where(A.obs["sample"].astype(str).str.contains("LungMyo"), "LungMyo", "AdipoA")

# HVG space (small data, dense ok)
B = A.copy()
sc.pp.highly_variable_genes(B, n_top_genes=2000, flavor="seurat")
hv = B[:, B.var.highly_variable]
Xhvg = (hv.X.toarray() if sp.issparse(hv.X) else np.asarray(hv.X)).astype(np.float32)

def corr_drift(Xm, ref):
    Xc = Xm - Xm.mean(1, keepdims=True)
    rc = ref - ref.mean()
    return (Xc @ rc) / (np.sqrt((Xc ** 2).sum(1) * (rc ** 2).sum()) + 1e-12)

rows = []
for src in ["AdipoA", "LungMyo"]:
    msrc = (A.obs.source == src).values
    mb = msrc & (A.obs.treatment == "Tg-").values
    bl_hvg = Xhvg[mb].mean(0)
    for tr in ["Tg-", "Tg+"]:
        mg = msrc & (A.obs.treatment == tr).values
        if mg.sum() == 0:
            continue
        d_bulk = 1 - np.corrcoef(bl_hvg, Xhvg[mg].mean(0))[0, 1]
        d_cell = float(np.median(1 - corr_drift(Xhvg[mg], bl_hvg)))
        pa = A.obs.pastamouse.values[mg]
        rows.append(dict(source=src, treatment=tr, n=int(mg.sum()),
                         pasta_med=round(float(np.median(pa)), 2),
                         drift_bulk=round(float(d_bulk), 4),
                         drift_percell_med=round(d_cell, 4)))
summ = pd.DataFrame(rows)
summ.to_csv(os.path.join(RESD, "myo_outcome_summary.csv"), index=False)
print(summ.to_string(index=False), flush=True)

# composition L2 (leiden res 1.0 on all cells)
sc.pp.scale(B, max_value=10)
sc.tl.pca(B, n_comps=40, svd_solver="arpack")
sc.pp.neighbors(B, n_neighbors=30, n_pcs=40)
sc.tl.leiden(B, resolution=1.0, key_added="lk")
lk = B.obs["lk"].astype(str).values
comp_rows = []
for src in ["AdipoA", "LungMyo"]:
    msrc = (A.obs.source == src).values
    mb = msrc & (A.obs.treatment == "Tg-").values
    cb = np.bincount(lk[mb].astype(int)); pb = cb / cb.sum()
    for tr in ["Tg+", "Tg-"]:
        mg = msrc & (A.obs.treatment == tr).values
        cg = np.bincount(lk[mg].astype(int)); pg_ = cg / cg.sum()
        K = max(len(pb), len(pg_))
        L2 = float(np.sqrt(np.sum((np.pad(pb, K) - np.pad(pg_, K)) ** 2)))
        comp_rows.append(dict(source=src, treatment=tr, n=int(mg.sum()), compL2_vs_Tgneg=round(L2, 3)))
comp = pd.DataFrame(comp_rows)
comp.to_csv(os.path.join(RESD, "myo_composition.csv"), index=False)
print(comp.to_string(index=False), flush=True)

# trajectory along dpt within Tg+
traj_rows = []
for src in ["AdipoA", "LungMyo"]:
    msrc = (A.obs.source == src).values
    mb = msrc & (A.obs.treatment == "Tg-").values
    mi = msrc & (A.obs.treatment == "Tg+").values
    bl_hvg = Xhvg[mb].mean(0)
    vpt = A.obs.dpt_pseudotime.values[mi].astype(float)
    ok = np.isfinite(vpt)
    Xi = Xhvg[mi][ok]
    dcell = 1 - corr_drift(Xi, bl_hvg)
    bins = pd.qcut(vpt[ok], 4, labels=False, duplicates="drop")
    t = pd.DataFrame(dict(bin=bins, vpt=vpt[ok], drift=dcell,
                          pasta=A.obs.pastamouse.values[mi][ok]))
    s = t.groupby("bin").agg(n=("pasta", "size"), vpt=("vpt", "mean"),
                             drift_med=("drift", "median"), pasta_med=("pasta", "median")).reset_index()
    s["source"] = src
    traj_rows.append(s)
traj = pd.concat(traj_rows)
traj.to_csv(os.path.join(RESD, "myo_trajectory.csv"), index=False)
print(traj.to_string(index=False), flush=True)
print("MYO_READOUTS_DONE", flush=True)
