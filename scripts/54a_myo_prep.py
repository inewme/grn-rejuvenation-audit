# 54a_myo_prep.py: myo_msx1 GRN prep + measured identity readouts.
# Structure: all Aged; two sources (AdipoA 298/515, LungMyo 115/258 for Tg+/Tg-).
# GRN labels: baseline Tg- per source (netID_grn_myo). Prediction scope: identity
# axis only (no young baseline -> no aging-driver module; consistent with the
# registered back-validation design where predictions come from the baseline GRN).
import warnings
warnings.simplefilter("ignore")
import os, re
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import scipy.sparse as sp

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
OUTD = os.path.join(BASE, "data", "myo_grn")
RESD = os.path.join(BASE, "results", "myo_validation")
os.makedirs(OUTD, exist_ok=True); os.makedirs(RESD, exist_ok=True)
CYCLE = ["Mki67", "Top2a", "Pcna", "Mcm2", "Ube2c", "Ccnd1", "Birc5"]

import h5py
f = os.path.join(BASE, "data", "raw", "GSE176206_myo_msx1.h5ad")
with h5py.File(f, "r") as h:
    og = h["obs"]; cats_all = og["__categories"]
    idx_col = og.attrs.get("_index")
    idx_col = idx_col.decode() if isinstance(idx_col, bytes) else idx_col
    obs_names = [x.decode() if isinstance(x, bytes) else x for x in og[idx_col][:]]
    obs = pd.DataFrame(index=obs_names)
    for col in og.keys():
        if col in ("_index", "index", "__categories"):
            continue
        g = og[col]
        if col in cats_all:
            codes = (g[:] if isinstance(g, h5py.Dataset) else g["codes"][:]).astype(int)
            cats = [x.decode() if isinstance(x, bytes) else x for x in cats_all[col][:]]
            obs[col] = [cats[c] for c in codes]
        else:
            vals = g[:]
            try:
                obs[col] = [x.decode() if isinstance(x, bytes) else x for x in vals]
            except Exception:
                obs[col] = vals
    vg = h["var"]
    vidx = vg.attrs.get("_index"); vidx = vidx.decode() if isinstance(vidx, bytes) else vidx
    var_names = [x.decode() if isinstance(x, bytes) else x for x in vg[vidx][:]]
    Xd = h["X"][:].astype(np.float32)
A = ad.AnnData(X=sp.csr_matrix(Xd), obs=obs, var=pd.DataFrame(index=var_names))
print("loaded", A.shape, flush=True)

# QC
keep = np.ones(A.n_obs, bool)
if "n_counts" in A.obs: keep &= (A.obs.n_counts >= 500) & (A.obs.n_counts <= 60000)
if "n_genes" in A.obs: keep &= (A.obs.n_genes >= 200) & (A.obs.n_genes <= 7000)
if "perc_mito" in A.obs: keep &= (A.obs.perc_mito < 10)
A = A[keep].copy()
A.obs["source"] = np.where(A.obs["sample"].astype(str).str.contains("LungMyo"), "LungMyo", "AdipoA")
A.obs["treatment"] = A.obs["sample_treatment"].astype(str)
print("QC:", A.shape, "| sources:", A.obs.groupby(["source", "treatment"]).size().to_dict(), flush=True)

# pasta per cell
import pyaging as pg
feat = pd.read_csv(os.path.join(BASE, "data", "raw", "GSE224438", "GSM7022367_1_features.tsv.gz"),
                   sep="\t", header=None, names=["ens", "sym", "type"])
sym2ens = feat.drop_duplicates("sym").set_index("sym")["ens"]
ens = pd.Index(A.var_names.astype(str)).map(sym2ens)
m = np.asarray(ens.notna())
B = ad.AnnData(X=sp.csr_matrix(A.X[:, m]), obs=A.obs[["source", "treatment"]].copy())
B.obs_names = A.obs_names
B.var_names = pd.Index(ens[m])
pg.predict.predict_age(B, clock_names="pastamouse")
A.obs["pastamouse"] = B.obs["pastamouse"].values.astype(float)
A.obs.to_csv(os.path.join(RESD, "myo_percell_obs.csv"))
print("pasta done", flush=True)

rows = []
for src in ["AdipoA", "LungMyo"]:
    sub = A[A.obs.source == src]
    # gene filter + dedupe (30_roux_prep convention), on log-scale X as in Roux runs
    S = sp.csr_matrix(sub.X)
    n = S.shape[0]
    detect = np.asarray((S > 0).sum(axis=0)).ravel()
    k = detect >= max(3, int(0.03 * n))
    S, genes = S[:, k], np.array([str(g) for g in sub.var_names])[k]
    tmp = ad.AnnData(X=S.copy(), var=pd.DataFrame(index=genes))
    sc.pp.filter_genes(tmp, min_counts=10)
    S, genes = sp.csr_matrix(tmp.X), tmp.var_names.astype(str).to_numpy()
    base = np.array([re.sub(r"-\d+$", "", g) for g in genes])
    _, first = np.unique(base, return_index=True); first = np.sort(first)
    S, genes = S[:, first], base[first]
    cidx = [i for i, g in enumerate(genes) if g in CYCLE]
    cyc = np.asarray(S[:, cidx].mean(axis=1)).ravel() if cidx else np.zeros(n)
    root_i = int(np.argmin(cyc))
    for tr, tag in [("Tg-", "Tgneg"), ("Tg+", "Tgpos")]:
        mtr = (sub.obs.treatment == tr).values
        nn = int(mtr.sum())
        if nn < 60:
            print(f"skip {src} {tr}: n={nn}", flush=True); continue
        label = f"Myo_{src}_{tag}"
        fn = os.path.join(OUTD, f"{label}_cells.h5ad")
        Xs = S[mtr]
        obs_names = sub.obs_names.astype(str).to_numpy()[mtr]
        is_root = obs_names == sub.obs_names.astype(str).to_numpy()[root_i]
        Ob = pd.DataFrame(index=obs_names)
        Ob["root"] = is_root
        Ob["celltype"] = tr
        BB = ad.AnnData(X=Xs, obs=Ob, var=pd.DataFrame(index=genes))
        BB.obs_names = obs_names
        BB.write(fn)
        rows.append(dict(label=label, h5ad=fn, n_cells=nn,
                         root=obs_names[root_i] if is_root.any() else obs_names[0], skip=""))        print(label, "n=", nn, "genes=", Xs.shape[1], flush=True)

pd.DataFrame(rows).to_csv(os.path.join(OUTD, "manifest_myo.csv"), index=False)
print("manifest saved", len(rows), flush=True)
print("MYO_PREP_DONE", flush=True)
