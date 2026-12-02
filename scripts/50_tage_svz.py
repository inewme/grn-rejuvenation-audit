# 50_tage_svz.py: CLOCK ROBUSTNESS -- second transcriptomic clock (tAge, Tyshkovskiy 2026,
# Gladyshev-lab cohort clock; pyaging "tage") on SVZ pseudobulk raw counts.
# tAge is cohort-relative and designed for bulk samples: we use 7 cell types x 3 conditions
# = 21 pseudobulk samples, reference group = young_control. Compare within-type rejuvenation
# fraction ordering against the pastamouse results.
# Run with HF_ENDPOINT=https://hf-mirror.com (no-proxy mirror).
import os
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp
from scipy.stats import spearmanr

import h5py

A = ad.read_h5ad(os.path.join("data", "processed", "svz_annotated.h5ad"), backed="r")
VALID = ["Astrocyte_qNSC", "OPC", "Oligodendrocyte", "Microglia",
         "Neuroblast", "Endothelial", "Cycling"]
obs = A.obs.copy()
full_ct = obs["cell_type"].astype(str)
VALID = ["Astrocyte_qNSC", "OPC", "Oligodendrocyte", "Microglia",
         "Neuroblast", "Endothelial", "Cycling"]
keep_rows = full_ct.isin(VALID).values
var_names = pd.Index(A.var_names)
groups = sorted((obs["cell_type"].astype(str) + "|" + obs["condition"].astype(str))[keep_rows].unique())
# group id per FULL h5 row; -1 marks rows excluded (non-analyzed types)
key_full = obs["cell_type"].astype(str) + "|" + obs["condition"].astype(str)
gmap = {g: i for i, g in enumerate(groups)}
gids = key_full.map(gmap).fillna(-1).astype(np.int64).values
n_groups = len(groups)
# chunked pseudobulk accumulation (avoid loading the full counts layer)
h5 = h5py.File(os.path.join("data", "processed", "svz_annotated.h5ad"), "r")
cg = h5["layers"]["counts"]
n_obs, n_var = cg.attrs["shape"]
indptr = cg["indptr"][:]
Xb = np.zeros((n_groups, n_var), dtype=np.float64)
CHUNK = 2000
from scipy.sparse import csr_matrix
for s in range(0, n_obs, CHUNK):
    e = min(s + CHUNK, n_obs)
    d = cg["data"][indptr[s]:indptr[e]].astype(np.float64)
    ii = cg["indices"][indptr[s]:indptr[e]]
    blk = csr_matrix((d, ii, indptr[s:e + 1] - indptr[s]), shape=(e - s, n_var))
    sel = np.where(gids[s:e] >= 0)[0]
    if len(sel) == 0:
        continue
    blks = blk[sel]
    G = sp.csr_matrix((np.ones(len(sel)), (np.arange(len(sel)), gids[s:e][sel])),
                      shape=(len(sel), n_groups))
    Xb += (G.T @ blks).toarray()
h5.close()

B = ad.AnnData(X=sp.csr_matrix(Xb), var=pd.DataFrame(index=var_names))
B.obs_names = groups
B.obs["cell_type"] = [g.split("|")[0] for g in groups]
B.obs["condition"] = [g.split("|")[1] for g in groups]
B.obs["tage_reference_group"] = (B.obs.condition == "young_control").astype(int).values

import pyaging as pg
pg.predict.predict_age(B, clock_names=["tage"])
ages = B.obs["tage"].astype(float)

res = []
for ty in sorted(B.obs.cell_type.unique()):
    sub = B.obs[B.obs.cell_type == ty]
    y = float(sub[sub.condition == "young_control"]["tage"].iloc[0])
    o = float(sub[sub.condition == "old_control"]["tage"].iloc[0])
    p = float(sub[sub.condition == "old_svz_PR"]["tage"].iloc[0])
    denom = (o - y)
    res.append(dict(cell_type=ty, tage_young=round(y, 3), tage_old=round(o, 3),
                    tage_PR=round(p, 3),
                    PR_younger=bool(p < o),
                    rejuvenation_frac_tage=round((o - p) / denom, 3) if denom != 0 else np.nan))
out = pd.DataFrame(res)
# validity rules mirroring the pasta summary: analyzed types only + span filter
VALID = ["Astrocyte_qNSC", "OPC", "Oligodendrocyte", "Microglia",
         "Neuroblast", "Endothelial", "Cycling"]
out["span"] = (out.tage_old - out.tage_young).round(3)
out["valid"] = out.cell_type.isin(VALID) & (out["span"].abs() >= 1.0)
out.to_csv(os.path.join("results", "svz_tage_summary.csv"), index=False)
v = out[out.valid]
print("valid subset (analyzed types, |old-young span| >= 1):")
print(v.to_string(index=False), flush=True)
try:
    pa = pd.read_csv(os.path.join("results", "svz_pasta_summary_valid.csv"))
    m = v.merge(pa[["cell_type", "rejuvenation_frac"]], on="cell_type", how="inner")
    if len(m) >= 5:
        rho, pv = spearmanr(m.rejuvenation_frac, m.rejuvenation_frac_tage)
        print(f"Spearman(pasta_rejuv, tAge_rejuv) on valid n={len(m)}: "
              f"rho={rho:.3f} p={pv:.3f}", flush=True)
        agree = ((m.rejuvenation_frac > 0.3) == (m.rejuvenation_frac_tage > 0.3)).mean()
        print(f"high/low rejuvenation agreement: {agree:.2f}", flush=True)
except Exception as e:
    print("pasta merge skipped:", e, flush=True)
print(out.to_string(index=False), flush=True)
print("TAGE_SVZ_DONE", flush=True)
