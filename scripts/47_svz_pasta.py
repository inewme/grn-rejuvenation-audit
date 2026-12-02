# 47_svz_pasta.py: transcriptome-age (pastamouse clock via pyaging) on SVZ annotated data.
# Per cell_type x condition median age -> PR rejuvenation fraction = (old - PR)/(old - young).
# Output: results/svz_pasta.csv (per-cell) + results/svz_pasta_summary.csv
import warnings
warnings.simplefilter("ignore")
import os
import numpy as np
import pandas as pd
import anndata as ad
import pyaging as pg
import scipy.sparse as sp

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
A = ad.read_h5ad(os.path.join(BASE, "data", "processed", "svz_annotated.h5ad"))
print("loaded", A.shape, list(A.obs["condition"].unique()), flush=True)

# clock features are Ensembl IDs -> map symbols via 10x features.tsv (same reference genome)
import gzip
import pandas as pd
feat = pd.read_csv(os.path.join(BASE, "data", "raw", "GSE224438", "GSM7022367_1_features.tsv.gz"),
                   sep="\t", header=None, names=["ens", "sym", "type"])
sym2ens = feat.drop_duplicates("sym").set_index("sym")["ens"]
ens = A.var_names.map(sym2ens)
print("mapped", ens.notna().sum(), "/", A.n_vars, "genes", flush=True)
keep = ens.notna()          # Index.notna() -> ndarray
A = A[:, keep].copy()
A.var_names = pd.Index(ens[keep])

X = A.X
B = ad.AnnData(X=sp.csr_matrix(X), obs=A.obs[["condition", "cell_type"]].copy())
B.obs_names = A.obs_names
B.var_names = A.var_names
pg.predict.predict_age(B, clock_names="pastamouse")
A.obs["pastamouse"] = B.obs["pastamouse"].values
A.obs[["condition", "cell_type", "pastamouse"]].to_csv(
    os.path.join(BASE, "results", "svz_pasta.csv"))

obs = A.obs.copy()
med = obs.groupby(["cell_type", "condition"])["pastamouse"].median().round(3)
piv = obs.pivot_table(index="cell_type", columns="condition",
                      values="pastamouse", aggfunc="median")
rows = []
for ty in piv.index:
    if all(c in piv.columns for c in ["young_control", "old_control", "old_svz_PR"]):
        y, o, p = piv.loc[ty, ["young_control", "old_control", "old_svz_PR"]]
        denom = (o - y)
        rows.append({"cell_type": ty, "young": float(y), "old": float(o), "PR": float(p),
                     "PR_younger_than_old": bool(p < o),
                     "rejuvenation_frac": round(float((o - p) / denom), 3) if denom != 0 else np.nan})
s = pd.DataFrame(rows).sort_values("rejuvenation_frac", ascending=False)
s.to_csv(os.path.join(BASE, "results", "svz_pasta_summary.csv"), index=False)
print(med.to_string(), flush=True)
print("\n== per-type rejuvenation (PR vs old, normalized to young-old span) ==")
print(s.to_string(index=False), flush=True)
print("SVZ_PASTA_DONE", flush=True)
