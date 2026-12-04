# 61_partial_correlation_size.py: reviewer round-6 M7/S2.
# Conditional (increment) test for the core claim "predicted drift adds no
# information beyond combination size":
#   (1) partial Spearman of predicted drift vs each identity readout, controlling
#       for combination size (rank-space partial correlation);
#   (2) nested-model comparison: Spearman rank regression y ~ size (model 1) vs
#       y ~ size + drift (model 2), Delta-R^2 tested by Freedman-Lane permutation
#       (permute residuals of drift_rank on size_rank; 10,000 permutations).
# Input : results/roux_scnym/identity_axis_combos.csv (script 43 products)
# Output: results/roux_scnym/partial_correlation_size.csv
import warnings
warnings.simplefilter("ignore")
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, rankdata

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
N_PERM = 10000
rng = np.random.default_rng(42)

c = pd.read_csv(os.path.join(BASE, "results", "roux_scnym", "identity_axis_combos.csv"))
c["n_factors"] = c["combination"].str.len()
readouts = ["readout_expr", "readout_scnym", "readout_comp"]

def rank_partial_rho(x, z, y):
    """Partial Spearman of x vs y controlling z, via rank-space Pearson partial."""
    rx, rz, ry = rankdata(x), rankdata(z), rankdata(y)
    r_xy = np.corrcoef(rx, ry)[0, 1]
    r_xz = np.corrcoef(rx, rz)[0, 1]
    r_zy = np.corrcoef(rz, ry)[0, 1]
    den = np.sqrt((1 - r_xz ** 2) * (1 - r_zy ** 2))
    if den <= 1e-12:
        return np.nan
    return (r_xy - r_xz * r_zy) / den

def nested_delta_r2(size_r, drift_r, y_r):
    """Delta-R^2 between rank regressions y ~ size and y ~ size + drift."""
    X1 = np.column_stack([np.ones_like(size_r), size_r])
    X2 = np.column_stack([np.ones_like(size_r), size_r, drift_r])
    def r2(X):
        beta, *_ = np.linalg.lstsq(X, y_r, rcond=None)
        resid = y_r - X @ beta
        ss_res = float(resid @ resid)
        ss_tot = float(((y_r - y_r.mean()) ** 2).sum())
        return 1 - ss_res / ss_tot if ss_tot > 0 else np.nan
    return r2(X2) - r2(X1)

rows = []
for ds, g in c.groupby("dataset"):
    size = g["n_factors"].values.astype(float)
    drift = g["drift_mag"].values.astype(float)
    size_r, drift_r = rankdata(size), rankdata(drift)
    # Freedman-Lane residual basis: drift_rank ~ size_rank residuals
    Xz = np.column_stack([np.ones_like(size_r), size_r])
    beta, *_ = np.linalg.lstsq(Xz, drift_r, rcond=None)
    resid = drift_r - Xz @ beta
    for r in readouts:
        y = g[r].values.astype(float)
        y_r = rankdata(y)
        rho_part = rank_partial_rho(drift, size, y)
        # permutation null for partial rho: permute drift residuals
        null_part = []
        null_d2 = []
        d2_obs = nested_delta_r2(size_r, drift_r, y_r)
        for _ in range(N_PERM):
            drift_star = Xz @ beta + rng.permutation(resid)
            drift_star_r = rankdata(drift_star)
            null_part.append(rank_partial_rho(drift_star, size, y))
            null_d2.append(nested_delta_r2(size_r, drift_star_r, y_r))
        null_part = np.asarray(null_part); null_d2 = np.asarray(null_d2)
        p_part = float(np.mean(np.abs(null_part[~np.isnan(null_part)]) >= abs(rho_part) - 1e-12)) \
            if np.isfinite(rho_part) else np.nan
        p_d2 = float(np.mean(null_d2 >= d2_obs - 1e-12))
        rows.append(dict(
            dataset=ds, readout=r.replace("readout_", ""), n=len(g),
            partial_spearman_drift_given_size=round(float(rho_part), 3),
            p_partial_perm=round(p_part, 4),
            delta_r2_size_plus_drift=round(float(d2_obs), 4),
            p_increment_freedman_lane=round(p_d2, 4),
            n_perm=N_PERM))
df = pd.DataFrame(rows)
df.to_csv(os.path.join(BASE, "results", "roux_scnym", "partial_correlation_size.csv"), index=False)
print(df.to_string(index=False))
print("61_DONE")
