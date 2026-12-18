# 67_size_normalized_audit.py: M4 audit — does the identity-axis prediction carry signal
#   beyond size once the additive (size-driven) component is removed?
# Two size-normalized variants of the predicted identity drift:
#   (a) per-factor mean      : drift_mag / size
#   (b) size-regressed resid : residual of drift_mag after linear regression on size
# Spearman vs each identity readout per tissue (n = 15), permutation-calibrated
#   (5,000 readout-label permutations), Fisher-combined per tissue.
# Input : results/roux_scnym/identity_axis_combos.csv  (drift_mag + 3 readouts, n=15 per tissue)
# Output: results/size_normalized_audit.csv + console summary

import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "results", "size_normalized_audit.csv")

rng = np.random.default_rng(20261218)
N_PERM = 5000

cb = pd.read_csv(os.path.join(BASE, "results", "roux_scnym", "identity_axis_combos.csv"))
cb["combination"] = cb["combination"].astype(str)
cb["size"] = cb["combination"].str.len()

READOUTS = ["readout_expr", "readout_comp", "readout_scnym"]


def perm_p(x, y, n_perm=N_PERM):
    """two-sided permutation p for Spearman x vs y (permute y)."""
    obs = spearmanr(x, y)[0]
    y = np.asarray(y, float)
    hits = 0
    for _ in range(n_perm):
        r = spearmanr(x, rng.permutation(y))[0]
        if abs(r) >= abs(obs) - 1e-12:
            hits += 1
    return obs, (hits + 1) / (n_perm + 1)


def fisher(pvals):
    pvals = np.asarray(pvals, float)
    return 1.0  # placeholder, replaced below


from scipy.stats import chi2

def fisher_p(pvals):
    pvals = np.asarray(pvals, float)
    stat = -2.0 * np.sum(np.log(np.clip(pvals, 1e-12, 1.0)))
    return float(chi2.sf(stat, 2 * len(pvals)))


rows = []
for ds, g in cb.groupby("dataset"):
    size = g["size"].to_numpy(float)
    raw = g["drift_mag"].to_numpy(float)

    variants = {
        "raw": raw,
        "per_factor": raw / size,
        "size_residual": raw - np.polyval(np.polyfit(size, raw, 1), size),
    }
    for vname, x in variants.items():
        ps, rhos = [], []
        for rname in READOUTS:
            y = g[rname].to_numpy(float)
            rho, p = perm_p(x, y)
            rows.append(dict(dataset=ds, variant=vname, readout=rname,
                             rho=round(rho, 3), p_perm=round(p, 4), n=len(g)))
            ps.append(p)
        rows.append(dict(dataset=ds, variant=vname, readout="FISHER_3readouts",
                         rho=np.nan, p_perm=round(fisher_p(ps), 4), n=len(g)))

out = pd.DataFrame(rows)
out.to_csv(OUT, index=False)
print(out.to_string(index=False))
print(f"\nwritten: {OUT}")
