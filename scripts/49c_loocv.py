# 49c_loocv.py: leave-one-combination-out stability of the identity-axis correlations
# (n=14-15 combos per tissue). For each readout: LOO min/max rho and % LOO rho>0;
# LOO Fisher-combined p per tissue. Output: results/roux_scnym/identity_loocv.csv
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, chi2

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
pv = pd.read_csv(os.path.join(BASE, "results", "roux_validation", "all_predictions.csv"))
gt = pd.read_csv(os.path.join(BASE, "results", "roux_ground_truth.csv"))
comp = pd.read_csv(os.path.join(BASE, "results", "msc_identity_composition_local.csv"))

def build_pairs(ds):
    p = pv[pv.dataset == ds].set_index("combination")
    g = gt[gt.dataset == ds].set_index("combination")
    a = pd.read_csv(os.path.join(BASE, "results", "roux_scnym", f"{ds}_scnym_summary.csv"))
    aa = a[(a.age == "Aged") & (a.combination != "NT")].set_index("combination")["scnym_drift"]
    pairs = []
    cm = p.index.intersection(g.index)
    pairs.append(("expr_correlation", p.loc[cm, "drift_mag"], g.loc[cm, "identity_drift_aged"]))
    if ds == "msc_screen":
        cc = comp[(comp.age == "Aged") & (comp.leiden_res == 1.0)].set_index("combination")["composition_L2"]
        cm2 = p.index.intersection(cc.index)
        pairs.append(("cluster_composition", p.loc[cm2, "drift_mag"], cc[cm2]))
    cm3 = p.index.intersection(aa.index)
    pairs.append(("scNym_confidence", p.loc[cm3, "drift_mag"], aa[cm3]))
    return pairs

rows = []
for ds in ["msc_screen", "adipo_screen"]:
    pairs = build_pairs(ds)
    for readout, x, y in pairs:
        x, y = np.asarray(x, float), np.asarray(y, float)
        n = len(x)
        loo = []
        for i in range(n):
            m = np.ones(n, bool); m[i] = False
            loo.append(spearmanr(x[m], y[m])[0])
        loo = np.array(loo)
        rows.append(dict(dataset=ds, readout=readout, n=n,
                         rho_full=round(float(spearmanr(x, y)[0]), 3),
                         loo_rho_min=round(float(loo.min()), 3),
                         loo_rho_max=round(float(loo.max()), 3),
                         loo_frac_positive=round(float((loo > 0).mean()), 3)))
    # LOO Fisher
    ps = []
    for readout, x, y in pairs:
        ps.append(spearmanr(np.asarray(x, float), np.asarray(y, float))[1] or 1e-12)
    full_stat = -2 * np.log(ps).sum()
    loo_stats = []
    for drop in range(len(pairs)):
        sub = [p_ for i, p_ in enumerate(ps) if i != drop]
        loo_stats.append(-2 * np.log(sub).sum())
    rows.append(dict(dataset=ds, readout="FISHER_combined", n=len(pairs),
                     rho_full=round(float(chi2.sf(full_stat, 2 * len(pairs))), 4),
                     loo_rho_min=round(float(chi2.sf(max(loo_stats), 2 * (len(pairs) - 1))), 4),
                     loo_rho_max=round(float(chi2.sf(min(loo_stats), 2 * (len(pairs) - 1))), 4),
                     loo_frac_positive=np.nan))

E = pd.DataFrame(rows)
E.to_csv(os.path.join(BASE, "results", "roux_scnym", "identity_loocv.csv"), index=False)
print(E.to_string(index=False), flush=True)
print("LOOCV_DONE", flush=True)
