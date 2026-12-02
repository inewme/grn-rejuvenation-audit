# 46_identity_evidence.py: consolidate framework identity prediction vs 3 independent readouts,
# Fisher combined p per tissue; fig3 = framework drift_mag vs readouts scatter.
# Readouts: (1) expr-correlation identity_drift, (2) cluster-composition L2 (msc only),
#           (3) scNym confidence drift (this run).
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, chi2

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
pv = pd.read_csv(os.path.join(BASE, "results", "roux_validation", "all_predictions.csv"))
gt = pd.read_csv(os.path.join(BASE, "results", "roux_ground_truth.csv"))
comp = pd.read_csv(os.path.join(BASE, "results", "msc_identity_composition_local.csv"))

pairs = []
for ds in ["msc_screen", "adipo_screen"]:
    p = pv[pv.dataset == ds].set_index("combination")
    g = gt[gt.dataset == ds].set_index("combination")
    a = pd.read_csv(os.path.join(BASE, "results", "roux_scnym", f"{ds}_scnym_summary.csv"))
    aa = a[(a.age == "Aged") & (a.combination != "NT")].set_index("combination")["scnym_drift"]
    # 1) expr readout
    cm = p.index.intersection(g.index)
    rho, pp = spearmanr(p.loc[cm, "drift_mag"], g.loc[cm, "identity_drift_aged"])
    pairs.append({"dataset": ds, "readout": "expr_correlation", "rho": rho, "p": pp, "n": len(cm)})
    # 2) composition readout (msc only)
    if ds == "msc_screen":
        cc = comp[(comp.age == "Aged") & (comp.leiden_res == 1.0)].set_index("combination")["composition_L2"]
        cm = p.index.intersection(cc.index)
        rho, pp = spearmanr(p.loc[cm, "drift_mag"], cc[cm])
        pairs.append({"dataset": ds, "readout": "cluster_composition", "rho": rho, "p": pp, "n": len(cm)})
    # 3) scNym readout
    cm = p.index.intersection(aa.index)
    rho, pp = spearmanr(p.loc[cm, "drift_mag"], aa[cm])
    pairs.append({"dataset": ds, "readout": "scNym_confidence", "rho": rho, "p": pp, "n": len(cm)})

E = pd.DataFrame(pairs)
E["rho"] = E.rho.round(3); E["p"] = E.p.round(4)
# Fisher combined per dataset
for ds in E.dataset.unique():
    sub = E[E.dataset == ds]
    stat = -2 * np.log(sub.p.values).sum()
    E.loc[sub.index, "fisher_chi2"] = round(stat, 2)
    E.loc[sub.index, "fisher_p"] = round(chi2.sf(stat, df=2 * len(sub)), 4)
E.to_csv(os.path.join(BASE, "results", "roux_scnym", "identity_evidence.csv"), index=False)
print(E.to_string(index=False), flush=True)

# fig3
fig, axes = plt.subplots(1, 4, figsize=(18, 4.0))
plot_spec = [("msc_screen", "expr_correlation"), ("msc_screen", "cluster_composition"),
             ("msc_screen", "scNym_confidence"), ("adipo_screen", "scNym_confidence")]
for ax, (ds, rd) in zip(axes, plot_spec):
    p = pv[pv.dataset == ds].set_index("combination")["drift_mag"]
    if rd == "expr_correlation":
        g = gt[gt.dataset == ds].set_index("combination")["identity_drift_aged"]
    elif rd == "cluster_composition":
        g = comp[(comp.age == "Aged") & (comp.leiden_res == 1.0)].set_index("combination")["composition_L2"]
    else:
        a = pd.read_csv(os.path.join(BASE, "results", "roux_scnym", f"{ds}_scnym_summary.csv"))
        g = a[(a.age == "Aged") & (a.combination != "NT")].set_index("combination")["scnym_drift"]
    cm = p.index.intersection(g.index)
    osk = [c for c in cm if c in ("SOKM", "SOK", "SOM", "OKM", "SKM")]
    rho, pp = spearmanr(p[cm], g[cm])
    m = pd.Series({c: ("OSK-containing" if c in osk else "other") for c in cm})
    ax.scatter(p[cm][m == "other"], g[cm][m == "other"], s=30, color="#1f77b4", label="other")
    ax.scatter(p[cm][m == "OSK-containing"], g[cm][m == "OSK-containing"], s=45,
               color="#d62728", marker="s", label="OSK-containing")
    for c in cm:
        ax.annotate(c, (p[c], g[c]), fontsize=6, xytext=(2, 2), textcoords="offset points")
    ax.set_title(f"{ds.replace('_screen','')}: {rd}\nrho={rho:.2f} p={pp:.3f}", fontsize=9)
    ax.set_xlabel("framework predicted identity influence")
    ax.set_ylabel(rd)
    ax.legend(fontsize=7)
plt.tight_layout()
plt.savefig(os.path.join(BASE, "results", "figures", "fig3_identity_evidence.png"), dpi=300)
print("46_DONE", flush=True)
