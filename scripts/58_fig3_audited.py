# 58_fig3_audited.py: regenerate fig3 from the audited per-combination table
# (55 rerun output identity_axis_combos.csv) so the figure, the legend, and the
# permutation-calibrated numbers in Section 2.3 all come from the same file.
# Panels: 2 tissues x 3 readouts; framework predicted drift (x) vs readout (y);
# SOKM labeled; Spearman rho per panel; Fisher nominal/empirical p per row.
import warnings
warnings.simplefilter("ignore")
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
cb = pd.read_csv(os.path.join(BASE, "results", "roux_scnym", "identity_axis_combos.csv"))
ag = pd.read_csv(os.path.join(BASE, "results", "roux_scnym", "identity_axis_robustness.csv"))

READS = [("expr", "Expression-correlation drift"),
         ("comp", "Cluster-composition L2"),
         ("scnym", "scNym confidence drift")]
ROW_TITLE = {"msc_screen": "msc_screen", "adipo_screen": "adipo_screen"}

# Round-4 layout: 2 rows (tissues) x 3 columns (readouts); wide flat panels
# (manual margins so axes fill their slots, per user request)
fig, axes = plt.subplots(2, 3, figsize=(14, 7.6))
fig.subplots_adjust(left=0.055, right=0.995, bottom=0.11, top=0.87,
                    wspace=0.30, hspace=0.52)
for i, ds in enumerate(["msc_screen", "adipo_screen"]):
    d = cb[cb.dataset == ds]
    row = ag[ag.dataset == ds].iloc[0]
    for j, (k, label) in enumerate(READS):
        ax = axes[i, j]
        colors = np.where(d.combination == "SOKM", "crimson", "steelblue")
        ax.scatter(d.drift_mag, d[f"readout_{k}"], c=colors, s=42, alpha=0.85, edgecolors="k", linewidths=0.4)
        rk, pk = spearmanr(d.drift_mag, d[f"readout_{k}"])
        for _, r in d[d.combination == "SOKM"].iterrows():
            xr = ax.get_xlim()
            yr = ax.get_ylim()
            near_right = r.drift_mag > xr[0] + 0.75 * (xr[1] - xr[0])
            near_top = r[f"readout_{k}"] > yr[0] + 0.8 * (yr[1] - yr[0])
            # snug diagonal placement toward panel interior (~10pt gap);
            # adipo/comp panel: user-requested upper-right placement (clear area)
            if ds == "adipo_screen" and k == "comp":
                dx, dy, ha, va = -2, 10, "center", "bottom"
            elif near_right and near_top:
                dx, dy, ha, va = -11, -11, "right", "top"
            elif near_right:
                dx, dy, ha, va = -11, 0, "right", "center"
            elif near_top:
                dx, dy, ha, va = 0, -11, "center", "top"
            else:
                dx, dy, ha, va = 7, 4, "left", "bottom"
            fs = 9 if (ds == "adipo_screen" and k == "comp") else 9.5
            ax.annotate("SOKM", (r.drift_mag, r[f"readout_{k}"]),
                        textcoords="offset points", xytext=(dx, dy),
                        ha=ha, va=va, fontsize=fs, color="crimson")
        oskm = [c for c in d.combination if c in ("OSK", "OSKM")]
        for c in oskm:
            r = d[d.combination == c].iloc[0]
            ax.annotate(c, (r.drift_mag, r[f"readout_{k}"]),
                        textcoords="offset points", xytext=(4, -9), fontsize=8, color="gray")
        # reviewer round-6 F6: stats inside the axes (long titles were clipped
        # at the right panel edge); no repository script numbers in titles
        ax.text(0.03, 0.97, f"rho = {rk:.3f}\np = {pk:.3f}", transform=ax.transAxes,
                ha="left", va="top", fontsize=9.5,
                bbox=dict(boxstyle="round", fc="white", ec="0.6", alpha=0.85))
        ax.set_title(label, fontsize=10.5)
        ax.set_xlabel("Framework predicted identity drift", fontsize=9.5)
        ax.set_ylabel(label, fontsize=9.5)
        ax.tick_params(labelsize=9.5)
    fish_txt = (f"Fisher nominal p = {row.fisher_p_nominal:.4f} | "
                f"permutation-calibrated empirical p = {row.fisher_p_empirical:.3f}")
    axes[i, 0].annotate(fish_txt, xy=(0.02, -0.26), xycoords="axes fraction",
                        fontsize=10.5, fontweight="bold")
    axes[i, 1].text(0.5, 1.12, ROW_TITLE[ds], transform=axes[i, 1].transAxes,
                    ha="center", fontsize=12, fontweight="bold")

fig.suptitle("Identity-axis evidence and its audit", fontsize=13, fontweight="bold")
out = os.path.join(BASE, "results", "figures", "fig3_identity_evidence.png")
fig.savefig(out, dpi=200)
print("saved:", out, flush=True)
print("FIG3_AUDITED_DONE", flush=True)

