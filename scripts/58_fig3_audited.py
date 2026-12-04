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

# Round-4 layout: 3 rows (readouts) x 2 columns (tissues) so each panel is
# ~1.5x larger at fixed 6.5in page width (area ~2.25x)
fig, axes = plt.subplots(3, 2, figsize=(11, 15.5))
for j, ds in enumerate(["msc_screen", "adipo_screen"]):
    d = cb[cb.dataset == ds]
    row = ag[ag.dataset == ds].iloc[0]
    for i, (k, label) in enumerate(READS):
        ax = axes[i, j]
        colors = np.where(d.combination == "SOKM", "crimson", "steelblue")
        ax.scatter(d.drift_mag, d[f"readout_{k}"], c=colors, s=42, alpha=0.85, edgecolors="k", linewidths=0.4)
        rk, pk = spearmanr(d.drift_mag, d[f"readout_{k}"])
        for _, r in d[d.combination == "SOKM"].iterrows():
            ax.annotate("SOKM", (r.drift_mag, r[f"readout_{k}"]),
                        textcoords="offset points", xytext=(6, 4), fontsize=9.5, color="crimson")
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
        ax.set_title(label, fontsize=11)
        ax.set_xlabel("Framework predicted identity drift", fontsize=10)
        ax.set_ylabel(label, fontsize=10)
        ax.tick_params(labelsize=9.5)
    fish_txt = (f"Fisher nominal p = {row.fisher_p_nominal:.4f}\n"
                f"permutation-calibrated empirical p = {row.fisher_p_empirical:.3f}")
    axes[2, j].annotate(fish_txt, xy=(0.02, -0.20), xycoords="axes fraction",
                        fontsize=10, fontweight="bold", va="top")
    axes[0, j].text(0.5, 1.18, ROW_TITLE[ds], transform=axes[0, j].transAxes,
                    ha="center", fontsize=13, fontweight="bold")

fig.suptitle("Identity-axis evidence and its audit", fontsize=14, fontweight="bold")
fig.tight_layout(rect=[0, 0.03, 1, 0.955])
out = os.path.join(BASE, "results", "figures", "fig3_identity_evidence.png")
fig.savefig(out, dpi=200)
print("saved:", out, flush=True)
print("FIG3_AUDITED_DONE", flush=True)

