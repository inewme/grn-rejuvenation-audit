# 44_figures_tables.py: paper-ready main figures + consolidated candidate table
# Inputs: results/pareto_svz/*, results/roux_validation/*
# Output: results/figures/ + results/pareto_svz/candidate_table.csv
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
OUT = os.path.join(BASE, "results", "figures")
os.makedirs(OUT, exist_ok=True)
PS = os.path.join(BASE, "results", "pareto_svz")
RV = os.path.join(BASE, "results", "roux_validation")

types = ["Astrocyte_qNSC", "OPC", "Oligodendrocyte", "Neuroblast", "Endothelial",
         "Microglia", "Cycling"]
controls = pd.read_csv(os.path.join(PS, "controls_summary.csv"))

# ---- Fig 1: SVZ Pareto frontiers (7 panels) ----
fig, axes = plt.subplots(2, 4, figsize=(17, 8))
axes = axes.ravel()
for ax, ty in zip(axes, types):
    f = os.path.join(PS, f"{ty}_pareto_frontier.csv")
    if not os.path.exists(f):
        ax.set_visible(False)
        continue
    fr = pd.read_csv(f)
    c = controls[controls.type == ty]
    ax.scatter(fr.drift_frac, fr.rejuvenation_frac, s=18, color="#d62728", label="Pareto frontier", zorder=3)
    for _, cc in c.iterrows():
        if cc.control.startswith("OSK"):
            m, col, lb = "o", "#1f77b4", cc.control
        elif cc.control == "EZH2":
            m, col, lb = "^", "#2ca02c", "EZH2"
        elif cc.control.startswith("EZH2ref"):
            m, col, lb = "^", "#2ca02c", "EZH2 (no OSK anchor)"
        elif cc.control == "OSKM":
            m, col, lb = "s", "#9467bd", "OSKM"
        else:
            m, col, lb = "x", "#7f7f7f", cc.control
        ax.scatter(cc.drift_frac, cc.rejuvenation_frac, marker=m, s=70, color=col, zorder=4, label=lb)
    ax.set_title(ty, fontsize=10)
    ax.set_xlabel("identity drift (frac of max)")
    ax.set_ylabel("rejuvenation capacity (frac of max)")
    ax.legend(fontsize=6, loc="best")
axes[-1].set_visible(False)
plt.tight_layout()
plt.savefig(os.path.join(OUT, "fig1_svz_pareto_frontiers.png"), dpi=300)
plt.close()

# ---- Fig 2: Roux validation (a) variant rhos (b) identity axis ----
R = pd.read_csv(os.path.join(RV, "variant_comparison.csv"))
S = pd.read_csv(os.path.join(RV, "validation_summary.csv"))
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.2))
labels = {"V1_factor_mean": "V1 expr direction", "V2_dose_weighted": "V2 dose-weighted",
          "V3_grn_norm_signed": "V3 GRN signed", "V4_grn_mag_norm": "V4 GRN magnitude"}
w = 0.38
x = np.arange(4)
for i, ds in enumerate(["msc_screen", "adipo_screen"]):
    sub = R[R.dataset == ds]
    vals = [sub[sub.variant == v].rho_vs_shift_directional.iloc[0] for v in labels]
    ps = [sub[sub.variant == v].p_perm.iloc[0] for v in labels]
    n95 = [sub[sub.variant == v].null_abs_rho_p95.iloc[0] for v in labels]
    ax1.bar(x + (i - 0.5) * w, vals, w, label=f"{ds.replace('_screen','')}",
            color=["#1f77b4", "#ff7f0e"][i])
    for xi, (v, pp, n) in enumerate(zip(vals, ps, n95)):
        star = "**" if pp < 0.01 else ("*" if pp < 0.05 else ("+" if pp < 0.1 else ""))
        ax1.text(xi + (i - 0.5) * w, v + (0.03 if v >= 0 else -0.06),
                 f"{v:.2f}{star}", ha="center", fontsize=8)
    ax1.axhline(n95[0], color="grey", ls="--", lw=0.8, alpha=0.7) if i == 0 else None
ax1.axhline(0, color="k", lw=0.6)
ax1.axhspan(-0.52, 0.52, color="grey", alpha=0.08, label="random null 95%")
ax1.set_xticks(x)
ax1.set_xticklabels(labels.values(), fontsize=9)
ax1.set_ylabel("Spearman rho vs pasta shift (directional)")
ax1.legend(fontsize=8)
ax1.set_title("(a) rejuvenation ranking validation", fontsize=10)

# identity axis: predicted drift vs observed
allp = pd.read_csv(os.path.join(RV, "all_predictions.csv"))
for i, (ds, col) in enumerate([("msc_screen", "#1f77b4"), ("adipo_screen", "#ff7f0e")]):
    d = allp[allp.dataset == ds]
    ax2.scatter(d.drift_mag, d.identity_drift_aged, s=28, color=col, label=ds.replace("_screen", ""))
    s = S[S.dataset == ds].rho_drift_vs_iddrift.iloc[0]
    pp = S[S.dataset == ds].p_drift.iloc[0]
    ax2.text(0.02, 0.95 - i * 0.09, f"rho={s:.2f} (p={pp:.3f})", transform=ax2.transAxes,
             color=col, fontsize=9)
ax2.set_xlabel("predicted identity influence (GRN, raw)")
ax2.set_ylabel("observed identity drift (1 - pearson to NT)")
ax2.legend(fontsize=8)
ax2.set_title("(b) identity axis", fontsize=10)
plt.tight_layout()
plt.savefig(os.path.join(OUT, "fig2_roux_validation.png"), dpi=300)
plt.close()

# ---- candidate table (4.4 deliverable, computational version) ----
pred = pd.read_csv(os.path.join(PS, "predictions.csv"))
ez = controls[controls.control == "EZH2"][["type", "rejuvenation_frac"]].rename(
    columns={"rejuvenation_frac": "EZH2_frac"})
t = pred.merge(ez, on="type", how="left")
t["gain_vs_EZH2"] = (t.rejuvenation_frac / t.EZH2_frac).round(1)
t = t[["type", "factors", "size", "rejuvenation_frac", "drift_frac", "dir_coupling",
       "pred_conf", "young_conf_q05", "gain_vs_EZH2", "statement"]]
t.to_csv(os.path.join(PS, "candidate_table.csv"), index=False)
print(t[["type", "factors", "size", "rejuvenation_frac", "drift_frac", "dir_coupling", "gain_vs_EZH2"]].to_string(index=False))
print("FIGURES_TABLES_DONE")
