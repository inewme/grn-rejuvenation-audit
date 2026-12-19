# 44_figures_tables.py: paper-ready main figures + consolidated candidate table
# Inputs: results/pareto_svz/*, results/roux_validation/*
# Output: results/figures/ + results/pareto_svz/candidate_table.csv
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
OUT = os.path.join(BASE, "results", "figures")
os.makedirs(OUT, exist_ok=True)
PS = os.path.join(BASE, "results", "pareto_svz")
RV = os.path.join(BASE, "results", "roux_validation")

types = ["Astrocyte_qNSC", "OPC", "Oligodendrocyte", "Neuroblast", "Endothelial",
         "Microglia", "Cycling"]
controls = pd.read_csv(os.path.join(PS, "controls_summary.csv"))

# ---- Fig 1: SVZ Pareto frontiers (7 panels) ----
# Reviewer round-6 F1/F2: x axis now shows RAW propagated identity drift
# (symlog) because the previous "frac of max" label was wrong -- the drift
# denominator differed per type (pool max where nonzero, 1e-12 fallback where
# the identity module was unreachable), producing 0-1e12 pseudo-axes. Raw
# within-type values are directly comparable inside a panel; panels are not
# mutually comparable and the caption says so. Legend deduplication: the OPC
# "OSK_partial(Pou5f1+Sox2+Klf4+Myc)" row is OSKM (4 factors) and is merged;
# EZH2ref/EZH2 duplicate rows (Microglia, Cycling) are drawn once. Insets list
# the top-3 selected representatives per type (legend promise fulfilled).
# Round-2 B1: insets now lead with the Table-2 flagship per type so that
# figure, Table 2 and text name the same combinations.
pred_all = pd.read_csv(os.path.join(PS, "predictions.csv"))
# Round-2 R1: per-panel legends collided with the bottom-right inset boxes in
# three panels; use one deduplicated figure-level legend below the grid and
# raise the inset z-order so it stays fully readable.
import matplotlib.ticker as mticker
# Round-3 readability: 13in canvas (print-scaled), pruned symlog ticks.
# Round-4 layout: 3+3+1 grid (bottom row: Cycling centered), larger panels.
fig = plt.figure(figsize=(13, 9.9))
gs = fig.add_gridspec(3, 3, hspace=0.45, wspace=0.32)
axes = [fig.add_subplot(gs[0, j]) for j in range(3)]
axes += [fig.add_subplot(gs[1, j]) for j in range(3)]
axes.append(fig.add_subplot(gs[2, 1]))
leg_handles, leg_labels = [], []
seen_leg = set()
for ax, ty in zip(axes, types):
    f = os.path.join(PS, f"{ty}_pareto_frontier.csv")
    if not os.path.exists(f):
        ax.set_visible(False)
        continue
    fr = pd.read_csv(f)
    c = controls[controls.type == ty]
    ax.scatter(fr.drift_raw, fr.rejuvenation_frac, s=18, color="#d62728",
               label="Pareto frontier", zorder=3)
    seen = set()
    for _, cc in c.iterrows():
        if cc.control.startswith("OSK_partial"):
            continue  # duplicate of OSKM (the label lists 4 factors incl. Myc)
        if cc.control.startswith("EZH2ref"):
            if "EZH2" in seen:
                continue
            m, col, lb = "^", "#2ca02c", "EZH2 (no OSK anchor)"
            seen.add("EZH2")
        elif cc.control.startswith("OSK"):
            m, col, lb = "o", "#1f77b4", "OSK baseline"
        elif cc.control == "EZH2":
            if "EZH2" in seen:
                continue
            m, col, lb = "^", "#2ca02c", "EZH2"
            seen.add("EZH2")
        elif cc.control == "OSKM":
            m, col, lb = "s", "#9467bd", "OSKM"
        else:
            m, col, lb = "x", "#7f7f7f", "random same-size control (one draw)"
        ax.scatter(cc.drift_raw, cc.rejuvenation_frac, marker=m, s=70, color=col,
                   zorder=4, label=lb)
    ax.set_xscale("symlog", linthresh=1e-6)
    ax.xaxis.set_minor_locator(mticker.NullLocator())
    fig.canvas.draw()
    lo, hi = ax.get_xlim()
    kmax = int(np.floor(np.log10(max(hi, 1e-6))))
    kmin = -5 if lo >= -1e-6 else -6  # skip sub-linthresh ticks (they sit on 0)
    pos = [10.0 ** k for k in range(kmin, kmax + 1) if 10.0 ** k <= hi]
    neg = [-(10.0 ** k) for k in range(kmin, kmax + 1) if -(10.0 ** k) >= lo]
    if len(pos) > 4:
        pos = sorted(pos[::-2])
    if len(neg) > 4:
        neg = neg[::2]
    ax.xaxis.set_major_locator(mticker.FixedLocator(sorted([0.0] + pos + neg)))
    ax.tick_params(labelsize=11)
    ax.tick_params(axis="x", labelsize=9.5)
    ax.set_title(ty, fontsize=12)
    ax.set_xlabel("predicted identity drift (raw)", fontsize=11.5)
    ax.set_ylabel("rejuvenation capacity\n(frac of max)", fontsize=10.5)
    handles, labels = ax.get_legend_handles_labels()
    for h, l in zip(handles, labels):
        if l not in seen_leg:
            leg_handles.append(h)
            leg_labels.append(l)
            seen_leg.add(l)
    # inset: Table-2 flagship representative (highest-capacity member of the
    # per-type selected set) first, then the next coupling-ranked selected
    # representatives -- keeps figure, Table 2 and text mutually consistent
    # (review round-2 B1). Round-3: reserve a data-free strip above y=1.0
    # (ylim headroom) and anchor the opaque box there, so no marker can ever
    # be covered (data-free placement, replaces the failed quadrant scoring).
    sel = pred_all[pred_all.type == ty].head(5)
    if len(sel):
        ax.set_ylim(-0.02, 1.95)
        ax.set_yticks([0.0, 0.25, 0.5, 0.75, 1.0])
        if sel.rejuvenation_frac.max() <= 0.0:
            # degenerate pool-wide zero scale (Microglia, Cycling after the
            # pipeline corrections): no interpretable candidate layer -- do not
            # display placeholder combinations (review round-3 F1).
            txt = "no interpretable candidate layer\n(pool-wide scores exactly zero)"
        else:
            flag = sel.rejuvenation_frac.idxmax()
            others = [i for i in sel.index if i != flag][:2]
            lines = [f"{sel.loc[i].factors} ({sel.loc[i].rejuvenation_frac:.2f})"
                     for i in [flag] + others]
            txt = "selected representatives:\n" + "\n".join(lines)
        ax.text(0.98, 0.995, txt, transform=ax.transAxes, ha="right", va="top",
                fontsize=8, zorder=10,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.7", alpha=1.0))
axes[-1].set_visible(True)
fig.legend(leg_handles, leg_labels, loc="upper center", ncol=5, fontsize=11,
           frameon=False, bbox_to_anchor=(0.5, 1.0))
plt.tight_layout(rect=[0, 0, 1, 0.945])
plt.savefig(os.path.join(OUT, "fig1_svz_pareto_frontiers.png"), dpi=300)
plt.close()

# ---- Fig 2: Roux validation (a) variant rhos (b) identity axis ----
# Reviewer round-6 F3/F4: panel (a) now includes the pre-specified main
# prediction (script-43 signed propagation influence, rho 0.03 / -0.004) that
# carries the Section 2.3 headline; panel (b) is regenerated from the audited
# per-combination table (55 rerun) with the audited Spearman values and SOKM
# highlighted, matching Fig 3 and the text.
R = pd.read_csv(os.path.join(RV, "variant_comparison.csv"))
S = pd.read_csv(os.path.join(RV, "validation_summary.csv"))
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.4))
labels = {"V1_factor_mean": "V1 expr direction", "V2_dose_weighted": "V2 dose-weighted",
          "V3_grn_norm_signed": "V3 GRN signed", "V4_grn_mag_norm": "V4 GRN magnitude",
          "MAIN": "Main prediction\n(pre-specified)"}
variants = ["V1_factor_mean", "V2_dose_weighted", "V3_grn_norm_signed", "V4_grn_mag_norm", "MAIN"]
w = 0.38
x = np.arange(len(variants))
for i, ds in enumerate(["msc_screen", "adipo_screen"]):
    sub = R[R.dataset == ds]
    vals = []
    for v in variants:
        if v == "MAIN":
            vals.append(float(S[S.dataset == ds].rho_signed_vs_shift.iloc[0]))
        else:
            vals.append(float(sub[sub.variant == v].rho_vs_shift_directional.iloc[0]))
    ax1.bar(x + (i - 0.5) * w, vals, w, label=f"{ds.replace('_screen','')}",
            color=["#1f77b4", "#ff7f0e"][i])
    for xi, v in zip(x, vals):
        ax1.text(xi + (i - 0.5) * w, v + (0.03 if v >= 0 else -0.06),
                 f"{v:.3f}" if abs(v) < 0.01 else f"{v:.2f}",
                 ha="center", fontsize=8.5)
ax1.axhline(0, color="k", lw=0.6)
n95_max = float(max(S.null_rho_signed_p95.max(), R.null_abs_rho_p95.max()))
ax1.axhspan(-n95_max, n95_max, color="grey", alpha=0.08)
ax1.text(0.98, 0.56, "random null 95% (max)", transform=ax1.transAxes,
         ha="right", va="top", fontsize=8, color="0.35")
ax1.set_xticks(x)
ax1.set_xticklabels(labels.values(), fontsize=9, rotation=25, ha="right")
ax1.set_ylabel("Spearman rho vs pasta shift (directional)", fontsize=10)
ax1.tick_params(labelsize=9.5)
ax1.set_ylim(-0.55, 0.75)  # headroom below bars so the lower-right legend never covers value labels
ax1.legend(fontsize=8.5, loc="lower right", framealpha=0.95)
ax1.set_title("(a) rejuvenation ranking validation", fontsize=11)

# identity axis: audited predicted drift (script 55 rerun) vs expression-correlation readout
cb = pd.read_csv(os.path.join(BASE, "results", "roux_scnym", "identity_axis_combos.csv"))
for i, (ds, col) in enumerate([("msc_screen", "#1f77b4"), ("adipo_screen", "#ff7f0e")]):
    d = cb[cb.dataset == ds]
    base = d[~d.combination.isin(["SOKM"])]
    ax2.scatter(base.drift_mag, base.readout_expr, s=28, color=col,
                label=ds.replace("_screen", ""))
    sk = d[d.combination == "SOKM"]
    ax2.scatter(sk.drift_mag, sk.readout_expr, s=55, color="crimson",
                marker="D", edgecolors="k", linewidths=0.4, zorder=4,
                label="SOKM" if i == 0 else None)
    for _, r in sk.iterrows():
        xr = ax2.get_xlim()
        yr = ax2.get_ylim()
        near_right = r.drift_mag > xr[0] + 0.75 * (xr[1] - xr[0])
        near_top = r.readout_expr > yr[0] + 0.8 * (yr[1] - yr[0])
        if near_right and near_top:
            dx, dy, ha, va = -11, -11, "right", "top"
        elif near_right:
            dx, dy, ha, va = -11, 0, "right", "center"
        elif near_top:
            dx, dy, ha, va = 0, -11, "center", "top"
        else:
            dx, dy, ha, va = 6, 3, "left", "bottom"
        ax2.annotate("SOKM", (r.drift_mag, r.readout_expr), textcoords="offset points",
                     xytext=(dx, dy), ha=ha, va=va, fontsize=8.5, color="crimson")
    rho, pp = spearmanr(d.drift_mag, d.readout_expr)
    ax2.annotate(f"{ds.replace('_screen','')}: rho={rho:.3f} (p={pp:.3f})",
                 xy=(0.02, -0.16 - i * 0.085), xycoords="axes fraction",
                 color=col, fontsize=9.5, va="top")
ax2.set_xlabel("predicted identity influence (GRN, raw)", fontsize=10)
ax2.set_ylabel("observed identity drift\n(expression-correlation readout)", fontsize=10)
ax2.tick_params(labelsize=9.5)
ax2.legend(fontsize=9)
ax2.set_title("(b) identity axis (audited, SOKM highlighted)", fontsize=11)
plt.tight_layout()
plt.savefig(os.path.join(OUT, "fig2_roux_validation.png"), dpi=300)
plt.close()

# ---- candidate table (4.4 deliverable, computational version) ----
# reviewer round-2 P1-G: per-factor efficiency column + pool size for context
pred = pd.read_csv(os.path.join(PS, "predictions.csv"))
ez = controls[controls.control == "EZH2"][["type", "rejuvenation_frac"]].rename(
    columns={"rejuvenation_frac": "EZH2_frac"})
t = pred.merge(ez, on="type", how="left")
t["gain_vs_EZH2"] = (t.rejuvenation_frac / t.EZH2_frac).round(1)
pool = pd.read_csv(os.path.join(BASE, "results", "modules_svz", "candidate_pool.csv"))
t = t.merge(pool.groupby("type").size().rename("pool_size").reset_index(), on="type", how="left")
t["rej_per_factor"] = (t.rejuvenation_raw / t["size"]).round(3)
t = t[["type", "factors", "size", "pool_size", "rejuvenation_frac", "rejuvenation_raw",
       "rej_per_factor", "drift_frac", "dir_coupling",
       "pred_conf", "young_conf_q05", "gain_vs_EZH2", "statement"]]
t.to_csv(os.path.join(PS, "candidate_table.csv"), index=False)
print(t[["type", "factors", "size", "pool_size", "rejuvenation_frac", "rej_per_factor",
         "dir_coupling", "gain_vs_EZH2"]].to_string(index=False))
print("FIGURES_TABLES_DONE")
