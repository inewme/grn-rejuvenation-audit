# 49e_fig4_sokm.py: Figure 4 -- out-of-sample identity-axis replication on the
# independent SOKM timecourse experiments (GSE176206 msc_sokm/adipo_sokm).
# Panels: (a) group-level identity drift bars per tissue;
#         (b) trajectory: per-cell drift + pasta along velocity pseudotime bins;
#         (c) framework prediction rank table annotation (drawn as text);
#         (e) myogenic Msx1 negative control (produced by 54f; embedded here so
#             Fig 4 is submitted as a single complete figure, reviewer round-6 F5).
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import pandas as pd
import numpy as np
import os

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
OUT = os.path.join(BASE, "results", "figures")
SV = os.path.join(BASE, "results", "sokm_validation")
os.makedirs(OUT, exist_ok=True)

fig, axes = plt.subplots(3, 2, figsize=(11, 12.5),
                         gridspec_kw={"height_ratios": [1, 1, 1.15]})

# (a) group-level drift bars
ax = axes[0, 0]
labels, msc_v, adipo_v = [], [], []
for name in ["msc_sokm", "adipo_sokm"]:
    df = pd.read_csv(os.path.join(SV, f"{name}_outcome_summary.csv"))
    base_key = "Tg+/Dox-" if (df.treatment == "Tg+/Dox-").any() else "Tg-"
    base = df[(df.treatment == base_key)]
    ind = df[df.treatment.astype(str).str.startswith("Tg+") & ~df.treatment.astype(str).str.endswith("Dox-")]
    for _, r in pd.concat([base, ind]).iterrows():
        pass
    labels.append(f"{name}\nbaseline")
    msc_v.append(0.0 if name == "msc_sokm" else 0.0)
    adipo_v.append(0.0)
# build tidy frame instead
tidy = []
for name in ["msc_sokm", "adipo_sokm"]:
    df = pd.read_csv(os.path.join(SV, f"{name}_outcome_summary.csv"))
    base_key = "Tg+/Dox-" if (df.treatment == "Tg+/Dox-").any() else "Tg-"
    for _, r in df.iterrows():
        kind = "baseline" if r.treatment == base_key else ("induced" if str(r.treatment).startswith("Tg+") else "control")
        tidy.append(dict(tissue=name, group=f"{r.age} {kind}",
                         drift_bulk=r.drift_vs_doxneg, drift_cell=r.drift_percell_med, n=r.n))
T = pd.DataFrame(tidy)
xt, vals, cols = [], [], []
for i, (name, sub) in enumerate(T.groupby("tissue", sort=False)):
    for _, r in sub.iterrows():
        xt.append(f"{r.group}\n(n={r.n})")
        vals.append(r.drift_bulk)
        cols.append("#c0392b" if r.group.endswith("induced") else "#95a5a6")
ax.bar(range(len(vals)), vals, color=cols)
ax.set_xticks(range(len(vals)))
ax.set_xticklabels(xt, rotation=45, ha="right", fontsize=8.5)
ax.set_ylabel("pseudobulk identity drift\nvs same-age baseline")
ax.set_title("(a) SOKM induction identity displacement", fontsize=11)
ax.axhline(np.mean([v for v, c in zip(vals, cols) if c == "#95a5a6"]), ls="--", c="k", lw=0.8)

# (b,c) trajectories
for k, name in enumerate(["msc_sokm", "adipo_sokm"]):
    ax = axes[0, 1] if k == 0 else axes[1, 0]
    tr = pd.read_csv(os.path.join(SV, f"{name}_trajectory.csv"))
    ax.plot(tr.vpt, tr.drift_med, "o-", c="#c0392b", label="identity drift (med)")
    ax2 = ax.twinx()
    ax2.plot(tr.vpt, tr.pasta_med, "s--", c="#2471a3", label="Pasta age (med)")
    ax.set_xlabel("velocity pseudotime (induced cells)")
    ax.set_ylabel("identity drift", color="#c0392b")
    ax2.set_ylabel("Pasta age", color="#2471a3")
    ax.set_title(f"({'bc'[k]}) {name}: transient suppression along trajectory", fontsize=11)

# (d) framework prediction ranks
ax = axes[1, 1]
ax.axis("off")
rank = pd.read_csv(os.path.join(SV, "framework_sokm_prediction_rank.csv"))
tbl = rank[rank.combination == "SOKM"][["dataset", "pred_drift", "rank_drift", "n_combos"]]
rows = [["dataset", "pred. drift", "rank", "of"]]
for _, r in tbl.iterrows():
    rows.append([r.dataset, f"{r.pred_drift:.2f}", f"{int(r.rank_drift)}", str(int(r.n_combos))])
tab = ax.table(cellText=rows[1:], colLabels=rows[0], loc="center", cellLoc="center")
tab.auto_set_font_size(False); tab.set_fontsize(9); tab.scale(1, 1.4)
ax.set_title("(d) framework SOKM identity-cost prediction\n(from screen GRNs, before this experiment)", fontsize=10)

plt.tight_layout()

# ---- (e) Msx1 negative control, embedded from 54f product ----
img_path = os.path.join(OUT, "fig4e_myo_msx1.png")
if os.path.exists(img_path):
    # hide the two placeholder cells of the third row and span one image axes
    axes[2, 0].set_visible(False)
    axes[2, 1].set_visible(False)
    axE = fig.add_axes([0.06, 0.005, 0.88, 0.30])
    axE.axis("off")
    axE.imshow(mpimg.imread(img_path))
else:
    axes[2, 0].set_visible(False)
    axes[2, 1].axis("off")
    axes[2, 1].text(0.5, 0.5, "(e) missing: run 54f first", ha="center", va="center")

plt.savefig(os.path.join(OUT, "fig4_sokm_validation.png"), dpi=200)
print("FIG4_DONE", flush=True)

