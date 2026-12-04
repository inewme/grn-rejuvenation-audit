# -*- coding: utf-8 -*-
"""64_pdx_readouts.py: measured readouts per perturbation (Sengstack back-validation).

Inputs (results/sengstack_perturbseq/): raw_pseudobulk.csv (count sums),
  log_pseudobulk.csv (mean log1p CP10K), percell_assigned.csv.

Readouts per perturbation group (n >= 30):
  - R_rej (paper definition, ref16): Pearson corr across genes between the aging
    axis LFC (log2 mean(WT_PD32+1)/mean(WT_PD14+1)) and the perturbation LFC
    (log2 mean(pert+1)/mean(NT_PERT+1)). Rejuvenation readout = -R_rej
    (higher = perturbation reverses the aging expression axis).
    Sensitivity: Spearman variant; age-up-restricted variant (lfc_age > 0.5).
  - Identity drift readout (Roux recipe, ref): 1 - Pearson(perturbed pseudobulk,
    NT_PERT pseudobulk) over all dedup genes on log1p CP10K. Sensitivity: top-2000
  - WT_PD32 vs NT_PERT arm comparison (context row).

Outputs: readouts.csv, lfc_tables.npz (lfc_age + per-group lfc_pert, float32),
  readout_summary.txt
"""
import os

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
RES = os.path.join(BASE, "results", "sengstack_perturbseq")

raw = pd.read_csv(os.path.join(RES, "raw_pseudobulk.csv"), index_col=0)
logp = pd.read_csv(os.path.join(RES, "log_pseudobulk.csv"), index_col=0)
pc = pd.read_csv(os.path.join(RES, "percell_assigned.csv"))
sizes = pc.groupby("class").size().to_dict()

# group sizes: perturbed groups keyed by class; WT/NT by class x passage
g2n = {}
for c in raw.columns:
    base_cls, p = c.rsplit("_", 1)
    if base_cls in ("WT", "NT"):
        m = (pc["class"] == base_cls) & (pc["passage"] == p)
        g2n[c] = int(m.sum())
    else:
        g2n[c] = int(sizes.get(base_cls, 0))
assert (pd.Series(g2n) > 0).all(), [k for k, v in g2n.items() if v <= 0]

raw_mean = raw.div(pd.Series(g2n), axis=1)
NT = raw_mean["NT_PERT"]
lfc_age = np.log2((raw_mean["WT_PD32"] + 1) / (raw_mean["WT_PD14"] + 1))
ageup = lfc_age > 0.5
print(f"aging axis: {int(ageup.sum())} genes with lfc_age>0.5 "
      f"(PD32 n={g2n['WT_PD32']}, PD14 n={g2n['WT_PD14']})", flush=True)

logp_nt = logp["NT_PERT"].values
# HVG sensitivity set: top-2000 genes by variance across group pseudobulks
var_groups = logp.var(axis=1)
hvg = var_groups.rank(ascending=False) <= 2000

rows = []
lfc_perts = {}
for c in raw_mean.columns:
    if not c.endswith("_PERT") or c == "NT_PERT":
        continue
    lfc_pert = np.log2((raw_mean[c] + 1) / (NT + 1))
    lfc_perts[c] = lfc_pert.astype(np.float32)
    r_p, p_p = pearsonr(lfc_age, lfc_pert)
    r_s, p_s = spearmanr(lfc_age, lfc_pert)
    r_a, p_a = pearsonr(lfc_age[ageup], lfc_pert[ageup])
    id_all = 1 - float(np.corrcoef(logp[c].values, logp_nt)[0, 1])
    id_hvg = 1 - float(np.corrcoef(logp.loc[hvg, c].values, logp_nt[hvg.values])[0, 1])
    tf, d = c.rsplit("_", 2)[:2]
    rows.append(dict(group=c, tf=tf, direction=d,
                     n=g2n[c],
                     r_rej_pearson=round(float(r_p), 4), p_pearson=float(p_p),
                     r_rej_spearman=round(float(r_s), 4), p_spearman=float(p_s),
                     r_rej_ageup=round(float(r_a), 4), p_ageup=float(p_a),
                     identity_drift_all=round(id_all, 4),
                     identity_drift_hvg=round(id_hvg, 4),
                     rejuvenation_readout=round(-float(r_p), 4)))

# context: WT PD32 vs the perturbation arm NT
lfc_wt32 = np.log2((raw_mean["WT_PD32"] + 1) / (NT + 1))
r_wt, p_wt = pearsonr(lfc_age, lfc_wt32)
id_wt = 1 - float(np.corrcoef(logp["WT_PD32"].values, logp_nt)[0, 1])
rows.append(dict(group="WT_PD32_vs_NT_PERT", tf="WT", direction="none",
                 n=g2n["WT_PD32"], r_rej_pearson=round(float(r_wt), 4),
                 p_pearson=float(p_wt), r_rej_spearman=np.nan, p_spearman=np.nan,
                 r_rej_ageup=np.nan, p_ageup=np.nan, identity_drift_all=round(id_wt, 4),
                 identity_drift_hvg=np.nan, rejuvenation_readout=round(-float(r_wt), 4)))

df = pd.DataFrame(rows).sort_values("group")
df.to_csv(os.path.join(RES, "readouts.csv"), index=False)
np.savez_compressed(
    os.path.join(RES, "lfc_tables.npz"),
    genes=logp.index.to_numpy(), lfc_age=lfc_age.to_numpy().astype(np.float32),
    ageup=ageup.to_numpy(),
    **{k.replace("_", "-"): v for k, v in lfc_perts.items()})

lines = [f"perturbation groups: {len(df) - 1} (n>=30), TFs covered: "
         f"{df[df.direction.isin(['CRA', 'CRI'])].tf.nunique()}",
         "note: R_rej has a global negative shift shared by all guide+ groups",
         "(CRA mean/CRI mean differ; cross-TF rank variation is the validation target)",
         f"R_rej Pearson range: [{df[df.direction != 'none'].r_rej_pearson.min()}, "
         f"{df[df.direction != 'none'].r_rej_pearson.max()}]",
         f"identity_drift_all range: [{df[df.direction != 'none'].identity_drift_all.min()}, "
         f"{df[df.direction != 'none'].identity_drift_all.max()}]",
         f"WT_PD32 vs NT_PERT: r_rej={r_wt:.3f} (p={p_wt:.3g}), identity_drift={id_wt:.3f}",
         "", df[df.direction != "none"].describe().round(3).to_string()]
txt = "\n".join(lines)
with open(os.path.join(RES, "readout_summary.txt"), "w", encoding="utf-8") as f:
    f.write(txt)
print(txt, flush=True)
print("PDX_READOUTS_DONE", flush=True)
