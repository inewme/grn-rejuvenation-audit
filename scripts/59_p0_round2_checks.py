# 59_p0_round2_checks.py: reviewer round-2 P0 computations.
# (A) size-only trivial predictor vs framework predicted drift (identity_axis_combos.csv)
#     -> Spearman(n_factors, readout) vs Spearman(drift_mag, readout), per readout,
#        plus Fisher joint evidence of the SIZE-ONLY predictor with the same
#        permutation joint null machinery as 55 (500 perms).
# (B) OSK-topology rho=0.45 (n=5): Fisher-z 95% CI + exact permutation null (120 perms).
# (C) frontier-max sanity per type: TRUE Pareto-frontier max vs max over selected
#     representatives (predictions.csv) + per-size dir_coupling minima (selection rule).
# (K) lane-stratified Pasta: per valid type, per-lane medians and rejuvenation
#     fractions over all (old lane x PR lane) pairings (min-max).
# Outputs: results/roux_scnym/size_only_control.csv,
#          results/pareto_svz/osk_topology_ci.csv,
#          results/pareto_svz/frontier_max_check.csv,
#          results/svz_lane_stratified_pasta.csv
import warnings
warnings.simplefilter("ignore")
import os, itertools
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, chi2, norm
import anndata as ad

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
N_PERM = 500
rng = np.random.default_rng(42)

# ---------------- (A) size-only control ----------------
c = pd.read_csv(os.path.join(BASE, "results", "roux_scnym", "identity_axis_combos.csv"))
c["n_factors"] = c["combination"].str.len()
readouts = ["readout_expr", "readout_comp", "readout_scnym"]
rows, fisher_rows = [], []
for ds, g in c.groupby("dataset"):
    idx = np.arange(len(g))
    size = g["n_factors"].values
    drift = g["drift_mag"].values
    rhos_obs, ps_obs = {}, {}
    for r in readouts:
        y = g[r].values
        rs, ps = spearmanr(size, y)
        rd, pd_ = spearmanr(drift, y)
        # permutation null for size predictor
        null = [spearmanr(size, y[rng.permutation(idx)])[0] for _ in range(N_PERM)]
        p_perm = float(np.mean(np.abs(null) >= abs(rs)))
        rows.append(dict(dataset=ds, readout=r.replace("readout_", ""),
                         rho_framework_predicted_drift=round(rd, 3),
                         p_framework=round(pd_, 4),
                         rho_size_only=round(rs, 3),
                         p_size_only_nominal=round(ps, 4),
                         p_size_only_perm=p_perm,
                         size_beats_framework=bool(abs(rs) > abs(rd))))
        rhos_obs[r] = rs
        ps_obs[r] = rs + 1e-12  # placeholder replaced below
    # Fisher joint evidence for the SIZE-ONLY predictor (3 readouts, same joint null)
    keys = readouts
    pvals = [spearmanr(size, g[k].values)[1] for k in keys]
    fish_obs = float((-2 * np.log(np.maximum(np.asarray(pvals), 1e-12))).sum())
    fish_null = []
    for _ in range(N_PERM):
        perm = rng.permutation(idx)
        pv = [spearmanr(size, g[k].values[perm])[1] for k in keys]
        fish_null.append(float((-2 * np.log(np.maximum(np.asarray(pv), 1e-12))).sum()))
    fish_emp = float(np.mean(np.asarray(fish_null) >= fish_obs))
    fisher_rows.append(dict(dataset=ds,
                            fisher_size_only_chi2=round(fish_obs, 2),
                            fisher_size_only_p_nominal=round(float(chi2.sf(fish_obs, 6)), 4),
                            fisher_size_only_p_empirical=round(fish_emp, 4),
                            fisher_framework_p_empirical_msc008_adipo0250="see identity_axis_robustness.csv"))
size_only = pd.DataFrame(rows)
size_only.to_csv(os.path.join(BASE, "results", "roux_scnym", "size_only_control.csv"), index=False)
fisher_df = pd.DataFrame(fisher_rows)
fisher_df.to_csv(os.path.join(BASE, "results", "roux_scnym", "size_only_fisher.csv"), index=False)
print("== (A) size-only vs framework ==")
print(size_only.to_string(index=False))
print(fisher_df.to_string(index=False))

# ---------------- (B) OSK-topology rho CI ----------------
m1 = pd.read_csv(os.path.join(BASE, "results", "pareto_svz", "m1_osk_topology_table.csv"))
sub = m1.dropna(subset=["osk_predicted_rej", "measured_PR_rejuv_frac"])
x = sub["osk_predicted_rej"].values
y = sub["measured_PR_rejuv_frac"].values
n = len(x)
r_obs, p_obs = spearmanr(x, y)
# Fisher-z CI (approximate; ties present -> also give exact permutation null)
z = np.arctanh(np.clip(r_obs, -0.9999, 0.9999))
se = np.sqrt(max(n - 3, 1)) ** -1
z_lo, z_hi = z - 1.96 * se, z + 1.96 * se
ci = (float(np.tanh(z_lo)), float(np.tanh(z_hi)))
# exact permutation null: all 120 permutations of y
perms = list(itertools.permutations(range(n)))
if len(perms) > 5000:
    perms = perms[:5000]
null_r = np.array([spearmanr(x, y[list(p)])[0] for p in perms])
p_exact_two = float(np.mean(np.abs(null_r) >= abs(r_obs) - 1e-12))
ci_row = dict(n=n, rho=round(float(r_obs), 3), p_spearman=round(float(p_obs), 3),
              fisherz_ci95_low=round(ci[0], 2), fisherz_ci95_high=round(ci[1], 2),
              perm_null_p95_abs=round(float(np.quantile(np.abs(null_r), 0.95)), 3),
              perm_null_min=round(float(null_r.min()), 2),
              perm_null_max=round(float(null_r.max()), 2),
              p_exact_permutation_two_sided=round(p_exact_two, 3),
              n_permutations=len(perms))
pd.DataFrame([ci_row]).to_csv(
    os.path.join(BASE, "results", "pareto_svz", "osk_topology_ci.csv"), index=False)
print("\n== (B) OSK topology rho CI ==")
print(ci_row)

# ---------------- (C) frontier-max sanity ----------------
types = ["Astrocyte_qNSC", "OPC", "Oligodendrocyte", "Microglia",
         "Neuroblast", "Endothelial", "Cycling"]
pred = pd.read_csv(os.path.join(BASE, "results", "pareto_svz", "predictions.csv"))
rowsC = []
for ty in types:
    fr = pd.read_csv(os.path.join(BASE, "results", "pareto_svz", f"{ty}_pareto_frontier.csv"))
    sel = pred[pred.type == ty]
    dcs = fr.groupby("size")["dir_coupling"].min()
    rowsC.append(dict(
        type=ty, pool_size=int(len(pd.read_csv(
            os.path.join(BASE, "results", "modules_svz", "candidate_pool.csv"))
            .query("type == @ty"))),
        frontier_n=len(fr),
        true_frontier_max_rejuvenation_frac=round(float(fr.rejuvenation_frac.max()), 3),
        selected_representatives_max=round(float(sel.rejuvenation_frac.max()), 3),
        dir_coupling_min_size2=round(float(dcs.get(2, np.nan)), 3),
        dir_coupling_min_size3=round(float(dcs.get(3, np.nan)), 3),
        dir_coupling_min_size4=round(float(dcs.get(4, np.nan)), 3)))
dfC = pd.DataFrame(rowsC)
dfC.to_csv(os.path.join(BASE, "results", "pareto_svz", "frontier_max_check.csv"), index=False)
print("\n== (C) frontier max vs selected-representative max ==")
print(dfC.to_string(index=False))

# ---------------- (K) lane-stratified Pasta ----------------
A = ad.read_h5ad(os.path.join(BASE, "data", "processed", "svz_annotated.h5ad"), backed="r")
obs = A.obs[["cell_type", "condition", "lane", "pastamouse"]].copy()
obs["pastamouse"] = obs["pastamouse"].astype(float)
# categorical dtypes make groupby emit empty-category rows with NaN medians
obs["condition"] = obs["condition"].astype(str)
obs["lane"] = obs["lane"].astype(str)
valid = ["Endothelial", "Astrocyte_qNSC", "Microglia", "Immune_other", "Cycling",
         "ChoroidPlexus", "OPC", "Neutrophil", "Pericyte", "Neuroblast", "Oligodendrocyte"]
obs = obs[obs.cell_type.isin(valid)]
rowsK = []
for ty, g in obs.groupby("cell_type", observed=True):
    med = g.groupby(["condition", "lane"])["pastamouse"].median()
    y_lanes = med.get("young_control", pd.Series(dtype=float))
    o_lanes = med.get("old_control", pd.Series(dtype=float))
    p_lanes = med.get("old_svz_PR", pd.Series(dtype=float))
    if len(o_lanes) == 0 or len(p_lanes) == 0:
        continue
    y_pooled = float(g[g.condition == "young_control"]["pastamouse"].median()) if len(y_lanes) else np.nan
    o_pooled = float(g[g.condition == "old_control"]["pastamouse"].median())
    span = o_pooled - y_pooled
    fr = [float((o_lanes[lo] - p_lanes[lp]) / span) for lo in o_lanes.index for lp in p_lanes.index]
    rowsK.append(dict(
        cell_type=ty,
        young_lane_medians="; ".join(f"{k}={v:.2f}" for k, v in y_lanes.items()),
        old_lane_medians="; ".join(f"{k}={v:.2f}" for k, v in o_lanes.items()),
        PR_lane_medians="; ".join(f"{k}={v:.2f}" for k, v in p_lanes.items()),
        n_lane_pairs=len(fr),
        rejuv_frac_min=round(min(fr), 3), rejuv_frac_max=round(max(fr), 3),
        pooled_frac=round(float((o_pooled - float(g[g.condition == 'old_svz_PR']['pastamouse'].median())) / span), 3)
        if span != 0 else np.nan))
dfK = pd.DataFrame(rowsK)
dfK.to_csv(os.path.join(BASE, "results", "svz_lane_stratified_pasta.csv"), index=False)
print("\n== (K) lane-stratified Pasta rejuvenation ==")
print(dfK.to_string(index=False))
print("59_DONE")
