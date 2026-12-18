# -*- coding: utf-8 -*-
"""68_power_and_strength_audit.py: post-hoc audit of the Section-2.8 factor-level
tests (Sengstack PNAS 2026 Perturb-seq), two parts.

Part A - formal power / detection limits of the rank tests:
  (i)  Fisher-z 80%-power minimum detectable |rho| (alpha=.05, two-sided) for
       each test scope (per-TF n=109 primary, all n=187, CRA n=89, CRI n=98);
  (ii) simulation-based detection rates on the EMPIRICAL prediction
       distribution (per-TF pred_drift_fwd, n=109; 2000 sims per true rho;
       Spearman + Fisher-z test), including the false-positive rate at rho=0;
  (iii) readout internal validity: CRA vs CRI mode effects (Mann-Whitney) and
       readout-variant concordance (Spearman).

Part B - perturbation-strength audit of the identity readout (M2b):
  strength per group = mean |log2FC| / n(|lfc|>0.25) versus NT_PERT from
  log_pseudobulk.csv; Spearman(strength, readouts); variance share (R^2);
  prediction re-tested against the strength-regressed residual of each readout
  (all-groups and per-TF, 5,000 permutations).

Inputs : results/sengstack_perturbseq/{readouts.csv, predicted_scores.csv,
         log_pseudobulk.csv}
Outputs: results/power_strength_audit.csv (+ console summary)
"""
import os

import numpy as np
import pandas as pd
from scipy.stats import chi2, mannwhitneyu, norm, spearmanr

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
RES = os.path.join(BASE, "results", "sengstack_perturbseq")
N_PERM = 5000
SEED = 42
N_SIM = 2000

rng = np.random.default_rng(SEED)
rows_out = []


def log(m):
    print(m, flush=True)


def perm_p(x, y, n_perm=N_PERM):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    obs = spearmanr(x, y).statistic
    hits = 0
    for _ in range(n_perm):
        rr = spearmanr(x, rng.permutation(y)).statistic
        if abs(rr) >= abs(obs) - 1e-12:
            hits += 1
    return obs, (hits + 1) / (n_perm + 1)


def resid(y, x):
    b, a = np.polyfit(x, y, 1)
    return y - (a + b * x)


# ---------- data ----------
pred = pd.read_csv(os.path.join(RES, "predicted_scores.csv"))
r = pd.read_csv(os.path.join(RES, "readouts.csv"))
r = r[r.direction.isin(["CRA", "CRI"])].copy()
df = r.merge(pred, on="tf", how="inner")
log(f"covered groups: {len(df)}, TFs: {df.tf.nunique()}")

# ---------- Part B: strength from log pseudobulk ----------
lp = pd.read_csv(os.path.join(RES, "log_pseudobulk.csv"))
nt_col = "NT_PERT"
strength = {}
for col in lp.columns:
    if col in ("gene", nt_col) or col.startswith("WT_"):
        continue
    d = lp[col].values - lp[nt_col].values
    tf, direction = col.rsplit("_", 2)[0], col.rsplit("_", 2)[1]
    strength[f"{tf}_{direction}_PERT"] = dict(
        mean_abs_lfc=float(np.abs(d).mean()),
        n_de250=int((np.abs(d) > 0.25).sum()),
        sd_lfc=float(d.std()),
    )
st = pd.DataFrame.from_dict(strength, orient="index")
st.index.name = "group"
st = st.reset_index()
df = df.merge(st, on="group", how="left")
assert df["mean_abs_lfc"].notna().all()
log(f"strength merged for {len(df)} groups")

# strength vs readouts
for s in ["mean_abs_lfc", "n_de250", "sd_lfc"]:
    for ycol in ["identity_drift_all", "identity_drift_hvg",
                 "rejuvenation_readout", "pred_drift_fwd", "pred_rej_fwd"]:
        rho = spearmanr(df[s], df[ycol]).statistic
        rows_out.append(dict(part="B_strength", test=f"rho({s},{ycol})",
                             scope="all", n=len(df), value=round(rho, 3)))
    r2 = np.corrcoef(df[s], df["identity_drift_all"])[0, 1] ** 2
    rows_out.append(dict(part="B_strength", test=f"R2({s},identity_drift_all)",
                         scope="all", n=len(df), value=round(r2, 3)))
    log(f"{s}: rho vs identity_drift_all={spearmanr(df[s], df.identity_drift_all).statistic:+.3f}, "
        f"R2={r2:.3f}")

# residual re-tests
tf_mean = df.groupby("tf")[["pred_rej_fwd", "pred_drift_fwd", "identity_drift_all",
                             "identity_drift_hvg", "rejuvenation_readout",
                             "mean_abs_lfc", "n_de250"]].mean().reset_index()
for scope, d in [("all", df), ("pertTF", tf_mean)]:
    for s in ["mean_abs_lfc", "n_de250"]:
        for pc, rc, label in [("pred_drift_fwd", "identity_drift_all", "identity"),
                              ("pred_rej_fwd", "rejuvenation_readout", "rejuvenation")]:
            res = resid(d[rc].values, d[s].values)
            rho, p = perm_p(d[pc].values, res)
            rows_out.append(dict(part="B_residual", test=f"rho({pc},{rc}_resid|{s})",
                                 scope=scope, n=len(d), value=round(rho, 3),
                                 p_perm=round(p, 4)))
            log(f"[{scope}] resid({label}|{s}): rho({pc})={rho:+.3f}, p={p:.3f}")

# ---------- Part A: power ----------
log("\nFisher-z 80% power minimum detectable |rho| (alpha=.05 two-sided):")
z_a, z_b = norm.ppf(0.975), norm.ppf(0.80)
for n, scope in [(109, "pertTF(primary)"), (187, "all"), (89, "CRA"), (98, "CRI")]:
    rho_min = np.tanh((z_a + z_b) / np.sqrt(n - 3))
    rows_out.append(dict(part="A_power", test="fisher_z_min_detectable_rho",
                         scope=scope, n=n, value=round(rho_min, 3)))
    log(f"  n={n:4d} ({scope:16s}): |rho| >= {rho_min:.3f}")

# simulation on the empirical per-TF prediction distribution
x = tf_mean.pred_drift_fwd.values
rks = x.argsort().argsort() / (len(x) - 1)
zpred = norm.ppf(np.clip(rks, 1e-4, 1 - 1e-4))
n = len(zpred)
log(f"\nSimulated detection rates (alpha=.05 two-sided, n={n}, {N_SIM} sims, "
    f"empirical prediction distribution):")
for rho_true in [0.0, 0.1, 0.15, 0.2, 0.27, 0.3, 0.5, 0.7]:
    hits = 0
    for _ in range(N_SIM):
        y = rho_true * zpred + np.sqrt(max(0.0, 1 - rho_true ** 2)) * rng.normal(size=n)
        r_obs = spearmanr(zpred, y).statistic
        p = 2 * (1 - norm.cdf(abs(np.arctanh(np.clip(r_obs, -0.999, 0.999))) * np.sqrt(n - 3)))
        hits += p < 0.05
    rows_out.append(dict(part="A_power", test=f"sim_detection_rho{rho_true}",
                         scope="pertTF(primary)", n=n, value=round(hits / N_SIM, 3)))
    log(f"  true rho={rho_true:.2f}: detection rate = {hits / N_SIM:.3f}")

# internal validity: mode effect + concordance
for col in ["rejuvenation_readout", "identity_drift_all"]:
    cra, cri = df[df.direction == "CRA"][col], df[df.direction == "CRI"][col]
    u = mannwhitneyu(cra, cri)
    rows_out.append(dict(part="A_validity", test=f"mode_effect({col})",
                         scope="all", n=len(df),
                         value=round(float(u.pvalue), 8)))
    log(f"mode effect {col}: CRA {cra.mean():.3f} vs CRI {cri.mean():.3f}, MW p={u.pvalue:.2e}")
for a, b in [("rejuvenation_readout", "r_rej_spearman"),
             ("identity_drift_all", "identity_drift_hvg")]:
    rho = spearmanr(df[a], df[b]).statistic
    rows_out.append(dict(part="A_validity", test=f"concordance({a},{b})",
                         scope="all", n=len(df), value=round(rho, 3)))
    log(f"concordance rho({a},{b}) = {rho:.3f}")

out = pd.DataFrame(rows_out)
out_path = os.path.join(BASE, "results", "power_strength_audit.csv")
out.to_csv(out_path, index=False)
log(f"\nwritten: {out_path}")
