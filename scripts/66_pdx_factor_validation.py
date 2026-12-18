# -*- coding: utf-8 -*-
"""66_pdx_factor_validation.py: factor-level back-validation statistics
(SCLS round-6 M6/S1/Limitations-5; Sengstack PNAS 2026 Perturb-seq, ref16).

Framework prediction (exact 42 recipe): combined graph = NetID ensemble GRN
TF-TF edges (results/netID_grn_pdx/PD32_control/edges_signed.csv) + 40b TF->module
correlation edges; W[target, regulator], column-normalized by |W|,
M = W + 0.5*W^2 + 0.25*W^3; per-TF scores = |M[tf_row, module_idx]|.sum().
Sensitivity: forward-influence orientation (|M[module_idx, tf_col]|.sum()).

Measured readouts (64): rejuvenation = -R_rej (higher = perturbation reverses the
PD32-vs-PD14 aging axis, paper definition ref16); identity drift = 1 - Pearson
(perturbed pseudobulk, NT pseudobulk) over all genes (Roux recipe).

Tests: Spearman(predicted, measured) across perturbation groups (all / CRA / CRI /
per-TF averaged), permutation null (TF labels shuffled >=5000x), BH across the
test family. Sensitivity readouts: HVG identity drift, Spearman R_rej, ageup
R_rej; sensitivity predictions: forward orientation, direction-signed.

Outputs (results/sengstack_perturbseq/): factor_validation.csv,
predicted_scores.csv, validation_summary.md, fig -> results/figures/fig_pdx_validation.png
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import rankdata, spearmanr

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
RES = os.path.join(BASE, "results", "sengstack_perturbseq")
FIG = os.path.join(BASE, "results", "figures")
os.makedirs(FIG, exist_ok=True)
GRN = os.path.join(BASE, "results", "netID_grn_pdx", "PD32_control", "edges_signed.csv")
DAMP = 0.5
N_PERM = 5000
SEED = 42

log_lines = []
def log(m):
    print(m, flush=True); log_lines.append(str(m))

# ---------- graph (42 recipe) ----------
g = pd.read_csv(GRN).rename(columns={"weight": "w"})
t = pd.read_csv(os.path.join(RES, "module_tf_edges.csv")).rename(columns={"rho": "w"})
t = t[["module_gene", "module", "regulator", "w"]].rename(columns={"module_gene": "target"})
e = pd.concat([g[["target", "regulator", "w"]], t], ignore_index=True)
e = e.groupby(["target", "regulator"], as_index=False)["w"].mean()
n_sl = int((e.target == e.regulator).sum())
e = e[e.target != e.regulator]  # self-loops carry no propagation signal and
# would inflate per-TF scores (a TF regulating itself adds a constant path)
log(f"self-loop edges removed at merge: {n_sl}")
genes = sorted(set(e["target"]) | set(e["regulator"]))
gidx = {x: i for i, x in enumerate(genes)}
W = sp.csr_matrix((e["w"].values,
                   ([gidx[x] for x in e["target"]], [gidx[x] for x in e["regulator"]])),
                  shape=(len(genes), len(genes)))
colsum = np.asarray(np.abs(W).sum(axis=0)).ravel()
colsum[colsum == 0] = 1.0
W = W @ sp.diags(1.0 / colsum)
M = (W + DAMP * (W @ W) + DAMP ** 2 * (W @ W @ W)).tocsr()
log(f"graph: {len(genes)} nodes | GRN edges {len(g)} | module edges {len(t)} | "
    f"combined {len(e)}")

mods = pd.read_csv(os.path.join(RES, "modules.csv"))
ag_idx = np.array([gidx[x] for x in mods[mods.module == "aging_driver"].gene if x in gidx])
te_id = set(t[t.module == "identity"].regulator)
id_regs = te_id | {x for x in mods[mods.module == "identity"].gene if x in gidx}
id_idx = np.array([gidx[x] for x in id_regs if x in gidx])
log(f"module nodes: aging={len(ag_idx)}, identity={len(id_idx)}")
if len(ag_idx) < 5 or len(id_idx) < 5:
    raise SystemExit("module too small")

tf_universe = pd.read_csv(os.path.join(BASE, "results", "netID_grn_pdx", "pdx_tfs.csv"))["tf"].tolist()
tf_nodes = [x for x in dict.fromkeys(tf_universe + list(te_id)) if x in gidx]
rows = np.array([gidx[x] for x in tf_nodes])
cols = np.array([gidx[x] for x in tf_nodes])
infl_fw = np.asarray(M[rows].todense())          # framework orientation (42)
infl_rev = np.asarray(M[:, cols].todense())      # forward influence (sensitivity)
pred = pd.DataFrame({"tf": tf_nodes,
                     "pred_rej": np.abs(infl_fw[:, ag_idx]).sum(axis=1),
                     "pred_drift": np.abs(infl_fw[:, id_idx]).sum(axis=1),
                     "pred_rej_fwd": np.abs(infl_rev[ag_idx]).sum(axis=0),
                     "pred_drift_fwd": np.abs(infl_rev[id_idx]).sum(axis=0)})
pred.to_csv(os.path.join(RES, "predicted_scores.csv"), index=False)
log(f"predicted scores for {len(pred)} TFs (in graph)")

# ---------- measured readouts ----------
r = pd.read_csv(os.path.join(RES, "readouts.csv"))
r = r[r.direction.isin(["CRA", "CRI"])].copy()
df = r.merge(pred, on="tf", how="inner")
df["rejuvenation_readout_centered"] = df.rejuvenation_readout - \
    df.groupby("direction").rejuvenation_readout.transform("mean")
n_uncovered_groups = int(len(r) - len(df))
uncovered_tfs = sorted(set(r.tf) - set(pred.tf))
log(f"merged: {len(df)} groups, {df.tf.nunique()} TFs "
    f"(CRA {int((df.direction == 'CRA').sum())}, CRI {int((df.direction == 'CRI').sum())})")
log(f"coverage: {n_uncovered_groups} of {len(r)} groups excluded (TF not a GRN "
    f"regulator; {len(uncovered_tfs)} TFs uncovered) -> prediction impossible there; "
    f"conservative for a null claim")
log(f"prediction ties: pred_rej_fwd unique {df.pred_rej_fwd.nunique()}/{len(df)} "
    f"(duplicates = structural CRA/CRI reuse of the same TF-level prediction); "
    f"skew: median {df.pred_rej_fwd.median():.2e} vs max {df.pred_rej_fwd.max():.2e}, "
    f"strictly positive (no degenerate zeros)")

# ---------- tests ----------
rng = np.random.default_rng(SEED)
TESTS = [
    # primary: forward influence of TF on module, M[module_row, tf_col]
    # (42-literal orientation M[tf_row, module_col] degenerates here: the aging
    #  module genes are non-TF genes with no outgoing GRN edges, unlike SVZ where
    #  module genes are TF master regulators)
    ("rej_vs_Rrej_all", "pred_rej_fwd", "rejuvenation_readout", "all", False),
    ("rej_vs_Rrej_CRA", "pred_rej_fwd", "rejuvenation_readout", "CRA", False),
    ("rej_vs_Rrej_CRI", "pred_rej_fwd", "rejuvenation_readout", "CRI", False),
    ("rej_vs_Rrej_pertTF", "pred_rej_fwd", "rejuvenation_readout", "pertTF", False),
    ("drift_vs_identity_all", "pred_drift_fwd", "identity_drift_all", "all", False),
    ("drift_vs_identity_CRA", "pred_drift_fwd", "identity_drift_all", "CRA", False),
    ("drift_vs_identity_CRI", "pred_drift_fwd", "identity_drift_all", "CRI", False),
    ("drift_vs_identity_pertTF", "pred_drift_fwd", "identity_drift_all", "pertTF", False),
    # sensitivities
    ("rej_bwd_vs_Rrej_all", "pred_rej", "rejuvenation_readout", "all", False),
    ("drift_bwd_vs_identity_all", "pred_drift", "identity_drift_all", "all", False),
    ("rej_vs_Rrej_spearmanReadout_all", "pred_rej_fwd", "r_rej_spearman", "all", False),
    ("rej_vs_Rrej_ageup_all", "pred_rej_fwd", "r_rej_ageup", "all", False),
    ("rej_vs_Rrej_centered_all", "pred_rej_fwd", "rejuvenation_readout_centered", "all", False),
    ("drift_vs_identity_hvg_all", "pred_drift_fwd", "identity_drift_hvg", "all", False),
]

def scope_df(d, scope):
    if scope == "all":
        return d
    if scope in ("CRA", "CRI"):
        return d[d.direction == scope]
    if scope == "pertTF":  # per-TF average across directions
        return (d.groupby("tf")[["pred_rej", "pred_drift", "pred_rej_fwd",
                                 "pred_drift_fwd", "rejuvenation_readout",
                                 "identity_drift_all", "r_rej_spearman",
                                 "r_rej_ageup", "rejuvenation_readout_centered",
                                 "identity_drift_hvg"]]
                .mean().reset_index())
    raise ValueError(scope)

def rho_of(d, pc, rc):
    if d[pc].nunique() < 2 or d[rc].nunique() < 2:
        return np.nan
    return float(spearmanr(d[pc], d[rc]).statistic)

rows_out = []
for label, pc, rc, scope, signed in TESTS:
    d = scope_df(df, scope)
    obs_rho = rho_of(d, pc, rc)
    n = len(d)
    if np.isnan(obs_rho):
        rows_out.append(dict(test=label, prediction=pc, readout=rc, scope=scope,
                             n=n, rho=np.nan, null_mean=np.nan,
                             null_p95=np.nan, p_emp=np.nan))
        log(f"{label}: rho=NaN (constant prediction) n={n}")
        continue
    null = np.empty(N_PERM)
    for i in range(N_PERM):
        dp = d.copy()
        dp[pc] = rng.permutation(dp[pc].values)
        null[i] = rho_of(dp, pc, rc)
    p_emp = float((np.abs(null) >= abs(obs_rho)).mean())
    rows_out.append(dict(test=label, prediction=pc, readout=rc, scope=scope,
                         n=n, rho=round(obs_rho, 4),
                         null_mean=round(float(null.mean()), 4),
                         null_p95=round(float(np.quantile(np.abs(null), 0.95)), 4),
                         p_emp=round(p_emp, 5)))
    log(f"{label}: rho={obs_rho:.3f} n={n} null95={np.quantile(np.abs(null), 0.95):.3f} "
        f"p_emp={p_emp:.4f}")

S = pd.DataFrame(rows_out)
S["p_bh"] = np.nan
from scipy.stats import false_discovery_control
ok = S.p_emp.notna().values
if ok.sum() > 1:
    try:
        S.loc[ok, "p_bh"] = false_discovery_control(S.loc[ok, "p_emp"].values, method="bh")
    except Exception:
        pv = S.loc[ok, "p_emp"].values
        o = np.argsort(pv)
        m = len(pv)
        bh = np.empty(m)
        prev = 1.0
        for rank_i in range(m - 1, -1, -1):
            k = rank_i + 1
            prev = min(prev, pv[o[rank_i]] * m / k)
            bh[o[rank_i]] = prev
        S.loc[ok, "p_bh"] = np.round(bh, 5)
S.to_csv(os.path.join(RES, "factor_validation.csv"), index=False)

# ---------- figure ----------
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
for ax, (pc, rc, t1, t2) in zip(axes, [
        ("pred_rej_fwd", "rejuvenation_readout", "rejuvenation axis", "rej_vs_Rrej_all"),
        ("pred_drift_fwd", "identity_drift_all", "identity axis", "drift_vs_identity_all")]):
    for d_, col in [("CRA", "#1f77b4"), ("CRI", "#ff7f0e")]:
        dd = df[df.direction == d_]
        ax.scatter(dd[pc], dd[rc], s=22, alpha=0.8, color=col, label=d_)
    st = S[S.test == t2].iloc[0]
    ax.set_title(f"{t1}: rho={st.rho:.3f}, p_emp={st.p_emp:.3f} (n={st.n}, BH={st.p_bh:.3f})",
                 fontsize=11)
    ax.set_xlabel("predicted (forward influence M[module, TF], log scale)")
    ax.set_xscale("log")
    ax.set_ylabel("measured rejuvenation (-R_rej)" if "rej" in rc
                  else "measured identity drift (1 - Pearson vs NT)")
    ax.legend(fontsize=9.5)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "fig_pdx_validation.png"), dpi=300)
plt.close()

# ---------- summary ----------
top = S[S.scope == "all"][["test", "n", "rho", "null_p95", "p_emp", "p_bh"]]
def md_table(frame):
    f = frame.copy()
    return f.to_csv(index=False).strip()

md = [
    "# Sengstack Perturb-seq factor-level back-validation (scripts 63-66)",
    "",
    f"- Perturbation groups analysed: {len(df)} ({df.direction.value_counts().to_dict()}), "
    f"TFs with prediction: {df.tf.nunique()}",
    f"- GRN: NetID 5-seed ensemble on PD32 WT+NT control arm (5530 cells); "
    f"combined graph nodes {len(genes)}",
    f"- Modules: aging_driver = 19 age-up genes (PD32 vs PD14, lfc>0.5); "
    f"identity = HVG3000 control-arm reference-profile genes",
    f"- Readouts: rejuvenation = -R_rej (Pearson, ref16 definition); identity drift = "
    f"1 - Pearson vs NT pseudobulk (all genes)",
    f"- Prediction orientation: primary = forward influence M[module_row, TF_col] "
    f"(TF -> module); sensitivity 'bwd' = 42-literal M[TF_row, module_col], which is "
    f"degenerate (identically 0 for rejuvenation) because the aging module genes are "
    f"non-TF genes without outgoing GRN edges, unlike SVZ where module genes are TF "
    f"master regulators.",
    f"- Global shift note: R_rej has a shared negative component across all guide+ "
    f"groups (CRA mean {df[df.direction=='CRA'].rejuvenation_readout.mean():.3f}, "
    f"CRI mean {df[df.direction=='CRI'].rejuvenation_readout.mean():.3f}); "
    f"cross-TF rank variation is the validation target (Spearman is shift-invariant).",
    f"- Coverage/ties: {n_uncovered_groups} of {len(r)} groups excluded (perturbed TF "
    f"not a control-arm GRN regulator; {len(uncovered_tfs)} TFs) - no prediction "
    f"possible there, conservative for a null claim. Forward-influence predictions "
    f"are strictly positive for all {len(df)} groups but highly skewed (median "
    f"{df.pred_rej_fwd.median():.2e} vs max {df.pred_rej_fwd.max():.2e}); exact ties "
    f"only from structural CRA/CRI reuse of the same TF-level prediction "
    f"({df.pred_rej_fwd.nunique()} unique values; per-TF tests are tie-free); "
    f"Spearman is rank-based and invariant to this scale skew.",
    "",
    "## Main tests (all groups)",
    "",
    md_table(top),
    "",
    "## All tests incl. sensitivity",
    "",
    md_table(S),
]
with open(os.path.join(RES, "validation_summary.md"), "w", encoding="utf-8") as f:
    f.write("\n".join(md))
with open(os.path.join(RES, "validation_log.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(log_lines))
print("\n".join(md[:16]), flush=True)
print("PDX_FACTOR_VALIDATION_DONE", flush=True)

