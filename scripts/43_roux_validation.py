# 43_roux_validation.py (research plan 4.3)
# Validation on Roux 2022 Yamanaka factor subset screen (go/no-go).
# Framework prediction on the UNtreated baseline GRN (Aged_NT) -- non-circular:
#   signed rejuvenation  = signed propagated influence on aging module (negative = younger)
#   magnitude capacity   = |influence| on aging module (regulatory access)
#   identity drift       = |influence| on identity module (stable young/aged program)
# Aging module  = genes log2FC(Aged_NT vs Young_NT) > 0.5 (pseudobulk, GRN genes)
# Identity mod  = top-quartile expression genes with |log2FC| < 0.25 (stable program)
# Compare rankings vs observed pasta_shift_aged / identity_drift_aged (Spearman + null).
# Output: results/roux_validation/
import os, string
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc
from scipy.stats import spearmanr

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
OUT = os.path.join(BASE, "results", "roux_validation")
os.makedirs(OUT, exist_ok=True)
DAMP = 0.5
FACTOR = {"S": "Sox2", "O": "Pou5f1", "K": "Klf4", "M": "Myc"}
N_NULL = 500

gt = pd.read_csv(os.path.join(BASE, "results", "roux_ground_truth.csv"))

def pseudobulk(ds):
    a = sc.read_h5ad(os.path.join(BASE, "data", "raw", f"GSE176206_{ds}.h5ad"))
    mx = (a.X.data.max() if sp.issparse(a.X) else a.X.max())
    if mx > 30:
        sc.pp.normalize_total(a, target_sum=1e4)
        sc.pp.log1p(a)
    syms = pd.Index([str(v).rsplit("-", 1)[0] if str(v).rsplit("-", 1)[-1] in ("0", "1") else str(v)
                     for v in a.var_names])
    gid = next((c for c in ["gene_id", "gene_id-0"] if c in a.var.columns), None)
    ids = a.var[gid].astype(str).values if gid else syms.astype(str)
    keep = ~pd.Series(ids).duplicated().values
    X = (a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X))[:, keep]
    combos = a.obs["combination_short"].astype(str).values
    ages = a.obs["age"].astype(str).values
    groups = {}
    for cb in pd.unique(combos):
        for ag in pd.unique(ages):
            m = np.where((combos == cb) & (ages == ag))[0]
            if len(m):
                groups[(cb, ag)] = np.asarray(X[m].mean(axis=0)).ravel()
    genes = syms[keep].astype(str)
    del a
    return genes, groups

def load_grn(ds):
    f = os.path.join(BASE, "results", "netID_grn_roux", f"{ds.replace('_screen','')}_Aged_NT", "edges_signed.csv")
    e = pd.read_csv(f)
    genes = sorted(set(e["target"]) | set(e["regulator"]))
    gidx = {g: i for i, g in enumerate(genes)}
    W = sp.csr_matrix((e["weight"].values,
                       ([gidx[t] for t in e["target"]], [gidx[r] for r in e["regulator"]])),
                      shape=(len(genes), len(genes)))
    cs = np.asarray(np.abs(W).sum(axis=0)).ravel()
    cs[cs == 0] = 1.0
    W = W @ sp.diags(1.0 / cs)
    M = (W + DAMP * (W @ W) + DAMP ** 2 * (W @ W @ W)).tocsr()
    return genes, gidx, M

def combo_score(factors, gidx, M, mod_idx):
    ok = [g for g in factors if g in gidx]
    if not ok:
        return None
    infl = np.asarray(M[[gidx[g] for g in ok]].todense()).sum(axis=0)
    return float(infl[mod_idx].sum())

rows_all, summary = [], []
for ds in ["msc_screen", "adipo_screen"]:
    print(f"\n===== {ds} =====", flush=True)
    genes, groups = pseudobulk(ds)
    young, aged_nt = groups[("NT", "Young")], groups[("NT", "Aged")]
    ln2 = np.log(2.0)
    lfc = (aged_nt - young) / ln2       # log1p data: log2FC ~ diff / ln(2)
    meanexpr = (np.expm1(young) + np.expm1(aged_nt)) / 2
    grn_genes, gidx, M = load_grn(ds)
    gin = {g: i for i, g in enumerate(genes) if g in gidx}
    print(f"GRN nodes={len(grn_genes)}, lfc quantiles={np.round(np.quantile([lfc[gin[g]] for g in grn_genes if g in gin],[.5,.75,.9,.95,.99]),3)}", flush=True)
    ag_thresh = max(0.25, float(np.quantile([lfc[gin[g]] for g in grn_genes if g in gin], 0.9)))
    ag_idx = np.array([gidx[g] for g in grn_genes if g in gin and lfc[gin[g]] > ag_thresh])
    q75 = np.quantile(meanexpr, 0.75)
    id_idx = np.array([gidx[g] for g in grn_genes
                       if g in gin and abs(lfc[gin[g]]) < 0.25 and meanexpr[gin[g]] >= q75])
    print(f"GRN nodes={len(grn_genes)}, aging module={len(ag_idx)}, identity module={len(id_idx)}", flush=True)

    g = gt[gt.dataset == ds]
    pred = []
    for r in g.itertuples():
        if r.combination == "NT":
            continue
        factors = [FACTOR[c] for c in r.combination]
        ok = [f for f in factors if f in gidx]
        if len(ok) < len(factors):
            print(f"[warn] {r.combination}: missing in GRN -> {set(factors)-set(ok)}", flush=True)
        infl = np.asarray(M[[gidx[f] for f in ok]].todense()).sum(axis=0)
        pred.append(dict(dataset=ds, combination=r.combination,
                         rej_signed=-float(infl[ag_idx].sum()),      # negative influence = younger
                         rej_mag=float(np.abs(infl[ag_idx]).sum()),
                         drift_mag=float(np.abs(infl[id_idx]).sum()),
                         pasta_shift_aged=r.pasta_shift_aged,
                         identity_drift_aged=r.identity_drift_aged))
    P = pd.DataFrame(pred)
    rows_all.append(P)

    # rankings vs observed (exclude NT already)
    rho_s, p_s = spearmanr(P.rej_signed, P.pasta_shift_aged)          # expect negative rho
    rho_m, p_m = spearmanr(P.rej_mag, -P.pasta_shift_aged)            # capacity vs |shift|
    rho_d, p_d = spearmanr(P.drift_mag, P.identity_drift_aged)
    # null model: random same-size TF sets -> distribution of ranking correlation
    rng = np.random.default_rng(42)
    tf_pool = [g for g in grn_genes if g in gidx]
    sz = [sum(1 for c in r.combination if c != "N") for r in P.itertuples()]
    null_rhos_s, null_rhos_d = [], []
    for _ in range(N_NULL):
        ps, pd_ = [], []
        for k in sz:
            fs = list(rng.choice(tf_pool, size=k, replace=False))
            ii = np.asarray(M[[gidx[f] for f in fs]].todense()).sum(axis=0)
            ps.append(-float(ii[ag_idx].sum()))
            pd_.append(float(np.abs(ii[id_idx]).sum()))
        null_rhos_s.append(spearmanr(ps, P.pasta_shift_aged.values)[0])
        null_rhos_d.append(spearmanr(pd_, P.identity_drift_aged.values)[0])
    p_null_s = float(np.mean(np.abs(null_rhos_s) >= abs(rho_s)))
    p_null_d = float(np.mean(np.abs(null_rhos_d) >= abs(rho_d)))
    P.to_csv(os.path.join(OUT, f"{ds}_predictions.csv"), index=False)
    summary.append(dict(dataset=ds, n_combos=len(P),
                        rho_signed_vs_shift=rho_s, p_signed=p_s,
                        rho_mag_vs_absshift=rho_m, p_mag=p_m,
                        rho_drift_vs_iddrift=rho_d, p_drift=p_d,
                        null_rho_signed_p95=round(float(np.quantile(np.abs(null_rhos_s), 0.95)), 3),
                        null_rho_drift_p95=round(float(np.quantile(np.abs(null_rhos_d), 0.95)), 3),
                        p_null_signed=p_null_s, p_null_drift=p_null_d))
    print(P.to_string(), flush=True)

pd.concat(rows_all, ignore_index=True).to_csv(os.path.join(OUT, "all_predictions.csv"), index=False)
S = pd.DataFrame(summary)
S.to_csv(os.path.join(OUT, "validation_summary.csv"), index=False)
print("\n", S.to_string(), flush=True)
print("ROUX_VALIDATION_DONE", flush=True)
