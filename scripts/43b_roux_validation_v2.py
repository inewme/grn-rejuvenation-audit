# 43b_roux_validation_v2.py (research plan 4.3, direction-aware variants)
# After 43's magnitude/GRN proxy failed combo-ranking validation, test cheap
# direction-aware prediction variants before accepting the negative narrative.
#   V1 factor_mean      : per-factor spearman(expr, aging-module score) in Aged_NT cells
#                         -> combo prediction = mean over members (size-normalized)
#   V2 dose_weighted    : V1 weighted by measured overexpression of each factor in
#                         the combo's cells (direction from NT cells, dose from screen)
#   V3 grn_norm_signed  : GRN signed propagation sum / n_factors (size-normalized)
#   V4 grn_mag_norm     : GRN |influence| sum / n_factors
# All evaluated as Spearman vs pasta_shift_aged over the 15 combos (no NT).
# Output: results/roux_validation/variant_comparison.csv
import os
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import spearmanr

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
OUT = os.path.join(BASE, "results", "roux_validation")
FACTOR = {"S": "Sox2", "O": "Pou5f1", "K": "Klf4", "M": "Myc"}
N_NULL = 2000

gt = pd.read_csv(os.path.join(BASE, "results", "roux_ground_truth.csv"))

def load_expr(ds):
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
    genes = syms[keep].astype(str)
    meta = a.obs[["combination_short", "age"]].astype(str).copy()
    gpos = {g: i for i, g in enumerate(genes)}
    del a
    return X, gpos, meta

def grn_load(ds):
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
    M = (W + 0.5 * (W @ W) + 0.25 * (W @ W @ W)).tocsr()
    return genes, gidx, M

def spearman_perm(x, y, n=N_NULL, seed=42):
    rho, p = spearmanr(x, y)
    rng = np.random.default_rng(seed)
    null = [spearmanr(x, rng.permutation(y))[0] for _ in range(n)]
    p_perm = float(np.mean(np.abs(null) >= abs(rho)))
    return float(rho), float(p_perm), float(np.quantile(np.abs(null), 0.95))

rows = []
for ds in ["msc_screen", "adipo_screen"]:
    print(f"\n===== {ds} =====", flush=True)
    X, gpos, meta = load_expr(ds)
    genes_sym = list(gpos.keys())
    # pseudobulk for module definition
    combos = meta["combination_short"].values
    ages = meta["age"].values
    def bulk(cb, ag):
        m = np.where((combos == cb) & (ages == ag))[0]
        return np.asarray(X[m].mean(axis=0)).ravel()
    young, aged_nt = bulk("NT", "Young"), bulk("NT", "Aged")
    ln2 = np.log(2.0)
    lfc = (aged_nt - young) / ln2
    # aging module genes: lfc > max(0.25, q90 of lfc), present anywhere
    thr = max(0.25, float(np.quantile(lfc, 0.9)))
    ag_genes = [g for g in genes_sym if lfc[gpos[g]] > thr]
    ag_idx = np.array([gpos[g] for g in ag_genes])
    ag_set = set(ag_genes)
    print(f"aging module genes={len(ag_idx)} (thr={thr:.3f})", flush=True)

    # per-cell aging module score
    score = np.asarray(X[:, ag_idx].mean(axis=1)).ravel()

    # V1/V2: per-factor aging correlation in Aged_NT cells only (non-circular direction)
    nt_mask = (combos == "NT") & (ages == "Aged")
    r_f = {}
    for letter, gname in FACTOR.items():
        if gname not in gpos:
            print(f"[warn] {gname} not in var"); r_f[letter] = 0.0; continue
        v = np.asarray(X[nt_mask, gpos[gname]].todense()).ravel()
        r_f[letter] = float(spearmanr(v, score[nt_mask])[0])
    print("factor-aging correlations (Aged NT cells):", {k: round(v, 3) for k, v in r_f.items()}, flush=True)

    # measured overexpression per factor per combo (Aged cells)
    dose = {}
    for cb in pd.unique(combos):
        if cb == "NT" or "Young" in cb:
            continue
        m = (combos == cb) & (ages == "Aged")
        dose[cb] = {}
        for letter, gname in FACTOR.items():
            if gname not in gpos:
                dose[cb][letter] = 1.0; continue
            v_combo = float(np.asarray(X[m, gpos[gname]].mean(axis=0)).ravel()[0]) if m.sum() else 0.0
            v_nt = float(np.asarray(X[(combos == "NT") & (ages == "Aged"), gpos[gname]].mean(axis=0)).ravel()[0])
            dose[cb][letter] = (v_combo + 1) / (v_nt + 1)

    # V3/V4: GRN propagation (from 43)
    grn_genes, gidx, M = grn_load(ds)
    ag_grn = np.array([gidx[g] for g in ag_set if g in gidx])
    print(f"GRN nodes={len(grn_genes)}, aging in GRN={len(ag_grn)}", flush=True)

    g = gt[gt.dataset == ds]
    recs = []
    for r in g.itertuples():
        if r.combination == "NT":
            continue
        letters = [c for c in r.combination]
        factors = [FACTOR[c] for c in letters]
        v1 = float(np.mean([r_f[c] for c in letters]))
        v2 = float(np.sum([r_f[c] * np.log2(dose[r.combination][c]) for c in letters]) / len(letters))
        ok = [f for f in factors if f in gidx]
        infl = np.asarray(M[[gidx[f] for f in ok]].todense()).sum(axis=0)
        v3 = -float(infl[ag_grn].sum()) / len(letters)
        v4 = float(np.abs(infl[ag_grn]).sum()) / len(letters)
        recs.append(dict(dataset=ds, combination=r.combination, pasta_shift_aged=r.pasta_shift_aged,
                         V1_factor_mean=v1, V2_dose_weighted=v2, V3_grn_norm_signed=v3, V4_grn_mag_norm=v4))
    P = pd.DataFrame(recs)
    P.to_csv(os.path.join(OUT, f"{ds}_variant_predictions.csv"), index=False)

    y = P.pasta_shift_aged.values
    for v in ["V1_factor_mean", "V2_dose_weighted", "V3_grn_norm_signed", "V4_grn_mag_norm"]:
        x = P[v].values
        if v.startswith("V1") or v == "V2_dose_weighted":
            rho, pp, n95 = spearman_perm(x, -y)   # expect positive: higher corr -> younger
        else:
            rho, pp, n95 = spearman_perm(x, y)    # V3: negative influence -> negative shift
        rows.append(dict(dataset=ds, variant=v, rho_vs_shift_directional=rho, p_perm=pp,
                         null_abs_rho_p95=n95, n=len(P)))
    print(P.to_string(), flush=True)

R = pd.DataFrame(rows)
R.to_csv(os.path.join(OUT, "variant_comparison.csv"), index=False)
print("\n", R.to_string(), flush=True)
print("ROUX_VALIDATION_V2_DONE", flush=True)
