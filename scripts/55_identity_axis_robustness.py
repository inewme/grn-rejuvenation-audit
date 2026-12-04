# 55_identity_axis_robustness.py: reviewer M2 fixes.
#  (a) permutation JOINT null for Fisher combination (500 perms of combo labels,
#      all readouts broken simultaneously -> empirical Fisher p)
#  (b) adipo composition readout computed (was msc-only; reviewer M2b) using the
#      exact 13b recipe (HVG3000 cell_ranger, PCA50, leiden 1.0, L2 vs same-age NT)
#  (c1) within-size Spearman (singles n=4 / doubles n=6 / triples n=4 / quad n=1)
#  (c2) SOKM predicted drift vs 500 random same-size TF sets on the same GRN
#  (c3) circularity control: predictions recomputed on Young_NT GRN
#  pairwise readout correlations reported.
# Output: results/roux_scnym/identity_axis_robustness.csv (+ printed report)
import warnings
warnings.simplefilter("ignore")
import os
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import spearmanr, chi2

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
OUT = os.path.join(BASE, "results", "roux_scnym")
FACTOR = {"S": "Sox2", "O": "Pou5f1", "K": "Klf4", "M": "Myc"}
N_PERM = 500
rng = np.random.default_rng(42)

gt = pd.read_csv(os.path.join(BASE, "results", "roux_ground_truth.csv"))
pv = pd.read_csv(os.path.join(BASE, "results", "roux_validation", "all_predictions.csv"))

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

def grn_load(ds, cond="Aged_NT"):
    f = os.path.join(BASE, "results", "netID_grn_roux", f"{ds.replace('_screen','')}_{cond}", "edges_signed.csv")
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

def modules_and_drift(ds, cond, X, gpos, meta):
    """Replicate 43 exactly: aging/identity modules from aged-vs-young NT; drift per combo."""
    combos, ages = meta["combination_short"].values, meta["age"].values
    def bulk(cb, ag):
        m = np.where((combos == cb) & (ages == ag))[0]
        return np.asarray(X[m].mean(axis=0)).ravel()
    young, aged_nt = bulk("NT", "Young"), bulk("NT", "Aged")
    ln2 = np.log(2.0)
    lfc = (aged_nt - young) / ln2
    meanexpr = np.asarray(X[np.where(ages == "Aged")[0]].mean(axis=0)).ravel()
    grn_genes, gidx, M = grn_load(ds, cond)
    gin = {g: i for i, g in enumerate(grn_genes) if g in gidx}
    ag_thresh = max(0.25, float(np.quantile([lfc[gin[g]] for g in grn_genes if g in gin], 0.9)))
    ag_idx = np.array([gidx[g] for g in grn_genes if g in gin and lfc[gin[g]] > ag_thresh])
    q75 = np.quantile(meanexpr, 0.75)
    id_idx = np.array([gidx[g] for g in grn_genes
                       if g in gin and abs(lfc[gin[g]]) < 0.25 and meanexpr[gin[g]] >= q75])
    g = gt[gt.dataset == ds]
    rows = []
    for r in g.itertuples():
        if r.combination == "NT":
            continue
        factors = [FACTOR[c] for c in r.combination]
        ok = [f for f in factors if f in gidx]
        infl = np.asarray(M[[gidx[f] for f in ok]].todense()).sum(axis=0)
        rows.append(dict(combination=r.combination, drift_mag=float(np.abs(infl[id_idx]).sum())))
    return pd.DataFrame(rows).set_index("combination"), (len(ag_idx), len(id_idx)), grn_genes, gidx, M, id_idx

def fisher_stat(pvals):
    return -2 * np.log(np.asarray(pvals)).sum()

report, tables = [], {}
combo_frames = []
for ds in ["msc_screen", "adipo_screen"]:
    print(f"\n===== {ds} =====", flush=True)
    X, gpos, meta = load_expr(ds)
    predA, dims, grn_genes, gidx, M, id_idx = modules_and_drift(ds, "Aged_NT", X, gpos, meta)
    # sanity vs 43
    ref = pv[pv.dataset == ds].set_index("combination")["drift_mag"]
    common = ref.index.intersection(predA.index)
    sanity = spearmanr(ref[common], predA.loc[common, "drift_mag"])[0]
    print(f"[sanity] drift_mag reproduced (rho vs 43 = {sanity:.4f}) aging/id modules = {dims}", flush=True)

    # readouts
    g = gt[gt.dataset == ds].set_index("combination")
    a = pd.read_csv(os.path.join(BASE, "results", "roux_scnym", f"{ds}_scnym_summary.csv"))
    aa = a[(a.age == "Aged") & (a.combination != "NT")].set_index("combination")["scnym_drift"]
    readouts = {"expr": g["identity_drift_aged"], "scnym": aa}
    if ds == "msc_screen":
        comp = pd.read_csv(os.path.join(BASE, "results", "msc_identity_composition_local.csv"))
        readouts["comp"] = comp[(comp.age == "Aged") & (comp.leiden_res == 1.0)].set_index("combination")["composition_L2"]
    else:
        compf = os.path.join(BASE, "results", "adipo_identity_composition_local.csv")
        if os.path.exists(compf):
            comp = pd.read_csv(compf)
            readouts["comp"] = comp[(comp.age == "Aged") & (comp.leiden_res == 1.0)].set_index("combination")["composition_L2"]

    cm = predA.index
    combo_frames.append(pd.DataFrame({
        "dataset": ds, "combination": cm,
        "drift_mag": predA.loc[cm, "drift_mag"].values,
        **{f"readout_{k}": readouts[k].reindex(cm).values for k in readouts}}))
    rhos = {k: spearmanr(predA.loc[cm, "drift_mag"], readouts[k][cm]) for k in readouts}
    for k, (r, p) in rhos.items():
        print(f"  {k}: rho={r:.3f} p={p:.4f}", flush=True)
    keys = list(readouts)
    fish_obs = fisher_stat([rhos[k][1] for k in keys])
    # (a) permutation joint null: permute measured-label alignment once -> breaks all readouts
    fish_null = []
    idx = np.arange(len(cm))
    for _ in range(N_PERM):
        perm = rng.permutation(idx)
        ps = []
        for k in keys:
            ps.append(spearmanr(predA["drift_mag"].values[idx], readouts[k].values[perm])[1])
        fish_null.append(fisher_stat(ps))
    fish_emp = float(np.mean(np.asarray(fish_null) >= fish_obs))
    print(f"  Fisher nominal chi2={fish_obs:.2f} df={2*len(keys)} "
          f"p={chi2.sf(fish_obs, 2*len(keys)):.4f} | empirical perm p={fish_emp:.4f}", flush=True)
    # pairwise readout correlations
    pw = {}
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            k1, k2 = keys[i], keys[j]
            both = readouts[k1].index.intersection(readouts[k2].index)
            pw[f"{k1}~{k2}"] = round(float(spearmanr(readouts[k1][both], readouts[k2][both])[0]), 3)
    print(f"  readout pairwise rho: {pw}", flush=True)

    # (c1) within-size
    sizes = {c: sum(1 for ch in c if ch != "N") for c in cm}
    within = {}
    for sz in (1, 2, 3):
        sub = [c for c in cm if sizes[c] == sz]
        if len(sub) >= 4:
            within[f"size{sz}"] = {k: round(float(spearmanr(predA.loc[sub, "drift_mag"],
                                                            readouts[k][sub])[0]), 3) for k in keys}
    print(f"  within-size rho: {within}", flush=True)

    # (c2) SOKM vs random same-size sets on SAME GRN
    tf_pool = [g for g in grn_genes if g in gidx]
    sokm = float(predA.loc["SOKM", "drift_mag"])
    rnd = []
    for _ in range(N_PERM):
        fs = list(rng.choice(tf_pool, size=4, replace=False))
        ii = np.asarray(M[[gidx[f] for f in fs]].todense()).sum(axis=0)
        rnd.append(float(np.abs(ii[id_idx]).sum()))
    p_sokm = float(np.mean(np.asarray(rnd) >= sokm))
    print(f"  SOKM drift={sokm:.4f} vs random-4 null: percentile p={p_sokm:.4f}", flush=True)

    # (c3) young-GRN circularity control
    predY, dimsY, _, _, _ = modules_and_drift(ds, "Young_NT", X, gpos, meta)[:5]
    cy = {}
    for k in keys:
        rr = readouts[k][cm]
        cy[k] = round(float(spearmanr(predY.loc[cm, "drift_mag"], rr)[0]), 3)
    print(f"  Young_NT GRN control rho: {cy}", flush=True)

    tables[ds] = dict(rhos={k: (round(rhos[k][0], 3), round(rhos[k][1], 4)) for k in keys},
                      fisher_nominal=round(float(chi2.sf(fish_obs, 2 * len(keys))), 4),
                      fisher_empirical=fish_emp, pairwise=pw, within=within,
                      sokm_vs_random4_p=p_sokm, young_grn_control=cy)

pd.DataFrame([{**{"dataset": ds}, **{f"rho_{k}": v["rhos"][k][0] for k in v["rhos"]},
               "fisher_p_nominal": v["fisher_nominal"], "fisher_p_empirical": v["fisher_empirical"],
               "sokm_vs_random4_p": v["sokm_vs_random4_p"],
               **{f"youngGRN_{k}": vv for k, vv in v["young_grn_control"].items()}}
              for ds, v in tables.items()]).to_csv(os.path.join(OUT, "identity_axis_robustness.csv"), index=False)
pd.concat(combo_frames, ignore_index=True).to_csv(
    os.path.join(OUT, "identity_axis_combos.csv"), index=False)
print("\n55_DONE", flush=True)
