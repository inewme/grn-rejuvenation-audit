# 60_module_circularity.py: reviewer round-2 P1-J (M5 legacy).
# Sensitivity to aging-module circularity: the original aging-driver module uses
# genes up in old AND down under PR; since rejuvenation prediction is then tested
# against PR response, the module partially embeds the PR response it predicts.
# Here the module is redefined using ONLY old-vs-young up-regulation (lfc_age > 0.5,
# PR criterion dropped) and the 40 -> 40b -> 41 -> 42 chain is rerun; original
# identity/marker modules, GRNs and propagation machinery are unchanged.
# Outputs (no original file is overwritten):
#   results/modules_svz_ageup/<ty>_modules.csv, <ty>_module_tf_edges.csv,
#   results/modules_svz_ageup/candidate_pool.csv
#   results/pareto_svz_ageup/<ty>_pareto_frontier.csv, predictions_ageup.csv,
#   controls_summary_ageup.csv, circularity_comparison.csv
import warnings
warnings.simplefilter("ignore")
import os, itertools
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
OUTM = os.path.join(BASE, "results", "modules_svz_ageup")
OUTP = os.path.join(BASE, "results", "pareto_svz_ageup")
os.makedirs(OUTM, exist_ok=True); os.makedirs(OUTP, exist_ok=True)
OSKM = ["Pou5f1", "Sox2", "Klf4", "Myc"]; OSK = OSKM[:3]
DAMP = 0.5; N_RANDOM = 5000; SEED = 42
TYPES = ["Astrocyte_qNSC", "OPC", "Oligodendrocyte", "Microglia",
         "Neuroblast", "Endothelial", "Cycling"]

A = sc.read_h5ad(os.path.join(BASE, "data", "processed", "svz_annotated.h5ad"))
X = sp.csr_matrix(A.raw.X) if A.raw is not None else sp.csr_matrix(A.X)
genes = np.asarray(A.raw.var_names if A.raw is not None else A.var_names).astype(str)
ct = A.obs["cell_type"].astype(str).to_numpy()
cond = A.obs["condition"].astype(str).to_numpy()
groups = pd.Series(list(zip(ct, cond)))
pb = {g: np.asarray(X[np.where(groups == g)[0]].sum(axis=0)).ravel() for g in groups.unique()}
gpos = {g: i for i, g in enumerate(genes)}

TF = pd.read_csv(os.path.join(BASE, "tools", "NetID_package", "vignettes", "mouse-tfs.csv"), header=0)
tf_set = set(TF.iloc[:, 0].astype(str))

# ---------- step 1: ageup modules (old-vs-young up only; identity unchanged) ----------
for ty in TYPES:
    y, o, p = pb[(ty, "young_control")], pb[(ty, "old_control")], pb[(ty, "old_svz_PR")]
    lfc_age = np.log2((o + 1) / (y + 1))
    lfc_pr = np.log2((p + 1) / (o + 1))
    old_mask = cond == "old_control"
    rest = np.zeros_like(o)
    for t2 in TYPES:
        if t2 != ty:
            rest += pb[(t2, "old_control")]
    sel_ty = np.where((ct == ty) & old_mask)[0]
    n_rest = max(int(old_mask.sum()) - len(sel_ty), 1)
    lfc_marker = np.log2((o / max(len(sel_ty), 1) + 1) / (rest / n_rest + 1))
    aging = lfc_age > 0.5                      # <-- PR-down criterion dropped
    marker = lfc_marker > 1.0
    df = pd.DataFrame({"gene": genes, "log2fc_age": lfc_age, "log2fc_pr": lfc_pr,
                       "log2fc_marker": lfc_marker})
    df["module"] = np.where(aging, "aging_driver", np.where(marker, "identity", ""))
    df = df[df["module"] != ""]
    df.to_csv(os.path.join(OUTM, f"{ty}_modules.csv"), index=False)
    print(f"[modules] {ty}: aging_ageup={aging.sum()} identity={marker.sum()} "
          f"both={(aging & marker).sum()}", flush=True)

# ---------- step 2: TF->module edges (40b recipe) ----------
from scipy.stats import rankdata
for ty in TYPES:
    mod = pd.read_csv(os.path.join(OUTM, f"{ty}_modules.csv"))
    mod_genes = mod["gene"].to_numpy(); mod_names = mod["module"].to_numpy()
    tf_idx = np.array([i for i, g in enumerate(genes) if g in tf_set])
    keep = np.array([g in gpos for g in mod_genes])
    mod_keep, mod_mod = mod_genes[keep], mod_names[keep]
    mod_idx = np.array([gpos[g] for g in mod_keep])
    sel = np.where(ct == ty)[0]
    sub = np.log1p(X[sel].toarray().astype(np.float32))
    tf_mat = sub[:, tf_idx]; md_mat = sub[:, mod_idx]
    tfs = genes[tf_idx]
    r_tf = np.apply_along_axis(rankdata, 0, tf_mat)
    r_md = np.apply_along_axis(rankdata, 0, md_mat)
    r_tf = (r_tf - r_tf.mean(0)) / (r_tf.std(0) + 1e-9)
    r_md = (r_md - r_md.mean(0)) / (r_md.std(0) + 1e-9)
    corr = (r_md.T @ r_tf) / r_tf.shape[0]
    abs_c = np.abs(corr)
    rows = []
    for j, (g, mname) in enumerate(zip(mod_keep, mod_mod)):
        cand = np.where(abs_c[j] >= 0.3)[0]
        cand = cand[tfs[cand] != g]  # exclude self-pairs (rho = 1 by construction)
        if len(cand) == 0:
            continue
        top = cand[np.argsort(-abs_c[j, cand])][:5]
        for t in top:
            rows.append({"module_gene": g, "module": mname, "regulator": tfs[t],
                         "rho": float(corr[j, t])})
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUTM, f"{ty}_module_tf_edges.csv"), index=False)
    print(f"[edges] {ty}: edges={len(df)} regs={df.regulator.nunique()}", flush=True)

# ---------- step 3: master-regulator scoring + pool (41 logic in python) ----------
def centrality(lab):
    f = os.path.join(BASE, "results", "netID_grn_ensemble", lab, "edges_signed.csv")
    e = pd.read_csv(f)
    tfs = sorted(set(e["target"]) | set(e["regulator"]))
    pos = {t: i for i, t in enumerate(tfs)}
    Am = np.zeros((len(tfs), len(tfs)))
    Am[[pos[t] for t in e["target"]], [pos[r] for r in e["regulator"]]] = np.abs(e["weight"].values)
    Am = Am + Am.T; Am[Am > 0] = 1
    try:
        ev = np.abs(np.linalg.eigh(Am)[1][:, -1])
    except Exception:
        ev = np.ones(len(tfs))
    ev = ev / ev.max()
    return dict(zip(tfs, ev)), tfs

pool_rows = []
for ty in TYPES:
    me = pd.read_csv(os.path.join(OUTM, f"{ty}_module_tf_edges.csv"))
    cent, _ = centrality(f"{ty}_old_svz_PR")
    me["abs_rho"] = me["rho"].abs()
    scores = {}
    for m in ("aging_driver", "identity"):
        mm = me[me.module == m]
        inf = mm.groupby("regulator")["abs_rho"].sum()
        sc_ = pd.DataFrame({"module_weight": inf})
        sc_["centrality"] = [cent.get(r, 0.0) for r in sc_.index]
        sc_["score"] = sc_.module_weight * sc_.centrality
        scores[m] = sc_.sort_values("score", ascending=False)
    cand = set(scores["aging_driver"].index[:50]) - set(scores["identity"].index[:30])
    cand = sorted(cand - set(OSKM))
    for r in cand:
        pool_rows.append(dict(type=ty, regulator=r))
    print(f"[pool] {ty}: {len(cand)} candidates", flush=True)
pool = pd.DataFrame(pool_rows)
pool.to_csv(os.path.join(OUTM, "candidate_pool.csv"), index=False)

# ---------- step 4: dual-objective optimization (42 logic) ----------
import anndata as ad
ann = ad.read_h5ad(os.path.join(BASE, "data", "processed", "svz_scnym.h5ad"))
obs = ann.obs.copy(); obs["scNym_confidence"] = obs["scNym_confidence"].astype(float)

def young_stats(ty):
    d = obs[(obs.cell_type == ty) & (obs.condition == "young_control")]
    if len(d) == 0:
        d = obs[(obs.cell_type == ty) & (obs.condition == "old_control")]
    return float(np.quantile(d["scNym_confidence"], 0.05)), float(d["scNym_confidence"].median())

summ = pd.read_csv(os.path.join(BASE, "results", "scnym_identity_summary.csv"))
def pr_med(ty):
    d = summ[(summ.true_type == ty) & (summ.condition == "old_svz_PR")]
    if len(d) == 0:
        d = summ[(summ.true_type == ty) & (summ.condition == "old_control")]
    return float(d.conf_med.iloc[0])

def load_graph(ty):
    g = pd.read_csv(os.path.join(BASE, "results", "netID_grn_ensemble",
                                 f"{ty}_old_svz_PR", "edges_signed.csv")).rename(columns={"weight": "w"})
    t = pd.read_csv(os.path.join(OUTM, f"{ty}_module_tf_edges.csv")).rename(columns={"rho": "w"})
    t = t[["module_gene", "regulator", "w"]].rename(columns={"module_gene": "target"})
    e = pd.concat([g[["target", "regulator", "w"]], t], ignore_index=True)
    e = e.groupby(["target", "regulator"], as_index=False)["w"].mean()
    gn = sorted(set(e["target"]) | set(e["regulator"]))
    gidx = {x: i for i, x in enumerate(gn)}
    W = sp.csr_matrix((e["w"].values, ([gidx[x] for x in e["target"]],
                                       [gidx[x] for x in e["regulator"]])), shape=(len(gn), len(gn)))
    cs = np.asarray(np.abs(W).sum(axis=0)).ravel(); cs[cs == 0] = 1.0
    W = W @ sp.diags(1.0 / cs)
    M = (W + DAMP * (W @ W) + DAMP ** 2 * (W @ W @ W)).tocsr()
    return gn, gidx, M

def list_pareto(rej, drf):
    # true non-dominated set (sweep drift ascending, rej records; see 42)
    order = np.lexsort((-rej, drf))
    front, best = [], -np.inf
    for i in order:
        if rej[i] > best:
            front.append(i); best = rej[i]
    return np.array(sorted(front, key=lambda i: drf[i]))

rng = np.random.default_rng(SEED)
controls_rows, pred_rows = [], []
orig = pd.read_csv(os.path.join(BASE, "results", "pareto_svz", "candidate_table.csv"))
comparison = []
for ty in TYPES:
    tfs = pool[pool.type == ty].regulator.tolist()
    mods = {k: set(v["gene"]) for k, v in
            pd.read_csv(os.path.join(OUTM, f"{ty}_modules.csv")).groupby("module")}
    gn, gidx, M = load_graph(ty)
    ag_idx = np.array([gidx[g] for g in mods.get("aging_driver", set()) if g in gidx])
    te = pd.read_csv(os.path.join(OUTM, f"{ty}_module_tf_edges.csv"))
    id_regs = set(te[te.module == "identity"].regulator) | \
        {g for g in mods.get("identity", set()) if g in gidx}
    id_idx = np.array([gidx[g] for g in id_regs if g in gidx])
    te_ag = te[te.module == "aging_driver"]
    tf_dir = te_ag.groupby("regulator")["rho"].mean().to_dict()
    if len(ag_idx) < 5 or len(id_idx) < 5:
        print(f"[skip] {ty}: module too small"); continue
    avail = [t for t in OSKM if t in gidx]; osk_avail = [t for t in OSK if t in gidx]
    osk_missing = len(osk_avail) < 2
    all_tfs = list(dict.fromkeys(tfs + avail + ["Ezh2"]))
    rows_ = np.array([gidx[t] for t in all_tfs])
    infl = np.asarray(M[rows_].todense())
    rej_v = np.abs(infl[:, ag_idx]).sum(axis=1)
    drf_v = np.abs(infl[:, id_idx]).sum(axis=1)
    pos = {x: i for i, x in enumerate(all_tfs)}
    yq05, ymed = young_stats(ty); prm = pr_med(ty)

    def anchor(tl):
        ok = [t for t in tl if t in gidx]
        return (float(rej_v[[pos[t] for t in ok]].sum()),
                float(abs(drf_v[[pos[t] for t in ok]].sum())), ok)

    base_set = (["Ezh2"] if "Ezh2" in gidx else avail) if osk_missing else osk_avail
    osk_rej, osk_drf, osk_av = anchor(base_set)
    pool_drf_q90 = float(np.quantile(drf_v[[pos[t] for t in tfs]], 0.9))
    if osk_drf < max(1e-9, pool_drf_q90):
        osk_rej, osk_drf, av4 = anchor(avail); osk_av = av4
    anchored = osk_drf >= max(1e-9, pool_drf_q90)
    slope = (ymed - prm) / osk_drf if anchored else 0.0

    combo_lists = [np.array(list(itertools.combinations(range(len(tfs)), k))) for k in (2, 3, 4)]
    pij = [pos[t] for t in tfs]; names = np.array(tfs)
    rej = np.concatenate([rej_v[pij][cl].sum(axis=1) for cl in combo_lists])
    drf = np.concatenate([np.abs(drf_v[pij][cl].sum(axis=1)) for cl in combo_lists])
    S = np.concatenate([np.full(len(cl), k) for k, cl in zip((2, 3, 4), combo_lists)])
    factors = np.concatenate([np.array([", ".join(names[c]) for c in cl]) for cl in combo_lists])
    max_rej_raw = max(float(rej.max()), 1e-12); max_drf_raw = max(float(drf.max()), 1e-12)
    dir_c = np.concatenate([np.array([np.mean([tf_dir.get(names[i], 0.0) for i in c]) for c in cl])
                            for cl in combo_lists])
    conf = ymed - slope * drf
    feas = conf >= yq05
    fi = np.where(feas)[0]
    fidx = fi[list_pareto(rej[fi], drf[fi])]
    fr = pd.DataFrame(dict(type=ty, factors=factors[fidx], size=S[fidx],
                           rejuvenation_frac=rej[fidx] / max_rej_raw, drift_frac=drf[fidx] / max_drf_raw,
                           rejuvenation_raw=rej[fidx], drift_raw=drf[fidx],
                           dir_coupling=np.round(dir_c[fidx], 4),
                           pred_conf=np.round(conf[fidx], 4) if anchored else np.nan,
                           conf_anchored=anchored,
                           young_conf_med=round(ymed, 4), young_conf_q05=round(yq05, 4)))
    fr = fr.sort_values(["dir_coupling", "rejuvenation_frac"], ascending=[True, False])
    fr.to_csv(os.path.join(OUTP, f"{ty}_pareto_frontier.csv"), index=False)

    cand = fr[(rej[fidx] >= osk_rej) & (drf[fidx] < osk_drf)]
    if len(cand) == 0:
        cand = fr.nlargest(3, "rejuvenation_frac")
    neg = cand[cand.dir_coupling < 0]
    top = (neg if len(neg) else cand).head(5).copy()
    top["statement"] = [
        (f"{r.factors} in {r.type}: predicted rejuvenation {r.rejuvenation_frac:.2f} of max, "
         f"ageup-module variant (PR-down criterion dropped)")
        for r in top.itertuples()]
    pred_rows.append(top)

    # comparison vs original representative table
    o5 = orig[orig.type == ty].head(5)
    o_sets = [frozenset(x.strip() for x in f.split(",")) for f in o5.factors]
    n_sets = [frozenset(x.strip() for x in f.split(",")) for f in top.factors]
    overlap = len(set(o_sets) & set(n_sets))
    orig_top_in_frontier = any(o_sets[0] == s for s in
                               [frozenset(x.strip() for x in f.split(",")) for f in fr.factors])
    comparison.append(dict(
        type=ty, n_frontier_ageup=len(fr),
        top5_overlap_original=int(overlap),
        original_top_in_ageup_frontier=bool(orig_top_in_frontier),
        ageup_max_capacity=round(float(fr.rejuvenation_frac.max()), 3),
        orig_max_capacity=round(float(orig[orig.type == ty].rejuvenation_frac.max()), 3)))
    print(f"[{ty}] frontier={len(fidx)} combos={len(rej)} top5_overlap={overlap} "
          f"orig_top_in_frontier={orig_top_in_frontier}", flush=True)

if pred_rows:
    pd.concat(pred_rows, ignore_index=True).to_csv(
        os.path.join(OUTP, "predictions_ageup.csv"), index=False)
pd.DataFrame(controls_rows).to_csv(os.path.join(OUTP, "controls_summary_ageup.csv"), index=False)
pd.DataFrame(comparison).to_csv(os.path.join(OUTP, "circularity_comparison.csv"), index=False)
print(pd.DataFrame(comparison).to_string(index=False))
print("MODULE_CIRCULARITY_DONE", flush=True)
