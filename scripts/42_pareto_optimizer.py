# 42_pareto_optimizer.py (research plan 4.2)
# Dual-objective optimization: exhaustive 2-4 TF combos from candidate pool,
# signed propagation simulation on the combined graph
#   (NetID PR GRN TF-TF edges + 40b spearman TF->module-gene edges)
# rejuvenation = propagated down-influence on aging-driver module,
# identity drift = |propagated influence on identity module| mapped to scNym conf space
#   (anchor: drift=0 -> young med conf; drift(OSK-available) -> old_svz_PR med conf)
# identity boundary = young-control scNym confidence 5% quantile.
# Controls: OSK/OSKM available-member proxy, EZH2, random zero model.
# Output: results/pareto_svz/
import os, itertools
import numpy as np
import pandas as pd
import scipy.sparse as sp

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
OUT = os.path.join(BASE, "results", "pareto_svz")
os.makedirs(OUT, exist_ok=True)
OSKM = ["Pou5f1", "Sox2", "Klf4", "Myc"]
OSK = OSKM[:3]
DAMP = 0.5
N_RANDOM = 5000
SEED = 42

types = ["Astrocyte_qNSC", "OPC", "Oligodendrocyte", "Microglia",
         "Neuroblast", "Endothelial", "Cycling"]

import anndata as ad
a = ad.read_h5ad(os.path.join(BASE, "data", "processed", "svz_scnym.h5ad"))
obs = a.obs.copy()
obs["scNym_confidence"] = obs["scNym_confidence"].astype(float)

def young_stats(ty):
    d = obs[(obs["cell_type"] == ty) & (obs["condition"] == "young_control")]
    if len(d) == 0:
        d = obs[(obs["cell_type"] == ty) & (obs["condition"] == "old_control")]
    return float(np.quantile(d["scNym_confidence"], 0.05)), float(d["scNym_confidence"].median())

summ = pd.read_csv(os.path.join(BASE, "results", "scnym_identity_summary.csv"))
def pr_med(ty):
    d = summ[(summ.true_type == ty) & (summ.condition == "old_svz_PR")]
    if len(d) == 0:
        d = summ[(summ.true_type == ty) & (summ.condition == "old_control")]
    return float(d.conf_med.iloc[0])

def load_graph(ty):
    """combined graph: GRN TF-TF edges + tf_edges TF->module-gene edges"""
    g = pd.read_csv(os.path.join(BASE, "results", "netID_grn_ensemble",
                                 f"{ty}_old_svz_PR", "edges_signed.csv"))
    g = g.rename(columns={"weight": "w"})
    t = pd.read_csv(os.path.join(BASE, "results", "modules_svz",
                                 f"{ty}_module_tf_edges.csv")).rename(columns={"rho": "w"})
    t = t[["module_gene", "regulator", "w"]].rename(columns={"module_gene": "target"})
    e = pd.concat([g[["target", "regulator", "w"]], t], ignore_index=True)
    # average duplicate edges (gene in both sources)
    e = e.groupby(["target", "regulator"], as_index=False)["w"].mean()
    e = e[e.target != e.regulator]  # self-loops carry no propagation signal (guard;
    # module_tf_edges already exclude self-pairs since the self-loop fix)
    genes = sorted(set(e["target"]) | set(e["regulator"]))
    gidx = {x: i for i, x in enumerate(genes)}
    W = sp.csr_matrix((e["w"].values,
                       ([gidx[x] for x in e["target"]], [gidx[x] for x in e["regulator"]])),
                      shape=(len(genes), len(genes)))
    # column-normalize by abs weight so propagation stays bounded
    colsum = np.asarray(np.abs(W).sum(axis=0)).ravel()
    colsum[colsum == 0] = 1.0
    W = W @ sp.diags(1.0 / colsum)
    M = (W + DAMP * (W @ W) + DAMP ** 2 * (W @ W @ W)).tocsr()
    return genes, gidx, M

def module_genes(ty):
    m = pd.read_csv(os.path.join(BASE, "results", "modules_svz", f"{ty}_modules.csv"))
    return {k: set(v["gene"]) for k, v in m.groupby("module")}

def list_pareto(rej, drf):
    # maximize rej, minimize drift: sweep drift ascending keeping strictly
    # increasing rej records -> true non-dominated set; among equal-drift
    # ties only the highest-rej member survives (review round: the previous
    # lexsort((rej, -drf)) swept drift DESCENDING and kept same-drift
    # lower-rej points while dropping true frontier points)
    order = np.lexsort((-rej, drf))
    front, best = [], -np.inf
    for i in order:
        if rej[i] > best:
            front.append(i)
            best = rej[i]
    return np.array(sorted(front, key=lambda i: drf[i]))

controls_rows, pred_rows = [], []
fwd_rows = []  # forward-orientation sensitivity (v1.1.2 review round)
rng = np.random.default_rng(SEED)

for ty in types:
    pool = pd.read_csv(os.path.join(BASE, "results", "modules_svz", "candidate_pool.csv"))
    tfs = pool[pool.type == ty].regulator.tolist()
    mods = module_genes(ty)
    genes, gidx, M = load_graph(ty)
    ag_idx = np.array([gidx[g] for g in mods.get("aging_driver", set()) if g in gidx])
    # plan 4.2: identity drift from predicted activity change of IDENTITY-MODULE
    # REGULATORS (GRN TF nodes), not only the marker genes themselves
    te = pd.read_csv(os.path.join(BASE, "results", "modules_svz", f"{ty}_module_tf_edges.csv"))
    id_regs = set(te[te.module == "identity"].regulator) | \
        {g for g in mods.get("identity", set()) if g in gidx}
    id_idx = np.array([gidx[g] for g in id_regs if g in gidx])
    # direction-aware annotation (4.3 lesson: topology proxy ranks capacity, not
    # direction; signed expression coupling from 40b provides the directional readout)
    te_ag = te[te.module == "aging_driver"]
    tf_dir = te_ag.groupby("regulator")["rho"].mean().to_dict()
    if len(ag_idx) < 5 or len(id_idx) < 5:
        print(f"[skip] {ty}: module-gene intersection too small (ag={len(ag_idx)}, id={len(id_idx)})")
        continue

    # OSK availability across combined graph
    avail = [t for t in OSKM if t in gidx]
    osk_avail = [t for t in OSK if t in gidx]
    osk_missing = len(osk_avail) < 2
    if osk_missing:
        # 4-expansion: OSK not topologically embedded in this lineage's GRN ->
        # keep the frontier, use EZH2 as the rejuvenation baseline (reported as such)
        print(f"[note] {ty}: OSK anchor unavailable ({avail}) -> EZH2 used as baseline")

    all_tfs = list(dict.fromkeys(tfs + avail + ["Ezh2"]))
    rows = np.array([gidx[t] for t in all_tfs])
    infl = np.asarray(M[rows].todense())
    # plan 4.2: proxy weight = topological regulatory influence magnitude
    # (signed direction is NOT used as prediction target -> avoids the 2025
    #  failure mode where simulated overexpression pushes cells toward aging;
    #  direction is only compared to measured expression in 4.3 validation)
    rej_v = np.abs(infl[:, ag_idx]).sum(axis=1)
    drf_v = np.abs(infl[:, id_idx]).sum(axis=1)
    # forward-orientation sensitivity: per-TF influence ON the modules,
    # M[module rows, TF column] (the reading 2.8's PDX primary uses)
    fwd_rej_v = np.asarray(np.abs(M[ag_idx, :][:, rows].todense()).sum(axis=0)).ravel()
    fwd_drf_v = np.asarray(np.abs(M[id_idx, :][:, rows].todense()).sum(axis=0)).ravel()
    pos = {x: i for i, x in enumerate(all_tfs)}

    yq05, ymed = young_stats(ty)
    prm = pr_med(ty)

    def anchor(tf_list):
        ok = [t for t in tf_list if t in gidx]
        r = float(rej_v[[pos[t] for t in ok]].sum())
        d = float(abs(drf_v[[pos[t] for t in ok]].sum()))
        return r, d, ok

    base_set = (["Ezh2"] if "Ezh2" in gidx else avail) if osk_missing else osk_avail
    osk_rej, osk_drf, osk_avail = anchor(base_set)
    pool_drf_q90 = float(np.quantile(drf_v[[pos[t] for t in tfs]], 0.9))
    if osk_drf < max(1e-9, pool_drf_q90):
        osk_rej, osk_drf, avail4 = anchor(avail)   # fall back to full OSKM set
        osk_avail = avail4
    anchored = osk_drf >= max(1e-9, pool_drf_q90)  # slope usable only if anchor drift
    # is non-degenerate relative to pool drift scale (else conf mapping is meaningless)
    slope = (ymed - prm) / osk_drf if anchored else 0.0
    if not anchored:
        print(f"[warn] {ty}: OSK drift below pool scale -> identity conf mapping disabled")

    # exhaustive 2-4 factor combos
    combo_lists = [np.array(list(itertools.combinations(range(len(tfs)), k))) for k in (2, 3, 4)]
    pij = [pos[t] for t in tfs]
    names = np.array(tfs)
    rej_parts, drf_parts, size_parts, fact_parts = [], [], [], []
    for k, cl in zip((2, 3, 4), combo_lists):
        rej_parts.append(rej_v[pij][cl].sum(axis=1))
        drf_parts.append(np.abs(drf_v[pij][cl].sum(axis=1)))
        size_parts.append(np.full(len(cl), k))
        fact_parts.append(np.array([", ".join(names[c]) for c in cl]))
    rej = np.concatenate(rej_parts)
    drf = np.concatenate(drf_parts)
    S = np.concatenate(size_parts)
    factors = np.concatenate(fact_parts)
    fwd_rej = np.concatenate([fwd_rej_v[pij][cl].sum(axis=1) for cl in combo_lists])
    fwd_drf = np.concatenate([np.abs(fwd_drf_v[pij][cl].sum(axis=1)) for cl in combo_lists])
    ok_fwd = [t for t in OSK if t in gidx]
    osk_fwd_rej = float(fwd_rej_v[[pos[t] for t in ok_fwd]].sum()) if ok_fwd else 0.0
    fwd_rows.append(dict(
        type=ty,
        pool_max_fwd_rej_raw=max(float(fwd_rej.max()), 1e-12),
        osk_fwd_rej_raw=osk_fwd_rej,
        osk_fwd_frac=osk_fwd_rej / max(float(fwd_rej.max()), 1e-12),
        pool_max_fwd_drf_raw=max(float(fwd_drf.max()), 1e-12)))
    max_rej_raw = max(float(rej.max()), 1e-12)   # normalize by strongest reachable combo
    max_drf_raw = max(float(drf.max()), 1e-12)
    # per-combo directional coupling: mean signed rho(TF, aging genes); negative =
    # TF expression anti-correlates with aging module -> predicted direction is down
    dir_c = np.concatenate([
        np.array([np.mean([tf_dir.get(names[i], 0.0) for i in c]) for c in cl])
        for cl in combo_lists])
    conf = ymed - slope * drf
    feas = conf >= yq05

    fi = np.where(feas)[0]
    fidx = fi[list_pareto(rej[fi], drf[fi])]

    def ctl(tf_list, label):
        ok = [t for t in tf_list if t in gidx]
        r = float(rej_v[[pos[t] for t in ok]].sum())
        d = float(abs(drf_v[[pos[t] for t in ok]].sum()))
        controls_rows.append(dict(type=ty, control=label,
                                  rejuvenation_frac=r / max_rej_raw, drift_frac=d / max_drf_raw,
                                  rejuvenation_raw=r, drift_raw=d,
                                  pred_conf=round(min(1.0, max(0.0, ymed - slope * d)), 4),
                                  feasible=bool(ymed - slope * d >= yq05)))
    if osk_missing:
        tag = "EZH2ref(no_OSK_anchor)"
        ctl(base_set, tag)
    else:
        tag = "OSK" if len(osk_avail) == 3 else f"OSK_partial({'+'.join(osk_avail)})"
        ctl(osk_avail, tag)
    if len(avail) == 4:
        ctl(avail, "OSKM")
    ctl(["Ezh2"], "EZH2")

    # random zero model, stratified sizes 2/3/4
    rr_parts, rd_parts = [], []
    for k in (2, 3, 4):
        n_k = N_RANDOM // 3
        draw = rng.integers(0, len(tfs), size=(n_k * 2, k))
        uniq = list({tuple(sorted(r)) for r in draw if len(set(r)) == k})[:n_k]
        R = np.array(uniq)
        rr_parts.append(rej_v[pij][R].sum(axis=1))
        rd_parts.append(np.abs(drf_v[pij][R].sum(axis=1)))
    rr = np.concatenate(rr_parts)
    rd = np.concatenate(rd_parts)
    rc = ymed - slope * rd
    rfeas = rc >= yq05
    beaten = float(np.mean(rfeas & (rr > osk_rej) & (rc > (ymed - slope * osk_drf))))
    controls_rows.append(dict(type=ty, control="random_2-4",
                              rejuvenation_frac=float(np.mean(rr)) / max_rej_raw,
                              drift_frac=float(np.mean(rd)) / max_drf_raw,
                              rejuvenation_raw=float(np.mean(rr)), drift_raw=float(np.mean(rd)),
                              pred_conf=round(float(np.mean(rc)), 4),
                              feasible=round(float(np.mean(rfeas)), 4),
                              note=f"P(random dominates baseline)={beaten:.4f}"))

    fr = pd.DataFrame(dict(
        type=ty, factors=factors[fidx], size=S[fidx],
        rejuvenation_frac=rej[fidx] / max_rej_raw, drift_frac=drf[fidx] / max_drf_raw,
        rejuvenation_raw=rej[fidx], drift_raw=drf[fidx],
        dir_coupling=np.round(dir_c[fidx], 4),
        pred_conf=np.round(conf[fidx], 4) if anchored else np.nan,
        conf_anchored=anchored,
        young_conf_med=round(ymed, 4), young_conf_q05=round(yq05, 4)))
    fr = fr.sort_values(["dir_coupling", "rejuvenation_frac"], ascending=[True, False])
    fr.to_csv(os.path.join(OUT, f"{ty}_pareto_frontier.csv"), index=False)

    # match-or-beat OSK rejuvenation at strictly lower identity drift (raw units);
    # among those prefer directionally negative coupling (4.3-validated readout)
    cand = fr[(rej[fidx] >= osk_rej) & (drf[fidx] < osk_drf)]
    if len(cand) == 0:
        cand = fr.nlargest(3, "rejuvenation_frac")
    neg = cand[cand.dir_coupling < 0]
    top = (neg if len(neg) else cand).head(5).copy()
    osk_note = tag if len(osk_avail) < 3 else "OSK"
    top["statement"] = [
        (f"{r.factors} in {r.type}: predicted rejuvenation {r.rejuvenation_frac:.2f} of max "
         f"({osk_note}={osk_rej / max_rej_raw:.2f}), predicted scNym confidence {r.pred_conf:.3f} "
         f">= young q05 {r.young_conf_q05:.3f} ({osk_note} pred {ymed - slope * osk_drf:.3f})"
         if anchored else
         f"{r.factors} in {r.type}: predicted rejuvenation {r.rejuvenation_frac:.2f} of max "
         f"({osk_note}={osk_rej / max_rej_raw:.2f}), identity drift {r.drift_raw:.2e} raw "
         f"({osk_note}={osk_drf:.2e}); conf mapping unavailable (anchor below pool scale)")
        for r in top.itertuples()]
    pred_rows.append(top)

    ez = [c for c in controls_rows if c['type'] == ty and c['control'] == 'EZH2'][-1]
    print(f"[{ty}] pool={len(tfs)} combos={len(rej)} feasible={len(fi)} frontier={len(fidx)} "
          f"{tag}(rej={osk_rej / max_rej_raw:.2f}f, drift={osk_drf / max_drf_raw:.2f}f) "
          f"max_rej=1.0f EZH2={ez['rejuvenation_frac']:.2f}f")

if pred_rows:
    pd.concat(pred_rows, ignore_index=True).to_csv(os.path.join(OUT, "predictions.csv"), index=False)
pd.DataFrame(controls_rows).to_csv(os.path.join(OUT, "controls_summary.csv"), index=False)
pd.DataFrame(fwd_rows).to_csv(os.path.join(OUT, "forward_orientation_sensitivity.csv"), index=False)
print("PARETO_OPTIMIZER_DONE")
