# 49b_seed_stability.py: seed-level stability of the Pareto frontiers.
# For each type x seed: rebuild the propagation graph from per-seed GENIE3 edges
# (49a exports; magnitude weights, pre-FateCausal) + the fixed tf_edges, rerun the
# exhaustive 2-4 combo objectives, and report cross-seed metrics:
#   - pairwise Spearman of combo-level (rej, drift) vectors
#   - frontier Jaccard between seeds
#   - top-candidate (max rejuvenation, drift<median) agreement across seeds
# NOTE: per-seed weights are GENIE3 importance (unsigned); signed FateCausal weights
# exist only for the aggregate. This measures the network-inference noise component
# of frontier stability.
import os, itertools
import numpy as np
import pandas as pd
import scipy.sparse as sp

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
ENS = os.path.join(BASE, "results", "netID_grn_ensemble")
MOD = os.path.join(BASE, "results", "modules_svz")
OUT = os.path.join(BASE, "results", "pareto_svz")
os.makedirs(OUT, exist_ok=True)
DAMP = 0.5
SEEDS = ["seed_11", "seed_101", "seed_1001", "seed_4242", "seed_987654"]
types = ["Astrocyte_qNSC", "OPC", "Oligodendrocyte", "Microglia",
         "Neuroblast", "Endothelial", "Cycling"]

pool = pd.read_csv(os.path.join(MOD, "candidate_pool.csv"))

def module_genes(ty):
    m = pd.read_csv(os.path.join(MOD, f"{ty}_modules.csv"))
    return {k: set(v["gene"]) for k, v in m.groupby("module")}

def list_pareto(rej, drf):
    # true non-dominated set (sweep drift ascending, rej records; see 42)
    order = np.lexsort((-rej, drf))
    front, best = [], -np.inf
    for i in order:
        if rej[i] > best:
            front.append(i)
            best = rej[i]
    return np.array(front)

def build_M(seed_edges, tf_edges):
    e = pd.concat([seed_edges, tf_edges], ignore_index=True)
    e = e.groupby(["target", "regulator"], as_index=False)["w"].mean()
    genes = sorted(set(e["target"]) | set(e["regulator"]))
    gidx = {x: i for i, x in enumerate(genes)}
    W = sp.csr_matrix((e["w"].values,
                       ([gidx[x] for x in e["target"]], [gidx[x] for x in e["regulator"]])),
                      shape=(len(genes), len(genes)))
    colsum = np.asarray(np.abs(W).sum(axis=0)).ravel()
    colsum[colsum == 0] = 1.0
    W = W @ sp.diags(1.0 / colsum)
    M = (W + DAMP * (W @ W) + DAMP ** 2 * (W @ W @ W)).tocsr()
    return genes, gidx, M

rows = []
tops = {}
for ty in types:
    tfs = pool[pool.type == ty].regulator.tolist()
    mods = module_genes(ty)
    te = pd.read_csv(os.path.join(MOD, f"{ty}_module_tf_edges.csv"))
    id_regs = set(te[te.module == "identity"].regulator)
    ag_set = mods.get("aging_driver", set())
    id_set = id_regs | {g for g in mods.get("identity", set())}
    te = te.rename(columns={"rho": "w"})[["module_gene", "regulator", "w"]] \
           .rename(columns={"module_gene": "target"})
    pr_dir = os.path.join(ENS, f"{ty}_old_svz_PR")
    per_seed = {}
    for sd in SEEDS:
        f = os.path.join(pr_dir, "seeds", f"{sd}_edges.csv")
        if not os.path.exists(f):
            continue
        se = pd.read_csv(f).rename(columns={"weight": "w"})[["target", "regulator", "w"]]
        genes, gidx, M = build_M(se, te)
        ag_idx = np.array([gidx[g] for g in ag_set if g in gidx])
        id_idx = np.array([gidx[g] for g in id_set if g in gidx])
        if len(ag_idx) < 5 or len(id_idx) < 5:
            continue
        names = np.array([t for t in tfs if t in gidx])
        pij = np.arange(len(names))
        rows_t = np.array([gidx[t] for t in names])
        infl = np.asarray(M[rows_t].todense())
        rej_v = np.abs(infl[:, ag_idx]).sum(axis=1)
        drf_v = np.abs(infl[:, id_idx]).sum(axis=1)
        combo_lists = [np.array(list(itertools.combinations(range(len(names)), k)))
                       for k in (2, 3, 4)]
        rej = np.concatenate([rej_v[pij][cl].sum(axis=1) for cl in combo_lists])
        drf = np.concatenate([np.abs(drf_v[pij][cl].sum(axis=1)) for cl in combo_lists])
        fac = np.concatenate([np.array([", ".join(names[c]) for c in cl])
                              for cl in combo_lists])
        fidx = list_pareto(rej, drf)
        # top candidate: max rejuvenation among below-median drift
        med_d = np.median(drf)
        cand = np.where(drf <= med_d)[0]
        top = fac[cand[np.argmax(rej[cand])]]
        per_seed[sd] = dict(rej=rej, drf=drf, fac=fac, fidx=fidx, top=top)
    sds = list(per_seed)
    if len(sds) < 3:
        print(f"[skip] {ty}: only {len(sds)} seeds with usable graph")
        continue
    # pairwise metrics
    rhos_r, rhos_d, jacs, top_hit = [], [], [], []
    ref_top = per_seed[sds[0]]["top"]
    for i in range(len(sds)):
        for j in range(i + 1, len(sds)):
            a, b = per_seed[sds[i]], per_seed[sds[j]]
            rhos_r.append(float(np.corrcoef(a["rej"], b["rej"])[0, 1]))
            rhos_d.append(float(np.corrcoef(a["drf"], b["drf"])[0, 1]))
            fa, fb = set(a["fac"][a["fidx"]]), set(b["fac"][b["fidx"]])
            jacs.append(len(fa & fb) / max(len(fa | fb), 1))
        if per_seed[sds[i]]["top"] == ref_top:
            top_hit.append(1)
    tops[ty] = dict(top=ref_top,
                    top_agreement=float(np.mean(top_hit)),
                    n_seeds=len(sds))
    rows.append(dict(
        type=ty, n_seeds=len(sds),
        rej_rho_pairwise_mean=round(float(np.mean(rhos_r)), 3),
        rej_rho_pairwise_min=round(float(np.min(rhos_r)), 3),
        drf_rho_pairwise_mean=round(float(np.mean(rhos_d)), 3),
        drf_rho_pairwise_min=round(float(np.min(rhos_d)), 3),
        frontier_jaccard_mean=round(float(np.mean(jacs)), 3),
        frontier_jaccard_min=round(float(np.min(jacs)), 3),
        top_candidate=ref_top,
        top_candidate_agreement=round(float(np.mean(top_hit)), 2)))

S = pd.DataFrame(rows)
S.to_csv(os.path.join(OUT, "seed_stability.csv"), index=False)
print(S.to_string(index=False), flush=True)
print("SEED_STABILITY_DONE", flush=True)
