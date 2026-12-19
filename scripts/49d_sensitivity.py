# 49d_sensitivity.py: sensitivity of the Pareto frontiers to two analysis knobs:
#   (a) propagation damping: M = W + a*W^2 + a^2*W^3 for a in {0.25, 0.5, 0.75}
#   (b) candidate pool size: full pool (36-50) vs trimmed top-30 (by pool order)
# Frontier overlap (Jaccard) and top-candidate agreement across variants per type.
# Output: results/pareto_svz/sensitivity_summary.csv
import os, itertools
import numpy as np
import pandas as pd
import scipy.sparse as sp

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
OUT = os.path.join(BASE, "results", "pareto_svz")
MOD = os.path.join(BASE, "results", "modules_svz")
ENS = os.path.join(BASE, "results", "netID_grn_ensemble")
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

def build_M(ty):
    g = pd.read_csv(os.path.join(ENS, f"{ty}_old_svz_PR", "edges_signed.csv")) \
          .rename(columns={"weight": "w"})[["target", "regulator", "w"]]
    te = pd.read_csv(os.path.join(MOD, f"{ty}_module_tf_edges.csv")) \
           .rename(columns={"rho": "w"})[["module_gene", "regulator", "w"]] \
           .rename(columns={"module_gene": "target"})
    e = pd.concat([g, te], ignore_index=True)
    e = e.groupby(["target", "regulator"], as_index=False)["w"].mean()
    genes = sorted(set(e["target"]) | set(e["regulator"]))
    gidx = {x: i for i, x in enumerate(genes)}
    W = sp.csr_matrix((e["w"].values,
                       ([gidx[x] for x in e["target"]], [gidx[x] for x in e["regulator"]])),
                      shape=(len(genes), len(genes)))
    colsum = np.asarray(np.abs(W).sum(axis=0)).ravel()
    colsum[colsum == 0] = 1.0
    W = W @ sp.diags(1.0 / colsum)
    return genes, gidx, W

rows = []
for ty in types:
    tfs = pool[pool.type == ty].regulator.tolist()
    mods = module_genes(ty)
    te = pd.read_csv(os.path.join(MOD, f"{ty}_module_tf_edges.csv"))
    id_regs = set(te[te.module == "identity"].regulator)
    ag_set = mods.get("aging_driver", set())
    id_set = id_regs | set(mods.get("identity", set()))
    genes, gidx, W0 = build_M(ty)
    ag_idx = np.array([gidx[g] for g in ag_set if g in gidx])
    id_idx = np.array([gidx[g] for g in id_set if g in gidx])
    names_full = np.array([t for t in tfs if t in gidx])
    if len(names_full) > 30:
        names_trim = names_full[:30]
    else:
        names_trim = names_full
    variants = {}
    for damp in (0.25, 0.5, 0.75):
        M = (W0 + damp * (W0 @ W0) + damp ** 2 * (W0 @ W0 @ W0)).tocsr()
        variants[f"damp{damp}"] = (M, names_full)
    variants["pool30"] = ((W0 + 0.5 * (W0 @ W0) + 0.25 * (W0 @ W0 @ W0)).tocsr(), names_trim)

    res = {}
    for tag, (M, names) in variants.items():
        rows_t = np.array([gidx[t] for t in names])
        infl = np.asarray(M[rows_t].todense())
        rej_v = np.abs(infl[:, ag_idx]).sum(axis=1)
        drf_v = np.abs(infl[:, id_idx]).sum(axis=1)
        cls = [np.array(list(itertools.combinations(range(len(names)), k)))
               for k in (2, 3, 4)]
        rej = np.concatenate([rej_v[cl].sum(axis=1) for cl in cls])
        drf = np.concatenate([np.abs(drf_v[cl].sum(axis=1)) for cl in cls])
        fac = np.concatenate([np.array([", ".join(names[c]) for c in cl]) for cl in cls])
        fidx = list_pareto(rej, drf)
        med_d = np.median(drf)
        cand = np.where(drf <= med_d)[0]
        top = fac[cand[np.argmax(rej[cand])]]
        res[tag] = dict(rej=rej, fac=fac, fidx=set(fac[fidx]), top=top, rej_v=rej_v, names=names)
    ref = res["damp0.5"]
    def jac(a, b):
        u = a | b
        return len(a & b) / len(u) if u else np.nan
    j_damp = [jac(res[f"damp{d}"]["fidx"], ref["fidx"]) for d in (0.25, 0.75)]
    top_damp = [res[f"damp{d}"]["top"] == ref["top"] for d in (0.25, 0.75)]
    # pool-30 score stability (v1.1.2 review round): correlate full-pool vs
    # trimmed-pool rejuvenation scores over the SHARED combination space
    # (combos entirely within the top-30), Pearson, as for damp_rej_rho
    posf = {t: i for i, t in enumerate(res["damp0.5"]["names"])}
    trim_pos = [posf[t] for t in res["pool30"]["names"]]
    cls_sh = [np.array(list(itertools.combinations(trim_pos, k))) for k in (2, 3, 4)]
    full_sh = np.concatenate([res["damp0.5"]["rej_v"][cl].sum(axis=1) for cl in cls_sh])
    trim_sh = np.concatenate([res["pool30"]["rej_v"][cl].sum(axis=1) for cl in cls_sh])
    pool30_rho = float(np.corrcoef(full_sh, trim_sh)[0, 1]) if len(full_sh) > 1 else float("nan")
    rows.append(dict(
        type=ty,
        damp_jaccard_025=round(float(j_damp[0]), 3),
        damp_jaccard_075=round(float(j_damp[1]), 3),
        damp_top_agree=bool(np.all(top_damp)),
        damp_rej_rho=round(float(np.corrcoef(res["damp0.25"]["rej"], res["damp0.75"]["rej"])[0, 1]), 3),
        pool30_top=ref["top"] == res["pool30"]["top"],
        pool30_rej_rho=round(pool30_rho, 3),
        top_candidate=ref["top"]))

S = pd.DataFrame(rows)
S.to_csv(os.path.join(OUT, "sensitivity_summary.csv"), index=False)
print(S.to_string(index=False), flush=True)
print("SENSITIVITY_DONE", flush=True)
