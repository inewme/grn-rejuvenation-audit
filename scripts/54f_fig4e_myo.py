# 54f_fig4e_myo.py: Figure 4 panel (e) -- myogenic Msx1 negative control.
# Left: predicted identity-influence of Msx1 vs 500 random single-TF nulls
#       (per source; percentile annotation).
# Right: measured per-cell drift vs same-source baseline (mild displacement).
# Uses precomputed nulls regenerated deterministically (seed 42, same as 54e).
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import os
import sys
import scipy.sparse as sp

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
OUT = os.path.join(BASE, "results", "figures")
GDIR = os.path.join(BASE, "results", "netID_grn_myo")
RESD = os.path.join(BASE, "results", "myo_validation")
os.makedirs(OUT, exist_ok=True)

DAMP = 0.5
import scanpy as sc
import warnings
warnings.simplefilter("ignore")

def null_scores(lab):
    fe = pd.read_csv(os.path.join(GDIR, lab, "freq_edges.csv"))
    fe = fe.rename(columns={"mean_imp": "w"})[["target", "regulator", "w"]]
    tfs = sorted(set(fe["target"]) | set(fe["regulator"]))
    A = sc.read_h5ad(os.path.join(BASE, "data", "myo_grn", f"{lab}_cells.h5ad"))
    X = sp.csr_matrix(A.X)
    B = A.copy()
    sc.pp.highly_variable_genes(B, n_top_genes=2000, flavor="seurat")
    Bb = B[:, B.var.highly_variable]
    sc.pp.scale(Bb, max_value=10)
    sc.tl.pca(Bb, n_comps=min(30, Bb.n_vars - 1), svd_solver="arpack")
    sc.pp.neighbors(Bb, n_neighbors=30, n_pcs=min(30, Bb.n_vars - 1))
    sc.tl.leiden(Bb, resolution=1.0, key_added="lk")
    A.obs["lk"] = pd.Categorical(Bb.obs["lk"].values)
    sc.tl.rank_genes_groups(A, "lk", method="wilcoxon")
    ident_genes = []
    for cl in A.obs["lk"].cat.categories:
        ident_genes += list(sc.get.rank_genes_groups_df(A, group=cl).head(50)["names"])
    ident_genes = sorted(set(g for g in ident_genes if g in set(A.var_names)))
    gi = {g: i for i, g in enumerate(A.var_names)}
    Msub = np.asarray(X[:, [gi[g] for g in ident_genes]].todense(), dtype=np.float64)
    tfs_in = [t for t in tfs if t in gi]
    Tsub = np.asarray(X[:, [gi[t] for t in tfs_in]].todense(), dtype=np.float64)
    Mc = Msub - Msub.mean(0); Tc = Tsub - Tsub.mean(0)
    rho = (Tc.T @ Mc) / np.sqrt(np.outer((Tc ** 2).sum(0) + 1e-12, (Mc ** 2).sum(0) + 1e-12))
    edges = []
    tfs_arr = np.asarray(tfs_in)
    for j, gname in enumerate(ident_genes):
        r = np.abs(rho[:, j])
        cand = np.where(r >= 0.3)[0]
        cand = cand[tfs_arr[cand] != gname]  # exclude self-pairs (rho = 1 by construction)
        top = cand[np.argsort(-r[cand])][:5]
        for i in top:
            edges.append((gname, tfs_in[i], float(rho[i, j])))
    te = pd.DataFrame(edges, columns=["target", "regulator", "w"])
    e = pd.concat([fe, te], ignore_index=True)
    e["w"] = e["w"].abs()
    e = e.groupby(["target", "regulator"], as_index=False)["w"].mean()
    genes = sorted(set(e["target"]) | set(e["regulator"]))
    gidx = {x: i for i, x in enumerate(genes)}
    W = sp.csr_matrix((e["w"].values, ([gidx[x] for x in e["target"]], [gidx[x] for x in e["regulator"]])),
                      shape=(len(genes), len(genes)))
    cs = np.asarray(np.abs(W).sum(axis=0)).ravel(); cs[cs == 0] = 1.0
    W = W @ sp.diags(1.0 / cs)
    M = (W + DAMP * (W @ W) + DAMP ** 2 * (W @ W @ W)).tocsr()
    ir = sorted(set(te["regulator"]))
    ir_idx = np.array([gidx[g] for g in ir if g in gidx])
    pool = [t for t in tfs if t in gidx and t != "Msx1"]
    rng = np.random.default_rng(42)
    null = []
    for _ in range(500):
        t0 = pool[rng.integers(len(pool))]
        inf0 = np.asarray(M[[gidx[t0]]].todense())
        null.append(float(np.abs(inf0[0, ir_idx]).sum()))
    s = pd.read_csv(os.path.join(RESD, "myo_identity_prediction.csv"))
    score = float(s[s.source == lab.split("_")[1]].identity_score.iloc[0])
    return np.array(null), score

fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
srcs = [("AdipoA", "Myo_AdipoA_Tgneg"), ("LungMyo", "Myo_LungMyo_Tgneg")]
ax = axes[0]
pos = [0, 1]
for k, (name, lab) in enumerate(srcs):
    null, score = null_scores(lab)
    p = float((null >= score).mean())
    ax.hist(null, bins=40, color="#bdc3c7", alpha=0.85, density=True,
            label="random single-TF null (n=500)" if k == 0 else None)
    ax.axvline(score, color="#c0392b", lw=2,
               label="Msx1 predicted influence" if k == 0 else None)
    ax.text(score + 0.03, ax.get_ylim()[1] * (0.98 - 0.42 * k),
            f"{name}: score={score:.3f}, p={p:.2f}", color="#c0392b",
            ha="left", va="top", fontsize=9)
ax.set_xlabel("predicted identity-influence score")
ax.set_ylabel("density")
ax.set_title("(e) Msx1 identity-influence vs single-TF null\n"
             "(within null = no topological flag; not evidence of safety)")
ax.legend(fontsize=8, loc="upper right")

ax = axes[1]
summ = pd.read_csv(os.path.join(RESD, "myo_outcome_summary.csv"))
groups, vals, cols = [], [], []
for src in ["AdipoA", "LungMyo"]:
    s = summ[summ.source == src]
    base = s[s.treatment == "Tg-"].drift_percell_med.iloc[0]
    groups += [f"{src}\nTg- baseline", f"{src}\nTg+ (Msx1)"]
    vals += [base, s[s.treatment == "Tg+"].drift_percell_med.iloc[0]]
    cols += ["#95a5a6", "#c0392b"]
ax.bar(range(len(vals)), vals, color=cols)
ax.set_xticks(range(len(vals))); ax.set_xticklabels(groups, fontsize=8)
ax.set_ylabel("per-cell drift median (vs baseline)")
ax.set_title("measured displacement is mild\n(vs SOKM 0.32-0.42)")
plt.tight_layout()
plt.savefig(os.path.join(OUT, "fig4e_myo_msx1.png"), dpi=300)
print("FIG4E_DONE", flush=True)
