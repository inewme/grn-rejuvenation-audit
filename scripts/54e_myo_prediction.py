# 54e_myo_prediction.py: framework identity-axis prediction for Msx1 in myo.
# For each source (AdipoA, LungMyo): baseline (Tg-) ensemble GRN magnitude edges
# (freq_edges.csv from 29d) + TF->identity-module edges -> propagation
# M = W + 0.5W^2 + 0.25W^3 -> Msx1 identity-drift score vs 500 random single-TF
# null. Measured counterpart: results/myo_validation/myo_outcome_summary.csv.
import os
import itertools
import numpy as np
import pandas as pd
import scipy.sparse as sp

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
GDIR = os.path.join(BASE, "results", "netID_grn_myo")
RESD = os.path.join(BASE, "results", "myo_validation")
DAMP = 0.5
N_NULL = 500

import scanpy as sc
import anndata as ad

rows = []
for src in ["AdipoA", "LungMyo"]:
    lab = f"Myo_{src}_Tgneg"
    fe = pd.read_csv(os.path.join(GDIR, lab, "freq_edges.csv"))
    fe = fe.rename(columns={"mean_imp": "w"})[["target", "regulator", "w"]]
    if len(fe) == 0:
        print(f"[skip] {lab}: no freq_edges"); continue
    tfs = sorted(set(fe["target"]) | set(fe["regulator"]))

    # baseline cells for identity module + correlation edges
    A = sc.read_h5ad(os.path.join(BASE, "data", "myo_grn", f"{lab}_cells.h5ad"))
    X = sp.csr_matrix(A.X)
    # leiden clusters -> identity module = per-cluster markers (log2FC>1, top50/cluster)
    B = A.copy()
    sc.pp.highly_variable_genes(B, n_top_genes=2000, flavor="seurat")
    Bb = B[:, B.var.highly_variable]
    sc.pp.scale(Bb, max_value=10)
    sc.tl.pca(Bb, n_comps=min(30, Bb.n_vars - 1), svd_solver="arpack")
    sc.pp.neighbors(Bb, n_neighbors=30, n_pcs=min(30, Bb.n_vars - 1))
    sc.tl.leiden(Bb, resolution=1.0, key_added="lk")
    A.obs["lk"] = pd.Categorical(Bb.obs["lk"].values)
    ident_genes = set()
    Xarr = None
    sc.tl.rank_genes_groups(A, "lk", method="wilcoxon")
    for cl in A.obs["lk"].cat.categories:
        names = sc.get.rank_genes_groups_df(A, group=cl).head(50)["names"]
        ident_genes |= set(names)
    ident_genes = [g for g in ident_genes if g in set(A.var_names)]
    print(f"{lab}: identity module {len(ident_genes)} genes, "
          f"clusters {A.obs['lk'].nunique()}, TFs {len(tfs)}", flush=True)

    # TF->module correlation edges (top-5 per gene, |rho|>=0.3)
    gi = {g: i for i, g in enumerate(A.var_names)}
    Msub = np.asarray(X[:, [gi[g] for g in ident_genes]].todense(), dtype=np.float64)
    ti = {t: i for i, t in enumerate(tfs)}
    Tsub = np.asarray(X[:, [gi[t] for t in tfs if t in gi]].todense(), dtype=np.float64)
    tfs_in = [t for t in tfs if t in gi]
    Mc = Msub - Msub.mean(0)
    Tc = Tsub - Tsub.mean(0)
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
    print(f"{lab}: tf_edges {len(te)}", flush=True)

    # propagation graph
    e = pd.concat([fe, te], ignore_index=True)
    e["w"] = e["w"].abs()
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

    id_idx = np.array([gidx[g] for g in ident_genes if g in gidx])
    id_regs = sorted(set(te["regulator"]))
    ir_idx = np.array([gidx[g] for g in id_regs if g in gidx])
    # Msx1 influence on identity regulatory TFs (single factor)
    if "Msx1" not in gidx:
        print(f"{lab}: Msx1 not in GRN"); continue
    infl = np.asarray(M[[gidx["Msx1"]]].todense())
    score = float(np.abs(infl[0, ir_idx]).sum())
    # null: random single TFs from the GRN TF list
    rng = np.random.default_rng(42)
    pool = [t for t in tfs if t in gidx and t != "Msx1"]
    null = []
    for _ in range(N_NULL):
        t0 = pool[rng.integers(len(pool))]
        inf0 = np.asarray(M[[gidx[t0]]].todense())
        null.append(float(np.abs(inf0[0, ir_idx]).sum()))
    null = np.array(null)
    pval = float((null >= score).mean())
    rows.append(dict(source=src, factor="Msx1", n_identity_genes=len(ident_genes),
                     n_tf_edges=len(te), identity_score=round(score, 4),
                     null_mean=round(float(null.mean()), 4),
                     null_p95=round(float(np.quantile(null, 0.95)), 4),
                     p_null=round(pval, 3)))

out = pd.DataFrame(rows)
out.to_csv(os.path.join(RESD, "myo_identity_prediction.csv"), index=False)
print(out.to_string(index=False), flush=True)
print("MYO_PREDICTION_DONE", flush=True)
