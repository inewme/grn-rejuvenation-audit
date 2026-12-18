# -*- coding: utf-8 -*-
"""65d_pdx_modules.py: modules + TF->module correlation edges for the perturb-seq
back-validation (framework recipes: 40b rank-corr edges; 60 ageup module).

Module definitions (both derived from control data only -> no perturbation
circularity):
  - Identity module: HVG3000 of the PD32 control arm (cell_ranger, log-normalized)
    -- the genes carrying the reference (NT) expression profile that the measured
    identity readout (1 - Pearson pseudobulk vs NT) is driven by. The original plan
    (dominant Leiden cluster markers, 13b recipe) is not applicable here: the
    control arm clusters along a proliferation gradient (largest cluster = MKI67/
    CENPF cycling cells, 25% of cells), i.e. there is no dominant identity cluster
    in this fibroblast culture. Recorded in cluster_diagnostics.txt.
  - Aging module: PD32-vs-PD14 WT age-up genes (lfc_age > 0.5, script-60 recipe,
    no PR criterion; only 19 genes in this dataset -- limitation).

TF->module edges: Spearman-style rank correlation between each module gene and
all perturbed-TF genes across control-arm cells, |rho| >= 0.3, top-5 TFs per gene
(40b recipe, log1p of raw counts).

Outputs (results/sengstack_perturbseq/): modules.csv, module_tf_edges.csv,
cluster_diagnostics.txt
"""
import warnings
warnings.simplefilter("ignore")
import os

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import rankdata

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
RES = os.path.join(BASE, "results", "sengstack_perturbseq")
H5 = os.path.join(BASE, "data", "sengstack_perturbseq", "pd32_control_cells.h5ad")
TFS = pd.read_csv(os.path.join(BASE, "results", "netID_grn_pdx", "pdx_tfs.csv"))["tf"].astype(str).tolist()

log_lines = []
def log(m):
    print(m, flush=True); log_lines.append(str(m))

A = sc.read_h5ad(H5)
X = sp.csr_matrix(A.X)
genes = np.asarray(A.var_names).astype(str)
n = A.n_obs
log(f"control arm: {n} cells x {X.shape[1]} genes; arms: "
    f"{A.obs['celltype'].value_counts().to_dict()}")

# ---------- diagnostic clustering (documents the lack of a dominant identity cluster) ----------
B = A.copy()
sc.pp.normalize_total(B, target_sum=1e4)
sc.pp.log1p(B)
sc.pp.highly_variable_genes(B, n_top_genes=3000, flavor="cell_ranger", subset=True)
hvg = set(B.var_names.astype(str))
log(f"identity module = HVG3000 of control arm: {len(hvg)} genes")
sc.pp.scale(B, max_value=10)
sc.tl.pca(B, n_comps=50, svd_solver="arpack")
sc.pp.neighbors(B, n_neighbors=30, n_pcs=30)
for res in (0.6, 1.0):
    sc.tl.leiden(B, resolution=res, key_added=f"le_{res}", flavor="igraph",
                 n_iterations=2)
lab = B.obs["le_0.6"].astype(str).values
ct = B.obs["celltype"].astype(str).values
log("leiden_0.6 cluster x arm:\n" +
    str(pd.crosstab(pd.Series(lab, name="cluster"), pd.Series(ct, name="arm"))))
dom = pd.Series(lab).value_counts().idxmax()
dm = lab == dom
md = np.asarray(X[dm].mean(axis=0)).ravel()
mr = np.asarray(X[~dm].mean(axis=0)).ravel()
lfc_dom = np.log2((md / dm.sum() + 1) / (mr / (~dm).sum() + 1))
top = np.argsort(-lfc_dom)[:10]
log(f"largest cluster {dom} ({dm.sum()} cells) top genes: {genes[top]} "
    f"-> proliferation gradient, not a dominant identity cluster "
    f"(documented; HVG-based identity module used instead)")
del B

# ---------- aging module (script 64 lfc table) ----------
npz = np.load(os.path.join(RES, "lfc_tables.npz"), allow_pickle=True)
lfc_age = pd.Series(npz["lfc_age"], index=npz["genes"])
aging = (lfc_age > 0.5).reindex(genes).fillna(False).values
log(f"aging module (lfc_age>0.5): {int(aging.sum())} genes: "
    f"{genes[aging][:25].tolist()}")

# ---------- modules.csv ----------
mod = pd.DataFrame({"gene": genes, "log2fc_age": lfc_age.reindex(genes).fillna(0).values})
mod["module"] = np.where(aging, "aging_driver",
                         np.where(pd.Series(genes).isin(hvg).values, "identity", ""))
mod = mod[mod["module"] != ""]
mod.to_csv(os.path.join(RES, "modules.csv"), index=False)
log(f"modules.csv saved: identity={int((mod.module == 'identity').sum())}, "
    f"aging_driver={int((mod.module == 'aging_driver').sum())}")

# ---------- TF->module edges (40b recipe) ----------
gpos = {g: i for i, g in enumerate(genes)}
tf_idx = np.array([i for i, g in enumerate(genes) if g in set(TFS)])
keep = np.array([g in gpos for g in mod["gene"].to_numpy()])
mod_keep = mod["gene"].to_numpy()[keep]
mod_mod = mod["module"].to_numpy()[keep]
mod_idx = np.array([gpos[g] for g in mod_keep])
log(f"edge computation: {len(tf_idx)} TF columns x {len(mod_idx)} module genes "
    f"over {n} cells")
Xl = np.log1p(X.toarray().astype(np.float32))
tf_mat = Xl[:, tf_idx]
md_mat = Xl[:, mod_idx]
del Xl
r_tf = np.apply_along_axis(rankdata, 0, tf_mat)
r_md = np.apply_along_axis(rankdata, 0, md_mat)
r_tf = (r_tf - r_tf.mean(0)) / (r_tf.std(0) + 1e-9)
r_md = (r_md - r_md.mean(0)) / (r_md.std(0) + 1e-9)
corr = (r_md.T @ r_tf) / r_tf.shape[0]
tfs = genes[tf_idx]
rows = []
for j, (g, mname) in enumerate(zip(mod_keep, mod_mod)):
    cand = np.where(np.abs(corr[j]) >= 0.3)[0]
    cand = cand[tfs[cand] != g]  # exclude self-pairs: a TF that is itself a
    # module gene has rho = 1 with itself by construction, which would seed
    # trivial self-loops into the propagation graph (2.8) and the TRRUST audit
    if len(cand) == 0:
        continue
    top = cand[np.argsort(-np.abs(corr[j, cand]))][:5]
    for t in top:
        rows.append({"module_gene": g, "module": mname, "regulator": tfs[t],
                     "rho": float(corr[j, t])})
edges = pd.DataFrame(rows)
edges.to_csv(os.path.join(RES, "module_tf_edges.csv"), index=False)
log(f"module_tf_edges.csv saved: {len(edges)} edges, "
    f"{edges.regulator.nunique()} regulators, "
    f"aging edges={int((edges.module == 'aging_driver').sum())}, "
    f"identity edges={int((edges.module == 'identity').sum())}")

with open(os.path.join(RES, "cluster_diagnostics.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(log_lines))
print("PDX_MODULES_DONE", flush=True)
