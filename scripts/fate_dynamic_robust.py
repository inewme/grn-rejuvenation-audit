# -*- coding: utf-8 -*-
"""复刻 NetID FateDynamic_py.py 的 palantir 分支，但修复 ARPACK 不收敛:
小数据集直接稠密求特征向量兜底。输出格式与 FateRes.h5ad 完全一致。
用法: python fate_dynamic_robust.py <input.h5ad> <cluster_label> <root_cell> <out_dir>
"""
import sys, os, warnings
warnings.simplefilter("ignore")
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.sparse.linalg as spsl

import scanpy as sc
import anndata
import palantir
import palantir.core as pcore

# ---- ARPACK 兜底补丁 ----
_orig_eigs = spsl.eigs
def robust_eigs(A, k=1, **kw):
    try:
        return _orig_eigs(A, k, **kw)
    except Exception:
        M = A.toarray() if sp.issparse(A) else np.asarray(A)
        w, v = np.linalg.eig(M)
        idx = np.argsort(w.real)[-k:]
        return w.real[idx], v[:, idx]
pcore.eigs = robust_eigs  # palantir.core 顶部 from-import 的引用

input_h5, cluster_label, root, out_dir = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
nhvgs, ndcs, nwp = 3000, 10, 500

ad = sc.read_h5ad(input_h5)
ad.obs[cluster_label] = [str(x).replace(" ", "_") for x in ad.obs[cluster_label]]
sc.pp.filter_genes(ad, min_counts=10)
sc.pp.normalize_per_cell(ad)
sc.pp.log1p(ad)
sc.pp.highly_variable_genes(ad, n_top_genes=nhvgs)
sc.pp.pca(ad)
pca_df = pd.DataFrame(ad.obsm["X_pca"], index=ad.obs_names)
knn = min(30, pca_df.shape[0] - 5)
dm = palantir.utils.run_diffusion_maps(pca_df, n_components=ndcs, knn=knn)
ms = palantir.utils.determine_multiscale_space(dm)
pr = pcore.run_palantir(ms, root, num_waypoints=nwp, knn=knn)

fate_prob = pr._branch_probs.copy()
mapped = ad.obs[cluster_label][fate_prob.columns].values
# 同一 celltype 的多个 terminal state 会产生重复列名, 导致 h5 写 obs 崩溃(只剩 X, var 丢失)
fate_prob.columns = [f"{ct}_{i}" for i, ct in enumerate(mapped)]
print("terminal states:", fate_prob.shape[1], flush=True)

os.makedirs(out_dir, exist_ok=True)
Xm = ad.X.toarray() if sp.issparse(ad.X) else np.asarray(ad.X)
raw = pd.DataFrame(Xm.T, index=ad.var_names, columns=ad.obs_names)
# 注意: anndata>=0.12 对 AnnData(X=DataFrame) 不再从列名构建 var, 必须显式传
obs_df = fate_prob.copy()
obs_df["pseudotime"] = pr._pseudotime
save = anndata.AnnData(
    X=np.asarray(raw.T.values, dtype=np.float32),
    obs=obs_df,                              # index=细胞条形码
    var=pd.DataFrame(index=list(raw.index)), # index=基因
)
save.write(os.path.join(out_dir, "FateRes.h5ad"))
print("FateRes.h5ad saved OK", flush=True)
