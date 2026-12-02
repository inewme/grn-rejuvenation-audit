# 45_roux_scnym.py: end-to-end identity validation per plan 4.3.
# Train scNym per Roux screen dataset: Young_NT cells labeled by self-clusters (msc: leiden_1.0
# from 13b; adipo: obs['leiden']), all other (age x combo) cells as query.
# Identity confidence per cell -> per-combo drift -> correlate with framework drift_mag
# (independent GRN prediction) and cluster-composition L2.
# Output: results/roux_scnym/<ds>_scnym_summary.csv (+ per-cell csv)
import warnings
warnings.simplefilter("ignore")
import os
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import scnym.api as sa
from scipy.stats import spearmanr

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
OUT = os.path.join(BASE, "results", "roux_scnym")
os.makedirs(OUT, exist_ok=True)
DS = {
    "msc_screen": (os.path.join(BASE, "data", "raw", "GSE176206_msc_screen.h5ad"), "leiden_1.0"),
    "adipo_screen": (os.path.join(BASE, "data", "raw", "GSE176206_adipo_screen.h5ad"), "leiden"),
}

summ_all, cell_all = [], []
for ds, (path, lab_col) in DS.items():
    print(f"\n===== {ds} =====", flush=True)
    A = sc.read_h5ad(path)
    # labels: young NT cells by self-clusters
    if ds == "msc_screen":
        cl = pd.read_csv(os.path.join(BASE, "results", "msc_screen_cell_clusters.csv"),
                         index_col=0)
        A.obs[lab_col] = cl.loc[A.obs_names, lab_col].astype(str).values
    else:
        A.obs[lab_col] = A.obs[lab_col].astype(str)
    is_ref = ((A.obs["age"].astype(str) == "Young") &
              (A.obs["combination_short"].astype(str) == "NT")).values
    lab = np.full(A.n_obs, sa.UNLABELED_TOKEN, dtype=object)
    lab[is_ref] = A.obs[lab_col].astype(str).values[is_ref]
    A.obs["cell_type"] = pd.Categorical(lab)
    print("ref cells:", int(is_ref.sum()), "clusters:", len(set(lab[is_ref])), flush=True)

    sc.pp.highly_variable_genes(A, n_top_genes=4000)
    A = A[:, A.var["highly_variable"]].copy()
    X = A.X
    mx = X.data.max() if sp.issparse(X) else X.max()
    if mx > 30:
        sc.pp.normalize_total(A, target_sum=1e4)
        sc.pp.log1p(A)
    print("subset:", A.shape, flush=True)

    model_dir = os.path.join(BASE, "data", "processed", f"scnym_model_{ds}")
    os.makedirs(model_dir, exist_ok=True)
    config = dict(sa.CONFIGS["default"])
    config.update({"groupby": "cell_type", "domain_groupby": "age",
                   "out_path": model_dir, "key_added": "scNym",
                   "trained_model": None, "model_weights": None,
                   "split_number": 0, "search_number": 0, "save_freq": 100,
                   "tensorboard": False})
    sa.scnym_train(A, config)
    config["trained_model"] = model_dir   # predict API requires a saved-model path
    sa.scnym_predict(A, config)
    conf_col = [c for c in A.obs.columns if "scNym" in c and c != "scNym_pred"]
    conf_col = conf_col[0] if conf_col else None
    print("conf col:", conf_col, "obs cols:", [c for c in A.obs.columns if "scNym" in c], flush=True)
    A.obs[[c for c in A.obs.columns if "scNym" in c] + ["age", "combination_short"]] \
        .to_csv(os.path.join(OUT, f"{ds}_scnym_per_cell.csv"))

    obs = A.obs.copy()
    obs["conf"] = pd.to_numeric(obs[conf_col], errors="coerce")
    yq05 = obs.loc[is_ref, "conf"].quantile(0.05)
    ymed = obs.loc[is_ref, "conf"].median()
    rows = []
    for (age, cb), g in obs.groupby(["age", "combination_short"]):
        rows.append({"dataset": ds, "age": str(age), "combination": str(cb), "n": len(g),
                     "scnym_med": round(float(g["conf"].median()), 4),
                     "scnym_mean": round(float(g["conf"].mean()), 4),
                     "frac_below_young_q05": round(float((g["conf"] < yq05).mean()), 4)})
    s = pd.DataFrame(rows)
    s["scnym_drift"] = ((ymed - s["scnym_med"]) / ymed).round(4)
    s.to_csv(os.path.join(OUT, f"{ds}_scnym_summary.csv"), index=False)
    print(s.to_string(index=False), flush=True)
    s["label"] = s.age + "_" + s.combination
    summ_all.append(s)
    c = obs[["conf", "age", "combination_short"]].copy()
    c["dataset"] = ds
    cell_all.append(c)
    del A

# ---- correlations: framework drift_mag vs scNym drift (Aged, non-NT) ----
pd.concat(cell_all).to_csv(os.path.join(OUT, "all_cells_scnym.csv"), index=False)
S = pd.concat(summ_all, ignore_index=True)
pv = pd.read_csv(os.path.join(BASE, "results", "roux_validation", "all_predictions.csv"))
comp = pd.read_csv(os.path.join(BASE, "results", "msc_identity_composition_local.csv"))
print("\n==== end-to-end check ====", flush=True)
for ds in DS:
    a = S[(S.dataset == ds) & (S.age == "Aged") & (S.combination != "NT")] \
        .set_index("combination")["scnym_drift"]
    p = pv[(pv.dataset == ds)].set_index("combination")["drift_mag"]
    com = a.index.intersection(p.index)
    rho, pp = spearmanr(a[com], p[com])
    print(f"framework drift_mag vs scNym drift [{ds}]: rho={rho:.3f} p={pp:.3f} n={len(com)}", flush=True)
    if ds == "msc_screen":
        for res in (0.6, 1.0):
            cc = comp[(comp.age == "Aged") & (comp.leiden_res == res)] \
                .set_index("combination")["composition_L2"]
            cm = a.index.intersection(cc.index)
            rho2, pp2 = spearmanr(a[cm], cc[cm])
            print(f"  composition_L2(res{res}) vs scNym drift: rho={rho2:.3f} p={pp2:.3f} n={len(cm)}", flush=True)
    # sanity: aged NT vs young NT baseline
    nt = S[(S.dataset == ds) & (S.combination == "NT")]
    print("  NT baseline:", nt[["age", "scnym_med", "scnym_drift"]].to_string(index=False), flush=True)
print("ROUX_SCNYM_DONE", flush=True)
