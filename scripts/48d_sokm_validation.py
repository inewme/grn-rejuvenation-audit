# 48d_sokm_validation.py: OUT-OF-SAMPLE identity-axis replication on the Roux SOKM timecourse
# datasets (GSE176206 msc_sokm / adipo_sokm) -- independent animals/cells, never used in any
# framework fitting. Measures: pasta age, expr-correlation identity drift, cluster-composition
# L2, per-cell drift along velocity pseudotime. Compares with framework SOKM predictions
# from the screen back-validation (results/roux_validation/all_predictions.csv).
# Legacy h5ad (adipo) uses /__categories codes; handled via h5py.
import warnings
warnings.simplefilter("ignore")
import os, re, gzip
import numpy as np
import pandas as pd
import h5py
import anndata as ad
import scipy.sparse as sp
from pathlib import Path

BASE = Path(r"D:\code\bioinformatics\yinguojiyintiaokongwangluo")
OUT = BASE / "results" / "sokm_validation"
OUT.mkdir(parents=True, exist_ok=True)

TRANS_PAT = re.compile(
    r"^(rtTA-IRES-EGFP|M2rtTAADDGENE20342FULL|FUW-M2rtTA.fulllength|"
    r"A2A|P2A|T2A|E2A|Cre|NeoR)$", re.I)

def _dec(x):
    return x.decode() if isinstance(x, (bytes, np.bytes_)) else x

def load_legacy(f):
    """manual loader supporting both legacy (__categories) and modern h5ad"""
    with h5py.File(f, "r") as h:
        Xd = h["X"]
        if isinstance(Xd, h5py.Group):          # sparse csr
            X = sp.csr_matrix((Xd["data"][:], Xd["indices"][:], Xd["indptr"][:]),
                              shape=tuple(Xd.attrs["shape"]))
        else:
            X = Xd[:].astype(np.float32)
        # var names
        vg = h["var"]
        vidx_col = None
        if "_index" in vg.attrs:
            vidx_col = vg.attrs["_index"]
            vidx_col = _dec(vidx_col) if isinstance(vidx_col, bytes) else vidx_col
        for cand in [vidx_col, "_index", "index"]:
            if cand and cand in vg and isinstance(vg[cand], h5py.Dataset):
                var_names = [_dec(x) for x in vg[cand][:]]
                break
        else:
            var_names = [f"g{i}" for i in range(X.shape[1])]
        # obs
        og = h["obs"]
        idx_col = None
        if "_index" in og.attrs:
            idx_col = og.attrs["_index"]
            idx_col = _dec(idx_col) if isinstance(idx_col, bytes) else idx_col
        for cand in [idx_col, "_index", "index"]:
            if cand and cand in og and isinstance(og[cand], h5py.Dataset):
                obs_names = [_dec(x) for x in og[cand][:]]
                break
        else:
            raise KeyError(f"no obs index column found; keys={list(og.keys())}")
        obs = pd.DataFrame(index=obs_names)
        if "__categories" in og:                 # legacy: codes -> __categories
            cats_all = og["__categories"]
            for col in og.keys():
                if col in ("_index", "index", "__categories", "barcode"):
                    continue
                g = og[col]
                if col in cats_all:
                    codes = (g[:] if isinstance(g, h5py.Dataset) else g["codes"][:]).astype(int)
                    cats = [_dec(x) for x in cats_all[col][:]]
                    obs[col] = [cats[c] for c in codes]
                else:
                    vals = g[:] if isinstance(g, h5py.Dataset) else g["codes"][:]
                    try:
                        obs[col] = [_dec(x) for x in vals]
                    except Exception:
                        obs[col] = vals
        else:                                    # modern: categorical groups or plain
            for col in og.keys():
                if col in ("_index", "index"):
                    continue
                g = og[col]
                if isinstance(g, h5py.Group) and "categories" in g and "codes" in g:
                    cats = [_dec(x) for x in g["categories"]["data"][:]]
                    codes = g["codes"][:].astype(int)
                    obs[col] = [cats[c] for c in codes]
                elif isinstance(g, h5py.Dataset):
                    vals = g[:]
                    try:
                        obs[col] = [_dec(x) for x in vals]
                    except Exception:
                        obs[col] = vals
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=var_names))

def load_dense_dedup(f):
    """dense X path: chunked read with QC row mask, transgene column drop and
    duplicate-symbol folding done during accumulation -- peak memory = one matrix."""
    with h5py.File(f, "r") as h:
        og = h["obs"]
        idx_col = None
        if "_index" in og.attrs:
            idx_col = og.attrs["_index"]
            idx_col = _dec(idx_col) if isinstance(idx_col, bytes) else idx_col
        for cand in [idx_col, "_index", "index"]:
            if cand and cand in og and isinstance(og[cand], h5py.Dataset):
                obs_names = [_dec(x) for x in og[cand][:]]
                break
        else:
            raise KeyError(f"no obs index: {list(og.keys())}")
        obs = pd.DataFrame(index=obs_names)
        cats_all = og["__categories"] if "__categories" in og else None
        for col in og.keys():
            if col in ("_index", "index", "__categories", "barcode"):
                continue
            g = og[col]
            if cats_all is not None and col in cats_all:
                codes = (g[:] if isinstance(g, h5py.Dataset) else g["codes"][:]).astype(int)
                cats = [_dec(x) for x in cats_all[col][:]]
                obs[col] = [cats[c] for c in codes]
            else:
                vals = g[:] if isinstance(g, h5py.Dataset) else g["codes"][:]
                try:
                    obs[col] = [_dec(x) for x in vals]
                except Exception:
                    obs[col] = vals
        vg = h["var"]
        vidx = None
        for cand in [vg.attrs.get("_index"), "_index", "index"]:
            if cand:
                cand = _dec(cand) if isinstance(cand, bytes) else cand
                if cand in vg and isinstance(vg[cand], h5py.Dataset):
                    vidx = [_dec(x) for x in vg[cand][:]]
                    break
        keep = np.ones(len(obs), bool)
        if "n_counts" in obs: keep &= (obs.n_counts >= 500) & (obs.n_counts <= 60000)
        if "n_genes" in obs:  keep &= (obs.n_genes >= 200) & (obs.n_genes <= 7000)
        if "perc_mito" in obs: keep &= (obs.perc_mito < 10)
        syms_all = np.array([re.sub(r"\.\d+$", "", re.sub(r"-\d+$", "", s)) for s in vidx])
        m = np.array([not bool(TRANS_PAT.match(str(s))) for s in vidx])
        uniq_list, first_pos = [], {}
        for s in syms_all[m]:
            if s not in first_pos:
                first_pos[s] = len(uniq_list)
                uniq_list.append(s)
        dest = np.full(len(syms_all), -1, dtype=np.int64)   # source col -> uniq idx
        for j, s in enumerate(syms_all):
            if m[j] and s in first_pos:
                dest[j] = first_pos[s]
        rows = np.where(keep)[0]
        Xd = h["X"]
        n_rows, n_cols = Xd.shape
        n_uniq = len(uniq_list)
        Xout = np.empty((len(rows), n_uniq), dtype=np.float32)
        write_at = 0
        CH = 3000
        pos_set = set(rows.tolist())
        # map original row -> position in output rows
        row_pos = -np.ones(n_rows, dtype=np.int64)
        row_pos[rows] = np.arange(len(rows))
        for s in range(0, n_rows, CH):
            e = min(s + CH, n_rows)
            blk = Xd[s:e]
            rsel = row_pos[s:e]
            mask = rsel >= 0
            if not mask.any():
                continue
            sub = blk[mask][:, m]                       # chunk rows x kept cols
            acc = np.zeros((mask.sum(), n_uniq), dtype=np.float32)
            dsel = dest[m]
            # fold duplicate source columns into their unique destination
            order = np.argsort(dsel, kind="stable")
            ds = dsel[order]
            boundaries = np.searchsorted(ds, np.arange(n_uniq + 1))
            acc_g = np.add.reduceat(sub[:, order], boundaries[:-1], axis=1)
            acc[:, ds[boundaries[:-1]]] = acc_g  # may misalign for empty uniq cols
            Xout[rsel[mask]] = acc
    out = ad.AnnData(X=Xout, obs=obs.iloc[rows].copy(),
                     var=pd.DataFrame(index=pd.Index(uniq_list)))
    return out

def pasta_scores(a):
    import pyaging as pg
    feat = pd.read_csv(BASE / "data" / "raw" / "GSE224438" / "GSM7022367_1_features.tsv.gz",
                       sep="\t", header=None, names=["ens", "sym", "type"])
    sym2ens = feat.drop_duplicates("sym").set_index("sym")["ens"]
    ens = pd.Index(a.var_names).map(sym2ens)
    m = ens.notna()
    Xs = a.X[:, m]
    Xs = np.asarray(Xs, dtype=np.float32) if isinstance(Xs, np.ndarray) else sp.csr_matrix(Xs)
    B = ad.AnnData(X=Xs, obs=a.obs[["age", "treatment"]].copy())
    B.obs_names = a.obs_names
    B.var_names = pd.Index(ens[m])
    pg.predict.predict_age(B, clock_names="pastamouse")
    return B.obs["pastamouse"].values

def hvgs_and_pcs(a, obs, hvg_idx, n_pc=50, max_cells=15000, seed=0):
    """cluster subsample on pre-computed HVG columns; returns cluster label per full cell"""
    import scanpy as sc
    rng = np.random.default_rng(seed)
    if a.n_obs > max_cells:
        idx = np.sort(rng.choice(a.n_obs, max_cells, replace=False))
    else:
        idx = np.arange(a.n_obs)
    b = ad.AnnData(X=np.asarray(a.X[idx][:, hvg_idx], dtype=np.float32),
                   obs=obs.iloc[idx][["age", "treatment"]].copy())
    sc.pp.scale(b, max_value=10)
    sc.tl.pca(b, n_comps=min(n_pc, b.n_vars - 1), svd_solver="arpack")
    sc.pp.neighbors(b, n_neighbors=30, n_pcs=min(n_pc, b.n_vars - 1))
    sc.tl.leiden(b, resolution=1.0, key_added="lk")
    lk_full = pd.Series(index=obs.index, dtype=object)
    lk_full.loc[b.obs_names] = b.obs["lk"].values
    return lk_full

def corr_drift(Xhvg, ref_vec):
    # per-row Pearson vs ref (log-scale values), NaN-safe
    Xc = Xhvg - Xhvg.mean(1, keepdims=True)
    rc = ref_vec - ref_vec.mean()
    num = Xc @ rc
    den = np.sqrt((Xc ** 2).sum(1) * (rc ** 2).sum()) + 1e-12
    return num / den

def run_tissue(name):
    outs = [OUT / f"{name}_{f}.csv" for f in ("outcome_summary", "composition")]
    if all(o.exists() for o in outs):
        print(f"[skip] {name}: all outputs present", flush=True)
        return
    f = next((BASE / "data" / "raw").rglob(f"*{name}*.h5ad"))
    print(f"[{name}] loading {f.name} ...", flush=True)
    a = load_dense_dedup(f)
    print(f"[{name}] QC {a.shape}", flush=True)
    # log-normalize if not already (mx>=50 implies raw-ish counts)
    mx = a.X.max()
    if mx >= 50:
        import scanpy as sc
        sc.pp.normalize_total(a, target_sum=1e4)
        sc.pp.log1p(a)
    print(f"[{name}] maxval {mx:.2f} -> log-ready", flush=True)
    obs = a.obs
    if "treatment" not in obs.columns:
        obs = obs.rename(columns={"sample_treatment": "treatment"})
        a.obs["treatment"] = obs["treatment"].values
    grp_key = obs["age"].astype(str) + "|" + obs["treatment"].astype(str)

    # ---- pasta per cell
    pa = pasta_scores(a)
    df = obs[["age", "treatment"]].copy()
    df["pastamouse"] = pa
    df.to_csv(OUT / f"{name}_percell_pasta.csv")

    # ---- HVG matrix for identity readouts (manual chunked gene stats; avoids
    # scanpy's dense elem_mul on the full matrix)
    Xd = a.X if isinstance(a.X, np.ndarray) else None
    n, g = a.shape
    mean = np.zeros(g, np.float64); m2 = np.zeros(g, np.float64)
    for s in range(0, n, 4000):
        c = np.asarray(Xd[s:s + 4000], dtype=np.float64)
        mean += c.sum(0); m2 += (c * c).sum(0)
    mean /= n; var = m2 / n - mean ** 2
    disp = var / (np.abs(mean) + 1e-4)
    cand = np.where(mean > 0.05)[0]
    hvg_idx = cand[np.argsort(-disp[cand])[:2000]]
    Xhvg = np.asarray(Xd[:, hvg_idx], dtype=np.float32)
    hvg_names = np.array(a.var_names)[hvg_idx]
    del Xd

    # pseudobulk helper on ALL genes (log scale)
    def bulk(mask):
        if isinstance(a.X, np.ndarray):
            M = a.X[mask].mean(axis=0).astype(np.float64)
        else:
            M = sp.csr_matrix(a.X[mask]).sum(0).A1.astype(np.float64) / max(mask.sum(), 1)
        return M

    # baselines: same-age Tg+/Dox- (msc) or Tg- (adipo); also NegCtrl
    tr_vals = set(obs.treatment.astype(str).unique())
    base = ("Tg+/Dox-" if "Tg+/Dox-" in tr_vals else
            "Tg-" if "Tg-" in tr_vals else sorted(tr_vals)[0])
    rows = []
    for age in ["Young", "Aged"]:
        m_base = ((obs.age == age) & (obs.treatment.astype(str) == base)).values
        if m_base.sum() == 0:
            continue
        bl_bulk = bulk(m_base)
        # HVG-aligned bulk for correlation metrics
        bl_hvg = Xhvg[m_base].mean(0)
        for tr in obs.treatment.unique():
            m_g = ((obs.age == age) & (obs.treatment == tr)).values
            if m_g.sum() == 0:
                continue
            g_hvg = Xhvg[m_g].mean(0)
            drift_bulk = 1 - np.corrcoef(bl_hvg, g_hvg)[0, 1]
            percell = 1 - corr_drift(Xhvg[m_g], bl_hvg)
            rows.append(dict(tissue=name, age=age, treatment=tr, n=int(m_g.sum()),
                             pasta_med=float(np.median(pa[m_g])),
                             pasta_mean=float(np.mean(pa[m_g])),
                             drift_vs_doxneg=float(drift_bulk),
                             drift_percell_med=float(np.median(percell))))
    summ = pd.DataFrame(rows)
    summ.to_csv(OUT / f"{name}_outcome_summary.csv", index=False)
    print(summ.to_string(index=False), flush=True)

    # ---- per-cell drift along velocity pseudotime within induced cells
    if "velocity_pseudotime" in obs:
        induced = [v for v in tr_vals if v.startswith("Tg+") and "Dox-" not in v]
        m_ind = obs.treatment.astype(str).isin(induced).values
        vpt = obs.velocity_pseudotime.values[m_ind].astype(float)
        ok = np.isfinite(vpt)
        vpt, Xi, pai = vpt[ok], Xhvg[m_ind][ok], pa[m_ind][ok]
        m_base_all = (obs.treatment.astype(str) == base).values
        bl_hvg_all = Xhvg[m_base_all].mean(0)
        dcell = 1 - corr_drift(Xi, bl_hvg_all)
        bins = pd.qcut(vpt, 5, labels=False, duplicates="drop")
        tr = pd.DataFrame(dict(bin=bins, pasta=pai, drift=dcell, vpt=vpt))
        tsum = tr.groupby("bin").agg(n=("pasta", "size"), vpt=("vpt", "mean"),
                                     pasta_med=("pasta", "median"),
                                     drift_med=("drift", "median")).reset_index()
        tsum["tissue"] = name
        tsum.to_csv(OUT / f"{name}_trajectory.csv", index=False)
        print(tsum.to_string(index=False), flush=True)

    # ---- cluster composition L2 vs same-age baseline
    lk_full = hvgs_and_pcs(a, obs, hvg_idx)
    lk = lk_full.values
    has_cl = np.array([k is not None and k == k for k in lk], dtype=bool)
    comp_rows = []
    for age in ["Young", "Aged"]:
        m_base = ((obs.age == age) & (obs.treatment.astype(str) == base) & has_cl).values
        if m_base.sum() == 0:
            continue
        cb = np.bincount(lk[m_base].astype(int))
        pb = cb / cb.sum()
        for tr in obs.treatment.unique():
            m_g = ((obs.age == age) & (obs.treatment == tr) & has_cl).values
            if m_g.sum() == 0:
                continue
            cg = np.bincount(lk[m_g].astype(int))
            pg_ = cg / cg.sum()
            K = max(len(pb), len(pg_))
            L2 = float(np.sqrt(np.sum((np.pad(pb, K) - np.pad(pg_, K)) ** 2)))
            comp_rows.append(dict(tissue=name, age=age, treatment=tr,
                                  n=int(m_g.sum()), n_total=int(m_g.sum()) + int((~has_cl & (obs.age == age) & (obs.treatment == tr)).values.sum()),
                                  n_clusters=int((cg > 0).sum()), compL2_vs_doxneg=L2))
    comp = pd.DataFrame(comp_rows)
    comp.to_csv(OUT / f"{name}_composition.csv", index=False)
    print(comp.to_string(index=False), flush=True)

    # free memory
    del a, Xhvg, lk_full
    import gc; gc.collect()

def framework_rank():
    p = pd.read_csv(BASE / "results" / "roux_validation" / "all_predictions.csv")
    rows = []
    for ds in ["msc_screen", "adipo_screen"]:
        sub = p[(p.dataset == ds)].copy()
        sub["rank_drift"] = sub.drift_mag.rank(ascending=False)
        sub["rank_rej"] = sub.rej_mag.rank(ascending=False)
        for c in ["SOKM", "SOK"]:
            r = sub[sub.combination == c]
            if len(r):
                rows.append(dict(dataset=ds, combination=c,
                                 pred_drift=round(float(r.drift_mag.iloc[0]), 3),
                                 rank_drift=int(r.rank_drift.iloc[0]), n_combos=len(sub),
                                 pred_rej_mag=round(float(r.rej_mag.iloc[0]), 3),
                                 rank_rej=int(r.rank_rej.iloc[0])))
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "framework_sokm_prediction_rank.csv", index=False)
    print(out.to_string(index=False), flush=True)

if __name__ == "__main__":
    framework_rank()
    for t in ["msc_sokm", "adipo_sokm"]:
        run_tissue(t)
    print("SOKM_VALIDATION_DONE", flush=True)
