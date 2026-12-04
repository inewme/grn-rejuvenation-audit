# -*- coding: utf-8 -*-
"""63_pdx_prep.py: Sengstack PNAS 2026 single-TF Perturb-seq back-validation, prep.

Input: D:/program/bioinformaticsEnv/cache/exp3_merged_not_normalized.h5ad
  (36,514 cells x 36,601 genes, raw counts, CSR cells x genes; guide UMI columns in obs)

Data structure (verified):
  - WT arm: PD14/PD26/PD32 passage bools annotate only WT cells (6,809 total).
  - Perturbation arm (SampleName=UNKNOWN, 29,705 cells): 200 TF x 4 guide columns
    (CRA1/2 = activation, CRI1/2 = interference) + NT_1..6. Per the paper design
    this arm was collected at the PD32 stage (passage bools not set).
  - Assignment: dominance rule -- a cell is assigned to the TF with the highest
    total guide UMI if top1 >= 2 and strictly greater than top2; direction CRA/CRI
    by which direction's guides carry more UMIs. Strict one-TF-only counts are
    logged as a sensitivity reference (too few cells per TF, 14.6k 'mixed').

Outputs (results/sengstack_perturbseq/):
  percell_assigned.csv, prep_diagnostics.txt, raw_pseudobulk.csv, log_pseudobulk.csv
  (data/sengstack_perturbseq/pd32_control_cells.h5ad + manifest_netid.csv)
"""
import gc
import os
import re

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
H5 = r"D:\program\bioinformaticsEnv\cache\exp3_merged_not_normalized.h5ad"
RES = os.path.join(BASE, "results", "sengstack_perturbseq")
DAT = os.path.join(BASE, "data", "sengstack_perturbseq")
os.makedirs(RES, exist_ok=True); os.makedirs(DAT, exist_ok=True)

MIN_CELLS = 30          # perturbation kept for readouts
NETID_MAX_CELLS = 6000  # cap for GRN subset (pruneKnn runtime)
BLOCK = 2048            # cells per streamed block (low-RAM: GRN job runs in parallel)
CYCLE = ["MKI67", "TOP2A", "PCNA", "MCM2", "UBE2C", "CCND1", "BIRC5"]

log_lines = []
def log(msg):
    print(msg, flush=True)
    log_lines.append(str(msg))

# ---------------- 1. obs + var via h5py ----------------
log("reading obs/var via h5py ...")
with h5py.File(H5, "r") as h:
    og = h["obs"]
    bcs = np.array([x.decode() if isinstance(x, bytes) else x for x in og["_index"][:]])
    vg = h["var"]
    vidx = vg.attrs.get("_index")
    vidx = vidx.decode() if isinstance(vidx, bytes) else vidx
    genes = np.array([x.decode() if isinstance(x, bytes) else x for x in vg[vidx][:]])
    n_cells, n_genes = len(bcs), len(genes)
    sn_cats = [x.decode() if isinstance(x, bytes) else x
               for x in og["__categories"]["SampleName"][:]]
    sn = np.array([sn_cats[c] for c in og["SampleName"][:]])
    pd14 = og["PD14"][:].astype(bool); pd26 = og["PD26"][:].astype(bool)
    pd32 = og["PD32"][:].astype(bool)
    wt_flag = og["WT"][:].astype(np.float64)
    cra_agg = og["CRA"][:].astype(np.float64)
    cri_agg = og["CRI"][:].astype(np.float64)
    n_counts = og["n_counts"][:].astype(np.float64)
    n_genes_c = og["n_genes"][:]
    cols = [c for c in og.keys() if c not in ("_index", "__categories", "SampleName",
                                              "PD14", "PD26", "PD32", "WT", "CRA", "CRI",
                                              "log_counts", "n_counts", "n_genes")]
    guide_re = re.compile(r"^(.*)_(CRA[12]|CRI[12])$")
    tfd, nt_cols = {}, []
    for c in cols:
        m = guide_re.match(c)
        if m:
            tfd.setdefault((m.group(1),
                            "CRA" if m.group(2).startswith("CRA") else "CRI"), []).append(c)
        elif re.match(r"^NT_\d+$", c):
            nt_cols.append(c)
    tf_names = sorted(set(t for t, _ in tfd))
    tf_pos = {t: j for j, t in enumerate(tf_names)}
    act_cra = np.zeros((n_cells, len(tf_names)))
    act_cri = np.zeros((n_cells, len(tf_names)))
    for (t, d), cs in tfd.items():
        s = np.zeros(n_cells)
        for c in cs:
            s += og[c][:].astype(np.float64)
        (act_cra if d == "CRA" else act_cri)[:, tf_pos[t]] = s
    nt_total = np.zeros(n_cells)
    for c in nt_cols:
        nt_total += og[c][:].astype(np.float64)

ACT = act_cra + act_cri
log(f"cells={n_cells} genes={n_genes} | guide TFs={len(tf_names)} | NT cols={len(nt_cols)}")
incomplete = [t for t in tf_names
              if len(tfd.get((t, "CRA"), [])) + len(tfd.get((t, "CRI"), [])) != 4]
log(f"TFs without full 4 guides: {incomplete}")

# ---------------- 2. guide assignment (dominance rule) ----------------
# per-cell: top1 = highest-TF total UMI, top2 = second highest
sort2 = np.sort(ACT, axis=1)
top1_v = sort2[:, -1]; top2_v = sort2[:, -2] if n_cells and ACT.shape[1] > 1 else np.zeros(n_cells)
top1_j = np.argmax(ACT, axis=1)

cls = np.array(["none"] * n_cells, dtype=object)
cls_tf = np.array([""] * n_cells, dtype=object)
cls_dir = np.array([""] * n_cells, dtype=object)
umi1 = np.zeros(n_cells); umi2 = np.zeros(n_cells)
ok = (top1_v >= 2) & (top1_v > top2_v)
for i in np.where(ok)[0]:
    j = top1_j[i]
    cra, cri = act_cra[i, j], act_cri[i, j]
    if cra > 0 and cri > 0:
        d = "CRA" if cra >= cri else "CRI"
    elif cra > 0:
        d = "CRA"
    elif cri > 0:
        d = "CRI"
    else:  # UMIs only in guide columns not captured (incomplete TFs) -- skip
        continue
    cls[i] = f"{tf_names[j]}_{d}"
    cls_tf[i] = tf_names[j]; cls_dir[i] = d
    umi1[i] = top1_v[i]; umi2[i] = top2_v[i]
cls[(~ok) & (top1_v > 0)] = "mixed"
cls[(top1_v == 0) & (nt_total > 0)] = "NT"
cls[(top1_v == 0) & (nt_total == 0) & (wt_flag > 0)] = "WT"
log("class counts (dominance rule): " +
    str({k: v for k, v in pd.Series(cls).value_counts().items()
         if k in ("mixed", "NT", "WT")}))
# strict reference (one TF only)
n_strict = ((ACT > 0).sum(axis=1) == 1).sum()
log(f"strict one-TF-only cells: {n_strict} (reference; dominance keeps {int((~np.isin(cls, ['none','mixed','WT','NT'])).sum())})")
assigned = ~np.isin(cls, ["none", "mixed", "WT", "NT"])
log(f"assigned TF-direction cells: {assigned.sum()}, distinct groups: {len(set(cls[assigned]))}")

passage = np.array(["PERT"] * n_cells, dtype=object)  # perturbation arm (PD32 stage per paper)
passage[pd14] = "PD14"; passage[pd26] = "PD26"; passage[pd32] = "PD32"
log("passage counts: " + str(pd.Series(passage).value_counts().to_dict()))
log("SampleName counts: " + str(pd.Series(sn).value_counts().to_dict()))
wt_pass = pd.crosstab(pd.Series(sn, name="SampleName"), pd.Series(passage, name="passage"))
log("SampleName x passage:\n" + str(wt_pass))
agree = ((cra_agg > 0) == (act_cra.sum(1) > 0)).mean()
log(f"CRA aggregate vs sum-of-guides agreement: {agree:.4f}")
per_dir = pd.Series(cls[assigned]).value_counts()
log(f"per-TF-direction n>=30: {(per_dir >= 30).sum()} of {len(per_dir)}; "
    f"n range {per_dir.min()}-{per_dir.max()}")
log(f"per-TF n>=30 (both dirs summed): "
    f"{(pd.Series(cls_tf[assigned]).value_counts() >= 30).sum()}")

# ---------------- 3. group definitions ----------------
groups = {}
for g in sorted(set(cls)):
    if g in ("none", "mixed"):
        continue
    for p in (["PERT"] if g == "NT" else (["PD14", "PD26", "PD32"] if g == "WT" else ["PERT"])):
        idx = np.where((cls == g) & (passage == p))[0]
        if len(idx) >= (MIN_CELLS if g not in ("WT", "NT") else 1):
            groups[f"{g}_{p}"] = idx
log(f"groups kept: {len(groups)}")
sizes = {k: len(v) for k, v in groups.items()}
log("group size range: " + str((min(sizes.values()), max(sizes.values()))))
small = {k: v for k, v in sizes.items() if v < 40 and not k.startswith(("WT", "NT"))}
log(f"groups with 30<=n<40 (borderline): {len(small)}: {small if len(small) < 15 else list(small)[:10]}")

# ---------------- 4. per-cell table ----------------
pc = pd.DataFrame({"bc": bcs, "class": cls, "tf": cls_tf, "direction": cls_dir,
                   "passage": passage, "sample": sn,
                   "umi_top1": umi1, "umi_top2": umi2,
                   "nt_umis": nt_total, "wt_flag": wt_flag,
                   "n_counts": n_counts, "n_genes": n_genes_c})
pc.to_csv(os.path.join(RES, "percell_assigned.csv"), index=False)

# ---------------- 5. streaming pseudobulks + NetID subset ----------------
gid = np.full(n_cells, -1, dtype=np.int64)
for gi, name in enumerate(groups):
    gid[groups[name]] = gi
group_names = list(groups.keys())

netid_mask = ((passage == "PD32") & (cls == "WT")) | (cls == "NT")
sel = np.where(netid_mask)[0]
rng = np.random.default_rng(42)
if len(sel) > NETID_MAX_CELLS:
    sel = np.sort(rng.choice(sel, NETID_MAX_CELLS, replace=False))
log(f"NetID subset (PD32 WT + NT): {len(sel)} cells")
sel_set = set(sel.tolist())

order = np.argsort(gid, kind="stable")  # excluded (-1) first, then group 0..K-1
gid_sorted = gid[order]
R = np.zeros((n_genes, len(group_names)), dtype=np.float32)  # raw count sums
L = np.zeros((n_genes, len(group_names)), dtype=np.float32)  # log1p CP10K sums
scale = np.where(n_counts > 0, 1e4 / np.maximum(n_counts, 1), 0.0)
sub_blocks = []
with h5py.File(H5, "r") as h:
    Xd, Xi, Xp = h["X"]["data"], h["X"]["indices"], h["X"]["indptr"]
    for b0 in range(0, n_cells, BLOCK):
        b1 = min(b0 + BLOCK, n_cells)
        rows = order[b0:b1]
        indptr_loc = np.zeros(len(rows) + 1, dtype=np.int32)
        data_all, ind_all = [], []
        for k, r in enumerate(rows):
            s0, s1 = Xp[r], Xp[r + 1]
            data_all.append(Xd[s0:s1]); ind_all.append(Xi[s0:s1])
            indptr_loc[k + 1] = indptr_loc[k] + (s1 - s0)
        blk = sp.csr_matrix(
            (np.concatenate(data_all), np.concatenate(ind_all), indptr_loc),
            shape=(len(rows), n_genes))
        del data_all, ind_all
        sel_local = [k for k, r in enumerate(rows) if r in sel_set]
        if sel_local:
            sub_blocks.append(blk[sel_local])
        gi_here = gid_sorted[b0:b1]
        bnds = np.where(np.diff(gi_here) != 0)[0]
        seg_start = np.concatenate([[0], bnds + 1])
        seg_end = np.concatenate([bnds + 1, [len(rows)]])
        for s0, s1 in zip(seg_start, seg_end):
            g = gi_here[s0]
            if g < 0:
                continue
            seg = slice(s0, s1)
            R[:, g] += np.asarray(blk[seg].sum(axis=0)).ravel()
        # in-place log1p CP10K transform, then log-scale group sums
        rep = np.repeat(scale[rows].astype(np.float32),
                        (indptr_loc[1:] - indptr_loc[:-1]))
        blk.data = np.log1p(blk.data * rep)
        del rep
        for s0, s1 in zip(seg_start, seg_end):
            g = gi_here[s0]
            if g < 0:
                continue
            L[:, g] += np.asarray(blk[slice(s0, s1)].sum(axis=0)).ravel()
        del blk
        if (b0 // BLOCK) % 3 == 0:
            log(f"  block {b0}-{b1} done")
            gc.collect()

for gi, name in enumerate(groups):
    L[:, gi] /= len(groups[name])
dup = pd.Series(genes).duplicated(keep="first").values
log(f"duplicated gene symbols: {dup.sum()} (first occurrence kept for log pseudobulk)")
gc.collect()

# ---------------- 6. NetID subset h5ad (54a gene-filter convention) ----------------
S = sp.vstack(sub_blocks).tocsr()
del sub_blocks
gc.collect()
n = S.shape[0]
detect = np.asarray((S > 0).sum(axis=0)).ravel()
keep_g = detect >= max(3, int(0.03 * n))
S2, gnames = S[:, keep_g], genes[keep_g]
S2 = sp.csr_matrix(S2)
del S
gc.collect()
base = np.array([re.sub(r"-\d+$", "", g) for g in gnames])
_, first = np.unique(base, return_index=True); first = np.sort(first)
S2, gnames = S2[:, first], base[first]
cidx = [i for i, g in enumerate(gnames) if g in CYCLE]
cyc = np.asarray(S2[:, cidx].mean(axis=1)).ravel() if cidx else np.zeros(n)
root_i = int(np.argmin(cyc))
obs_names = bcs[sel]
Ob = pd.DataFrame(index=obs_names)
Ob["root"] = [j == root_i for j in range(n)]
Ob["celltype"] = cls[sel]
import anndata as ad
B = ad.AnnData(X=S2, obs=Ob, var=pd.DataFrame(index=gnames))
B.obs_names = obs_names
fn = os.path.join(DAT, "pd32_control_cells.h5ad")
B.write(fn)
del B, S2
gc.collect()
pd.DataFrame([dict(label="PD32_control", h5ad=fn, n_cells=n, n_meta=n,
                   root=obs_names[root_i], skip="ok")]).to_csv(
    os.path.join(DAT, "manifest_netid.csv"), index=False)
log(f"NetID subset saved: {fn} | {n} cells x {S2.shape[1] if False else gnames.size} genes | root={obs_names[root_i]}")

# ---------------- 7. chunked CSV writing (low-RAM safe) ----------------
def write_pb(mat, path, gene_names, names, dedup_mask, fmt="%.4f"):
    use = np.where(dedup_mask)[0]
    with open(path, "w") as f:
        f.write("gene," + ",".join(names) + "\n")
        for i in range(0, len(use), 2000):
            chunk = gene_names[use[i:i + 2000]]
            vals = mat[np.ix_(use[i:i + 2000], range(len(names)))]
            for r in range(vals.shape[0]):
                f.write(chunk[r] + "," + ",".join(fmt % v for v in vals[r]) + "\n")

write_pb(R, os.path.join(RES, "raw_pseudobulk.csv"), genes, group_names, ~dup, fmt="%.1f")
write_pb(L, os.path.join(RES, "log_pseudobulk.csv"), genes, group_names, ~dup, fmt="%.4f")
log("pseudobulks saved (chunked)")

with open(os.path.join(RES, "prep_diagnostics.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(log_lines))
log("PDX_PREP_DONE")
