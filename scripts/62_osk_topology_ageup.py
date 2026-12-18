# 62_osk_topology_ageup.py: reviewer round-6 M5/S3.
# Re-runs the Section 2.5 OSK-topology vs measured in-vivo rejuvenation
# correlation under the NON-CIRCULAR (age-up-only) aging modules (script 60
# products), to verify the negative tracking result is not a circular-module
# artifact. Propagation machinery, GRN ensembles and anchor logic mirror
# scripts 42/60 exactly; only the aging module definition differs.
# Input : results/modules_svz_ageup/*, results/netID_grn_ensemble/<ty>_old_svz_PR,
#         results/pareto_svz/m1_osk_topology_table.csv (measured fractions)
# Output: results/pareto_svz_ageup/osk_topology_ageup.csv
import warnings
warnings.simplefilter("ignore")
import os, itertools
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
OUTM = os.path.join(BASE, "results", "modules_svz_ageup")
DAMP = 0.5
OSKM = ["Pou5f1", "Sox2", "Klf4", "Myc"]; OSK = OSKM[:3]
TYPES = ["Astrocyte_qNSC", "OPC", "Oligodendrocyte", "Microglia",
         "Neuroblast", "Endothelial", "Cycling"]

def load_graph(ty):
    g = pd.read_csv(os.path.join(BASE, "results", "netID_grn_ensemble",
                                 f"{ty}_old_svz_PR", "edges_signed.csv")).rename(columns={"weight": "w"})
    t = pd.read_csv(os.path.join(OUTM, f"{ty}_module_tf_edges.csv")).rename(columns={"rho": "w"})
    t = t[["module_gene", "regulator", "w"]].rename(columns={"module_gene": "target"})
    e = pd.concat([g[["target", "regulator", "w"]], t], ignore_index=True)
    e = e.groupby(["target", "regulator"], as_index=False)["w"].mean()
    gn = sorted(set(e["target"]) | set(e["regulator"]))
    gidx = {x: i for i, x in enumerate(gn)}
    W = sp.csr_matrix((e["w"].values, ([gidx[x] for x in e["target"]],
                                       [gidx[x] for x in e["regulator"]])), shape=(len(gn), len(gn)))
    cs = np.asarray(np.abs(W).sum(axis=0)).ravel(); cs[cs == 0] = 1.0
    W = W @ sp.diags(1.0 / cs)
    M = (W + DAMP * (W @ W) + DAMP ** 2 * (W @ W @ W)).tocsr()
    return gn, gidx, M

pool = pd.read_csv(os.path.join(OUTM, "candidate_pool.csv"))
m1 = pd.read_csv(os.path.join(BASE, "results", "pareto_svz", "m1_osk_topology_table.csv"))
measured = dict(zip(m1.cell_type, m1.measured_PR_rejuv_frac))
orig_osk = dict(zip(m1.cell_type, m1.osk_predicted_rej))

rows = []
for ty in TYPES:
    tfs = pool[pool.type == ty].regulator.tolist()
    mods = {k: set(v["gene"]) for k, v in
            pd.read_csv(os.path.join(OUTM, f"{ty}_modules.csv")).groupby("module")}
    gn, gidx, M = load_graph(ty)
    ag_idx = np.array([gidx[g] for g in mods.get("aging_driver", set()) if g in gidx])
    if len(ag_idx) < 5:
        print(f"[skip] {ty}: aging module too small"); continue
    avail = [t for t in OSKM if t in gidx]; osk_avail = [t for t in OSK if t in gidx]
    osk_missing = len(osk_avail) < 2
    all_tfs = list(dict.fromkeys(tfs + avail + ["Ezh2"]))
    rows_ = np.array([gidx[t] for t in all_tfs])
    infl = np.asarray(M[rows_].todense())
    rej_v = np.abs(infl[:, ag_idx]).sum(axis=1)
    pos = {x: i for i, x in enumerate(all_tfs)}
    base_set = (["Ezh2"] if "Ezh2" in gidx else avail) if osk_missing else osk_avail
    ok = [t for t in base_set if t in gidx]
    osk_rej = float(rej_v[[pos[t] for t in ok]].sum())
    # max over pool combinations (sizes 2-4), mirroring script 42/60
    pij = [pos[t] for t in tfs]
    combo_lists = [np.array(list(itertools.combinations(range(len(tfs)), k))) for k in (2, 3, 4)]
    rej = np.concatenate([rej_v[pij][cl].sum(axis=1) for cl in combo_lists])
    max_rej_raw = max(float(rej.max()), 1e-12)
    osk_frac = osk_rej / max_rej_raw
    note = "OSK" if (not osk_missing and len(osk_avail) >= 3) else ("OSKM" if not osk_missing else "EZH2")
    anchor_present = (not osk_missing) and note == "OSK"
    rows.append(dict(
        cell_type=ty, anchor_note=note, anchor_present=anchor_present,
        osk_frac_ageup=float(osk_frac),  # full precision (review round: rounding
        # to 3 decimals created spurious ties and biased the rank correlation)
        osk_frac_original=orig_osk.get(ty, np.nan),
        measured_PR_rejuv_frac=measured.get(ty, np.nan)))
df = pd.DataFrame(rows)
df.to_csv(os.path.join(BASE, "results", "pareto_svz_ageup", "osk_topology_ageup.csv"), index=False)
print(df.to_string(index=False))

sub = df[df.anchor_present].dropna(subset=["measured_PR_rejuv_frac"])
x = sub.osk_frac_ageup.values; y = sub.measured_PR_rejuv_frac.values.astype(float)
n = len(x)
r_obs, p_obs = spearmanr(x, y)
z = np.arctanh(np.clip(r_obs, -0.9999, 0.9999)); se = np.sqrt(max(n - 3, 1)) ** -1
ci = (float(np.tanh(z - 1.96 * se)), float(np.tanh(z + 1.96 * se)))
perms = list(itertools.permutations(range(n)))[:5000]
null_r = np.array([spearmanr(x, y[list(p)])[0] for p in perms])
p_exact = float(np.mean(np.abs(null_r) >= abs(r_obs) - 1e-12))
out = dict(n=n, rho_ageup=round(float(r_obs), 3), p_spearman=round(float(p_obs), 3),
           fisherz_ci95_low=round(ci[0], 2), fisherz_ci95_high=round(ci[1], 2),
           perm_null_p95_abs=round(float(np.quantile(np.abs(null_r), 0.95)), 3),
           p_exact_permutation_two_sided=round(p_exact, 3), n_permutations=len(perms))
pd.DataFrame([out]).to_csv(
    os.path.join(BASE, "results", "pareto_svz_ageup", "osk_topology_ageup_corr.csv"), index=False)
print("\n== ageup OSK-topology correlation ==")
print(out)
print("62_DONE")
