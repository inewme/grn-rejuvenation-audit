# -*- coding: utf-8 -*-
"""Ad-hoc audit check (companion to check_svz_selfloop_impact.py): impact of the
exact rho=1 TF->itself self-loops in the SVZ TF->module edge tables on the
actual deliverables — candidate-pool member scores and the representative
candidate combos of pareto_svz/candidate_table.csv (42 recipe; additive combo
score, rejuvenation_frac normalized by the max 4-factor sum). Console-only."""
import os

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
DAMP = 0.5

pool = pd.read_csv(os.path.join(BASE, "results", "modules_svz", "candidate_pool.csv"))
table = pd.read_csv(os.path.join(BASE, "results", "pareto_svz", "candidate_table.csv"))

print(f"{'type':16s} {'rho_pool':>9s} {'dfrac_mean':>10s} {'fracdiff_rej':>13s} {'rep_order':>9s}")
for tname in table.type.unique():
    f = os.path.join(BASE, "results", "modules_svz", f"{tname}_module_tf_edges.csv")
    t = pd.read_csv(f)
    grn = pd.read_csv(os.path.join(BASE, "results", "netID_grn_ensemble",
                                   f"{tname}_old_svz_PR", "edges_signed.csv"))
    mods = pd.read_csv(os.path.join(BASE, "results", "modules_svz", f"{tname}_modules.csv"))
    ag = [x for x in mods[mods.module == "aging_driver"].gene]
    idn = [x for x in mods[mods.module == "identity"].gene]
    scores = {}
    for label, drop_sl in (("with_SL", False), ("no_SL", True)):
        e = pd.concat([grn[["target", "regulator", "weight"]].rename(columns={"weight": "w"}),
                       t.rename(columns={"regulator": "regulator", "module_gene": "target",
                                         "rho": "w"})[["target", "regulator", "w"]]],
                      ignore_index=True)
        e = e.groupby(["target", "regulator"], as_index=False)["w"].mean()
        if drop_sl:
            e = e[e.target != e.regulator]
        genes = sorted(set(e["target"]) | set(e["regulator"]))
        gidx = {x: i for i, x in enumerate(genes)}
        W = sp.csr_matrix((e["w"].values,
                           ([gidx[x] for x in e["target"]], [gidx[x] for x in e["regulator"]])),
                          shape=(len(genes), len(genes)))
        cs = np.asarray(np.abs(W).sum(axis=0)).ravel(); cs[cs == 0] = 1.0
        W = W @ sp.diags(1.0 / cs)
        M = (W + DAMP * (W @ W) + DAMP ** 2 * (W @ W @ W)).tocsr()
        s = pd.DataFrame(index=genes)
        rows_ag = [gidx[x] for x in ag if x in gidx]
        rows_id = [gidx[x] for x in idn if x in gidx]
        s["rej"] = np.abs(np.asarray(M[rows_ag].todense())).sum(axis=0)
        s["drift"] = np.abs(np.asarray(M[rows_id].todense())).sum(axis=0)
        scores[label] = s
    a, b = scores["with_SL"], scores["no_SL"]
    pl = pool[pool.type == tname].regulator.tolist()
    common = [x for x in pl if x in a.index and x in b.index]
    rho_pool = spearmanr(a.loc[common, "rej"], b.loc[common, "rej"]).statistic
    dfrac = (a.loc[common, "rej"] / b.loc[common, "rej"].clip(lower=1e-12) - 1)
    # representative combos: additive scores + max-4 normalization per variant
    reps = table[table.type == tname]
    fr, fr2, ord_a, ord_b = [], [], [], []
    for variant, col in (("rej", "rejuvenation_frac"), ("drift", "drift_frac")):
        def get_raw(s):
            vals = []
            for c in reps.factors:
                vals.append(sum(s.loc[x, variant] if x in s.index else 0.0
                                for x in c.split(", ")))
            return np.array(vals)
        raw_a = get_raw(a)
        raw_b = get_raw(b)
        # enumerated max 4-factor combo = top-4 pool members (additive)
        pcommon = [x for x in pl if x in a.index and x in b.index]
        max_a = a.loc[pcommon, variant].nlargest(4).sum()
        max_b = b.loc[pcommon, variant].nlargest(4).sum()
        if variant == "rej":
            fr = raw_a / max_a; fr2 = raw_b / max_b
            ord_a = np.argsort(-raw_a); ord_b = np.argsort(-raw_b)
    same_order = (ord_a == ord_b).all()
    print(f"{tname:16s} {rho_pool:9.4f} {dfrac.abs().mean():10.3f} "
          f"{np.abs(fr - fr2).max():13.4f} {str(same_order):>9s}")
