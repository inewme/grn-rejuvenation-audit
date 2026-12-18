# -*- coding: utf-8 -*-
"""69_grn_goldstandard_audit.py: gold-standard validation of the PD32-control
GRN (instrument-level positive-control attempt; route A of the audit plan).

Gold standard: TRRUST v2 human (GrnEedia; 9,395 curated TF->target edges with
Activation/Repression labels, literature-curated PMIDs). Downloaded from
https://www.grnpedia.org/trrust/data/trrust_rawdata.human.tsv (stored under
data/goldstandard/, not part of the pipeline inputs).

Evaluations (both edge families of the framework):
  1. GRN ensemble edges (results/netID_grn_pdx/PD32_control/edges_signed.csv,
     TF->TF signed weights, 5737 edges over 114 regulators):
     (a) AUROC / AUPRC / early-precision-ratio (EPR = AUPRC / prevalence,
         BEELINE convention) of |weight| ranking, gold pair = positive;
     (b) full pair-universe ranking (all |U|*(|U|-1) directed pairs, absent
         edges weight 0) - AUROC / EPR;
     (c) sign concordance of weight vs TRRUST effect on signed gold pairs
         (binomial) and permutation null of AUROC (1000 shuffles).
  2. Module TF->gene correlation edges (results/sengstack_perturbseq/
     module_tf_edges.csv): same metrics on its own universe.

Outputs: results/goldstandard_audit.csv (+ console summary).
"""
import itertools
import os

import numpy as np
import pandas as pd
from scipy.stats import binomtest

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
SEED = 42
N_PERM = 1000
N_PERM_FULL = 200  # full-universe AUROC is O(|U|^2) per draw; 200 suffices

rng = np.random.default_rng(SEED)
rows_out = []


def log(m):
    print(m, flush=True)


def auroc(scores, labels):
    scores = np.asarray(scores, float)
    labels = np.asarray(labels, bool)
    order = np.argsort(scores)
    ranks = np.empty(len(scores), float)
    # average ranks for ties
    i = 0
    s_sorted = scores[order]
    while i < len(order):
        j = i
        while j + 1 < len(order) and s_sorted[j + 1] == s_sorted[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2.0 + 1
        i = j + 1
    n_pos, n_neg = labels.sum(), (~labels).sum()
    return (ranks[labels].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)


def auprc(scores, labels):
    scores = np.asarray(scores, float)
    labels = np.asarray(labels, bool)
    order = np.argsort(-scores)
    lab = labels[order]
    tp = np.cumsum(lab)
    prec = tp / (np.arange(len(lab)) + 1)
    return float(prec[lab].sum() / max(lab.sum(), 1))


def epr(ap, labels):
    return ap / max(np.asarray(labels, bool).mean(), 1e-12)


def evaluate(edge_df, score_col, gold_pairs, gold_signed, name, univ_func=None):
    """edge_df: columns [src, dst, weight]; gold_pairs: set of (src,dst)."""
    if univ_func is None:
        srcs, dsts = edge_df.src.values, edge_df.dst.values
        wscores = edge_df[score_col].abs().values
        labels = np.array([(s, d) in gold_pairs for s, d in zip(srcs, dsts)])
        kind = "inferred-only"
    else:
        srcs, dsts, wscores, labels = univ_func(edge_df, score_col, gold_pairs)
        kind = "full-universe"
    if labels.sum() == 0 or (~labels).sum() == 0:
        log(f"  [{name}/{kind}] no gold pairs in scope, skipped")
        return
    au = auroc(wscores, labels)
    ap = auprc(wscores, labels)
    ratio = epr(ap, labels)
    rows_out.append(dict(eval_name=name, scope=kind, n_edges=len(labels),
                         n_gold=int(labels.sum()), auROC=round(au, 3),
                         AUPRC=round(ap, 4), EPR=round(ratio, 2)))
    log(f"  [{name}/{kind}] n={len(labels)}, gold={labels.sum()}, "
        f"AUROC={au:.3f}, AUPRC={ap:.4f}, EPR={ratio:.2f}")
    if kind == "inferred-only":
        order = np.argsort(-wscores)
        for K in [50, 100, 200, 500]:
            if K <= len(labels):
                rows_out.append(dict(eval_name=name, scope=f"top{K}",
                                     n_edges=K, n_gold=int(labels[order[:K]].sum())))
                log(f"  [{name}] gold in top {K}: {labels[order[:K]].sum()}")
    if kind == "inferred-only" and len(gold_signed):
        eff_map = gold_signed if isinstance(gold_signed, dict) else {}
        if eff_map:
            r = edge_df[[(s, d) in eff_map for s, d in zip(edge_df.src, edge_df.dst)]].copy()
            r["gs_effect"] = [eff_map[(s, d)] for s, d in zip(r.src, r.dst)]
            r = r[r[score_col] != 0]
            conc = ((r[score_col] > 0) == (r.gs_effect > 0)).sum()
            n = len(r)
            if n >= 10:
                p = binomtest(conc, n, 0.5).pvalue
                rows_out.append(dict(eval_name=name, scope="sign-concordance",
                                     n_edges=n, n_gold=conc,
                                     auROC=round(conc / n, 3), AUPRC=round(p, 6)))
                log(f"  [{name}] sign concordance: {conc}/{n} = {conc/n:.3f}, "
                    f"binomial p = {p:.2e}")
    # permutation null of AUROC and EPR (weights shuffled)
    perm_aus, perm_eprs = [], []
    w = np.array(wscores, copy=True)
    n_perm = N_PERM if kind == "inferred-only" else N_PERM_FULL
    for _ in range(n_perm):
        rng.shuffle(w)
        perm_aus.append(auroc(w, labels))
        perm_eprs.append(auprc(w, labels) / labels.mean())
    perm_aus = np.array(perm_aus)
    perm_eprs = np.array(perm_eprs)
    emp_p = (np.sum(perm_aus >= au - 1e-9) + 1) / (n_perm + 1)
    epr_p = (np.sum(perm_eprs >= ratio - 1e-9) + 1) / (n_perm + 1)
    rows_out.append(dict(eval_name=name, scope="perm-null",
                         n_edges=len(labels), n_gold=n_perm,
                         auROC=round(float(np.mean(perm_aus)), 3),
                         AUPRC=round(float(np.percentile(perm_aus, 95)), 3),
                         EPR=round(emp_p, 4)))
    rows_out.append(dict(eval_name=name, scope="perm-EPR",
                         n_edges=len(labels), n_gold=n_perm,
                         auROC=round(float(np.mean(perm_eprs)), 3),
                         AUPRC=round(float(np.percentile(perm_eprs, 95)), 3),
                         EPR=round(epr_p, 4)))
    log(f"  [{name}] perm null AUROC mean={perm_aus.mean():.3f} "
        f"(p95={np.percentile(perm_aus, 95):.3f}); empirical p={emp_p:.4f}; "
        f"perm EPR mean={perm_eprs.mean():.2f} (p95={np.percentile(perm_eprs, 95):.2f}), "
        f"EPR p={epr_p:.4f}")


def full_universe(edge_df, score_col, gold_pairs):
    nodes = sorted(set(edge_df.src) | set(edge_df.dst))
    n = len(nodes)
    w = np.zeros((n, n))
    idx = {g: i for i, g in enumerate(nodes)}
    for s, d, v in zip(edge_df.src, edge_df.dst, edge_df[score_col]):
        w[idx[s], idx[d]] = abs(v)
    ii, jj = np.where(~np.eye(n, dtype=bool))
    scores = w[ii, jj]
    labels = np.array([(nodes[a], nodes[b]) in gold_pairs for a, b in zip(ii, jj)])
    return np.array(nodes)[ii], np.array(nodes)[jj], scores, labels


# ---------- TRRUST ----------
gs = pd.read_csv(os.path.join(BASE, "data", "goldstandard", "trrust_human.tsv"),
                 sep="\t", header=None,
                 names=["src", "dst", "effect", "pmid"], dtype=str)
gs["effect"] = gs.effect.map({"Activation": 1, "Repression": -1}).fillna(0)
gs = gs[gs.src != gs.dst]  # TRRUST has no self-regulation entries, but guard
# the gold sets against degenerate pairs regardless
log(f"TRRUST: {len(gs)} edges, {gs.src.nunique()} TFs")

# ---------- 1. GRN ensemble ----------
grn = pd.read_csv(os.path.join(BASE, "results", "netID_grn_pdx", "PD32_control",
                               "edges_signed.csv"))
grn = grn.rename(columns={"regulator": "src", "target": "dst"})
n_sl_grn = int((grn.src == grn.dst).sum())
grn = grn[grn.src != grn.dst]  # self-loops are trivially recoverable and would
# inflate AUROC/EPR if present in the inferred ranking
log(f"GRN ensemble: {len(grn)} edges, {grn.src.nunique()} regulators "
    f"(self-loops removed: {n_sl_grn})")
log(f"GRN ensemble: {len(grn)} edges, {grn.src.nunique()} regulators")
U = set(grn.src) | set(grn.dst)
g_grn = gs[gs.src.isin(U) & gs.dst.isin(U)]
gold_pairs = set(zip(g_grn.src, g_grn.dst))
gold_signed = dict(zip(zip(g_grn[g_grn.effect != 0].src,
                           g_grn[g_grn.effect != 0].dst),
                       g_grn[g_grn.effect != 0].effect))
log(f"gold pairs inside GRN universe: {len(gold_pairs)} "
    f"(signed {len(gold_signed)}) over {len(U)} nodes")
evaluate(grn, "weight", gold_pairs, gold_signed, "GRN-ensemble")
evaluate(grn, "weight", gold_pairs, gold_signed, "GRN-ensemble",
         univ_func=full_universe)

# ---------- 2. module TF->gene correlation edges ----------
mod = pd.read_csv(os.path.join(BASE, "results", "sengstack_perturbseq",
                               "module_tf_edges.csv"))
log(f"module edges columns: {list(mod.columns)}")
# normalize column names
cmap = {c.lower(): c for c in mod.columns}
src_c = cmap.get("regulator") or cmap.get("tf") or cmap.get("source")
dst_c = (cmap.get("target") or cmap.get("gene") or cmap.get("target_gene")
         or cmap.get("module_gene"))
w_c = (cmap.get("weight") or cmap.get("rho") or cmap.get("corr")
       or cmap.get("pearson"))
mod = mod.rename(columns={src_c: "src", dst_c: "dst", w_c: "weight"})
n_sl_mod = int((mod.src == mod.dst).sum())
mod = mod[mod.src != mod.dst]  # exclude TF->itself rows (rho = 1 by
# construction when the module gene is itself a perturbed TF)
log(f"module edges: {len(mod)} (self-loops removed: {n_sl_mod}), universe "
    f"{mod.src.nunique()} TFs x {mod.dst.nunique()} targets")
Um = set(mod.src) | set(mod.dst)
g_mod = gs[gs.src.isin(Um) & gs.dst.isin(Um)]
gold_pairs_m = set(zip(g_mod.src, g_mod.dst))
gold_signed_m = dict(zip(zip(g_mod[g_mod.effect != 0].src,
                             g_mod[g_mod.effect != 0].dst),
                         g_mod[g_mod.effect != 0].effect))
log(f"gold pairs inside module universe: {len(gold_pairs_m)} "
    f"(signed {len(gold_signed_m)})")
evaluate(mod, "weight", gold_pairs_m, gold_signed_m, "module-TF-gene")
evaluate(mod, "weight", gold_pairs_m, gold_signed_m, "module-TF-gene",
         univ_func=full_universe)

out = pd.DataFrame(rows_out)
out_path = os.path.join(BASE, "results", "goldstandard_audit.csv")
out.to_csv(out_path, index=False)
log(f"\nwritten: {out_path}")
