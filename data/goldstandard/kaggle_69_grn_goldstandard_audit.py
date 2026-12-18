# -*- coding: utf-8 -*-
"""Kaggle notebook version of scripts/69_grn_goldstandard_audit.py.

Usage (if the local machine cannot finish the full-universe permutations):
1. Kaggle -> Create -> New Notebook -> File -> Import a Dataset:
   upload three files:  trrust_human.tsv,  edges_signed.csv,  module_tf_edges.csv
   (from data/goldstandard/ and results/netID_grn_pdx/PD32_control/ and
   results/sengstack_perturbseq/) as dataset "grn-goldstandard".
2. Paste this whole file into the notebook, set USE_KAGGLE_PATHS = True, Run All.
3. Download the printed summary; copy the AUROC/EPR numbers back into the
   manuscript workflow (they are byte-identical in logic and seed to the local
   script; numpy RNG seed 42 fixed).
"""
import itertools
import os

import numpy as np
import pandas as pd
from scipy.stats import binomtest

USE_KAGGLE_PATHS = True  # False -> local Windows paths
SEED = 42
N_PERM = 1000
N_PERM_FULL = 200

if USE_KAGGLE_PATHS:
    GS = "/kaggle/input/grn-goldstandard/trrust_human.tsv"
    GRN = "/kaggle/input/grn-goldstandard/edges_signed.csv"
    MOD = "/kaggle/input/grn-goldstandard/module_tf_edges.csv"
else:
    BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
    GS = os.path.join(BASE, "data", "goldstandard", "trrust_human.tsv")
    GRN = os.path.join(BASE, "results", "netID_grn_pdx", "PD32_control", "edges_signed.csv")
    MOD = os.path.join(BASE, "results", "sengstack_perturbseq", "module_tf_edges.csv")

rng = np.random.default_rng(SEED)
rows_out = []


def log(m):
    print(m, flush=True)


def auroc(scores, labels):
    scores = np.asarray(scores, float)
    labels = np.asarray(labels, bool)
    order = np.argsort(scores)
    ranks = np.empty(len(scores), float)
    i = 0
    s = scores[order]
    while i < len(order):
        j = i
        while j + 1 < len(order) and s[j + 1] == s[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2.0 + 1
        i = j + 1
    n_pos = labels.sum()
    return (ranks[labels].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * (len(labels) - n_pos))


def auprc(scores, labels):
    scores = np.asarray(scores, float)
    labels = np.asarray(labels, bool)
    order = np.argsort(-scores)
    lab = labels[order]
    tp = np.cumsum(lab)
    prec = tp / (np.arange(len(lab)) + 1)
    return float(prec[lab].sum() / max(lab.sum(), 1))


def evaluate(edge_df, score_col, gold_pairs, gold_signed, name, univ_func=None):
    if univ_func is None:
        srcs, dsts = edge_df.src.values, edge_df.dst.values
        wscores = edge_df[score_col].abs().values
        labels = np.array([(s, d) in gold_pairs for s, d in zip(srcs, dsts)])
        kind = "inferred-only"
        n_perm = N_PERM
    else:
        srcs, dsts, wscores, labels = univ_func(edge_df, score_col, gold_pairs)
        kind = "full-universe"
        n_perm = N_PERM_FULL
    if labels.sum() == 0 or (~labels).sum() == 0:
        log(f"  [{name}/{kind}] no gold pairs, skipped")
        return
    au = auroc(wscores, labels)
    ap = auprc(wscores, labels)
    ratio = ap / max(labels.mean(), 1e-12)
    rows_out.append(dict(eval_name=name, scope=kind, n_edges=len(labels),
                         n_gold=int(labels.sum()), auROC=round(au, 3),
                         AUPRC=round(ap, 4), EPR=round(ratio, 2)))
    log(f"  [{name}/{kind}] n={len(labels)}, gold={labels.sum()}, "
        f"AUROC={au:.3f}, AUPRC={ap:.4f}, EPR={ratio:.2f}")
    if kind == "inferred-only":
        order = np.argsort(-wscores)
        for K in [50, 100, 200, 500]:
            if K <= len(labels):
                log(f"  [{name}] gold in top {K}: {labels[order[:K]].sum()}")
    if kind == "inferred-only" and gold_signed:
        eff_map = gold_signed
        r = edge_df[[(s, d) in eff_map for s, d in zip(edge_df.src, edge_df.dst)]].copy()
        r["gs_effect"] = [eff_map[(s, d)] for s, d in zip(r.src, r.dst)]
        r = r[r[score_col] != 0]
        if len(r) >= 10:
            conc = int(((r[score_col] > 0) == (r.gs_effect > 0)).sum())
            p = binomtest(conc, len(r), 0.5).pvalue
            log(f"  [{name}] sign concordance: {conc}/{len(r)} = {conc/len(r):.3f}, "
                f"binomial p = {p:.2e}")
    perm_aus, perm_eprs = [], []
    w = np.array(wscores, copy=True)
    for _ in range(n_perm):
        rng.shuffle(w)
        perm_aus.append(auroc(w, labels))
        perm_eprs.append(auprc(w, labels) / max(labels.mean(), 1e-12))
    perm_aus = np.array(perm_aus)
    perm_eprs = np.array(perm_eprs)
    emp_p = (np.sum(perm_aus >= au - 1e-9) + 1) / (n_perm + 1)
    epr_p = (np.sum(perm_eprs >= ratio - 1e-9) + 1) / (n_perm + 1)
    log(f"  [{name}] perm AUROC mean={perm_aus.mean():.3f} "
        f"(p95={np.percentile(perm_aus, 95):.3f}), p={emp_p:.4f}; "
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


gs = pd.read_csv(GS, sep="\t", header=None, names=["src", "dst", "effect", "pmid"], dtype=str)
gs["effect"] = gs.effect.map({"Activation": 1, "Repression": -1}).fillna(0)
log(f"TRRUST: {len(gs)} edges, {gs.src.nunique()} TFs")

grn = pd.read_csv(GRN).rename(columns={"regulator": "src", "target": "dst"})
log(f"GRN ensemble: {len(grn)} edges, {grn.src.nunique()} regulators")
U = set(grn.src) | set(grn.dst)
g = gs[gs.src.isin(U) & gs.dst.isin(U)]
gold_pairs = set(zip(g.src, g.dst))
gold_signed = dict(zip(zip(g[g.effect != 0].src, g[g.effect != 0].dst),
                       g[g.effect != 0].effect))
log(f"gold pairs in GRN universe: {len(gold_pairs)} (signed {len(gold_signed)})")
evaluate(grn, "weight", gold_pairs, gold_signed, "GRN-ensemble")
evaluate(grn, "weight", gold_pairs, gold_signed, "GRN-ensemble", full_universe)

mod = pd.read_csv(MOD).rename(columns={"regulator": "src", "module_gene": "dst",
                                       "rho": "weight"})
log(f"module edges: {len(mod)}, {mod.src.nunique()} TFs x {mod.dst.nunique()} targets")
Um = set(mod.src) | set(mod.dst)
g2 = gs[gs.src.isin(Um) & gs.dst.isin(Um)]
gold_pairs_m = set(zip(g2.src, g2.dst))
gold_signed_m = dict(zip(zip(g2[g2.effect != 0].src, g2[g2.effect != 0].dst),
                         g2[g2.effect != 0].effect))
log(f"gold pairs in module universe: {len(gold_pairs_m)} (signed {len(gold_signed_m)})")
evaluate(mod, "weight", gold_pairs_m, gold_signed_m, "module-TF-gene")
evaluate(mod, "weight", gold_pairs_m, gold_signed_m, "module-TF-gene", full_universe)
print("\nDONE")
