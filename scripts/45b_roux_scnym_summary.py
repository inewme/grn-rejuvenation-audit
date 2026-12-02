# 45b_roux_scnym_summary.py: recompute per-combo summary from per-cell CSVs
# (45 grabbed the 'scNym' label column instead of 'scNym_confidence'; no retraining needed)
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
OUT = os.path.join(BASE, "results", "roux_scnym")
DS = ["msc_screen", "adipo_screen"]

summ_all = []
for ds in DS:
    d = pd.read_csv(os.path.join(OUT, f"{ds}_scnym_per_cell.csv"))
    d["conf"] = pd.to_numeric(d["scNym_confidence"], errors="coerce")
    d = d.rename(columns={"combination_short": "combination"})
    ref = (d.age.astype(str) == "Young") & (d.combination.astype(str) == "NT")
    yq05, ymed = d.loc[ref, "conf"].quantile(0.05), d.loc[ref, "conf"].median()
    rows = []
    for (age, cb), g in d.groupby(["age", "combination"]):
        rows.append({"dataset": ds, "age": str(age), "combination": str(cb), "n": len(g),
                     "scnym_med": round(float(g["conf"].median()), 4),
                     "scnym_mean": round(float(g["conf"].mean()), 4),
                     "frac_below_young_q05": round(float((g["conf"] < yq05).mean()), 4)})
    s = pd.DataFrame(rows)
    s["scnym_drift"] = ((ymed - s["scnym_med"]) / ymed).round(4)
    s.to_csv(os.path.join(OUT, f"{ds}_scnym_summary.csv"), index=False)
    summ_all.append(s)
    aged = s[(s.age == "Aged") & (s.combination != "NT")]
    print(f"\n== {ds} (young q05={yq05:.3f}, med={ymed:.3f}) ==", flush=True)
    print(aged.sort_values("scnym_drift", ascending=False).to_string(index=False), flush=True)

print("\n==== end-to-end check ====", flush=True)
pv = pd.read_csv(os.path.join(BASE, "results", "roux_validation", "all_predictions.csv"))
comp = pd.read_csv(os.path.join(BASE, "results", "msc_identity_composition_local.csv"))
gt = pd.read_csv(os.path.join(BASE, "results", "roux_ground_truth.csv"))
for ds in DS:
    a = summ_all[DS.index(ds)]
    aa = a[(a.age == "Aged") & (a.combination != "NT")].set_index("combination")
    p = pv[pv.dataset == ds].set_index("combination")["drift_mag"]
    com = aa.index.intersection(p.index)
    rho, pp = spearmanr(aa.loc[com, "scnym_drift"], p[com])
    print(f"framework drift_mag vs scNym drift [{ds}]: rho={rho:.3f} p={pp:.3f} n={len(com)}", flush=True)
    f = aa.index.intersection(pv[pv.dataset == ds].set_index("combination")["rejuv_mag"].index) \
        if "rejuv_mag" in pv.columns else com
    g = gt[gt.dataset == ds].set_index("combination")
    for col in [c for c in ["identity_drift_aged", "pasta_shift"] if c in g.columns]:
        cm = aa.index.intersection(g.index.dropna())
        rho2, pp2 = spearmanr(aa.loc[cm, "scnym_drift"], g.loc[cm, col])
        print(f"  observed {col} vs scNym drift: rho={rho2:.3f} p={pp2:.3f} n={len(cm)}", flush=True)
    if ds == "msc_screen":
        for res in (0.6, 1.0):
            cc = comp[(comp.age == "Aged") & (comp.leiden_res == res)] \
                .set_index("combination")["composition_L2"]
            cm = aa.index.intersection(cc.index)
            rho3, pp3 = spearmanr(aa.loc[cm, "scnym_drift"], cc[cm])
            print(f"  composition_L2(res{res}) vs scNym drift: rho={rho3:.3f} p={pp3:.3f} n={len(cm)}", flush=True)
print("45B_DONE", flush=True)
