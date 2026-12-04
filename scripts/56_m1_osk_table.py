# 56_m1_osk_table.py: Build the 7-lineage OSK-topology x measured-rejuvenation table
# requested by reviewer M1. Sources: predictions.csv statements (OSK reference values),
# svz_pasta_summary_valid.csv (measured rejuvenation_frac), seed_stability.csv.
import pandas as pd, re, os

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"
pred = pd.read_csv(os.path.join(BASE, "results", "pareto_svz", "predictions.csv"))
pasta = pd.read_csv(os.path.join(BASE, "results", "svz_pasta_summary_valid.csv")).set_index("cell_type")

# OSK predicted rejuvenation ("of max (OSK=X.XX)") per type
osk_vals, osk_anchor = {}, {}
for t, grp in pred.groupby("type"):
    st = grp.statement.iloc[0]
    m = re.search(r"\(OSK=([\d.]+)\)", st)
    if m:
        osk_vals[t] = float(m.group(1)); osk_anchor[t] = "present"
    else:
        osk_vals[t] = float("nan"); osk_anchor[t] = "absent_EZH2ref"

# top candidate capacity per type (max predicted rejuvenation among SELECTED
# representatives, i.e. candidates matching/beating the OSK(EZH2ref) baseline at
# strictly lower drift, prioritized by directional coupling) -- NOT the Pareto
# frontier maximum (which is 1.00 by construction in every type; see 59_p0_round2_checks.py)
cap = pred.groupby("type").rejuvenation_frac.max()

rows = []
for t in sorted(set(pred.type) | set(pasta.index)):
    m = pasta.rejuvenation_frac.get(t, float("nan"))
    rows.append(dict(
        cell_type=t,
        osk_anchor=osk_anchor.get(t, "n/a_in_vivo_only"),
        osk_predicted_rej=osk_vals.get(t, float("nan")),
        selected_max_capacity=round(float(cap.get(t, float("nan"))), 3),
        measured_PR_rejuv_frac=None if pd.isna(m) else round(float(m), 3),
    ))
df = pd.DataFrame(rows).sort_values("measured_PR_rejuv_frac", ascending=False)
out = os.path.join(BASE, "results", "pareto_svz", "m1_osk_topology_table.csv")
df.to_csv(out, index=False)
print(df.to_string(index=False))
print("\nSpearman OSK_pred vs measured (present-anchor types only):")
sub = df.dropna(subset=["osk_predicted_rej", "measured_PR_rejuv_frac"])
from scipy.stats import spearmanr
r, p = spearmanr(sub.osk_predicted_rej, sub.measured_PR_rejuv_frac)
print(f"  n={len(sub)} rho={r:.3f} p={p:.3f}")
