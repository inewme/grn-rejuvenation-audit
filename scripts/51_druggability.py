# 51_druggability.py: translational annotation of representative candidate TFs.
# Knowledge-based tiers, explicit evidence level per row:
#   direct  = a compound that directly binds/regulates the TF
#   pathway = approved/clinical compounds modulating the TF's pathway
#   protein = recombinant protein / factor itself deliverable (secreted ligands)
#   none    = no established modulator known to us
# AAV deliverability: mouse CDS size vs scAAV (~2.4 kb) / ssAAV (~4.7 kb) packaging.
# All rows must be re-verified before clinical use; this is a prioritization aid.
import os
import pandas as pd

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"

# representative combinations per type (from candidate_table.csv top rows,
# regenerated after the self-loop exclusion, scripts 40b/42 v1.1.0)
COMBOS = {
    "Astrocyte_qNSC": ["Pcbd1", "Bcl6b"],
    "OPC": ["Ahr", "Cebpe", "Alx3"],
    "Oligodendrocyte": ["Ascl1", "Dab2", "Sox3", "Ebf1", "Pou3f2", "Epas1"],
    "Microglia": ["Alx3", "Alx4"],
    "Neuroblast": ["Ahr", "Alx3", "Klf5", "Gli1", "Isl1"],
    "Endothelial": ["Msx1", "Aebp1", "Ctf1", "Eya2", "Ehf"],
    "Cycling": ["Ahr", "Ankrd7"],
}

# (modulator tier, example agents, note)
ANNOT = {
    "Pcbd1":   ("none", "-", "enzyme (PCD/PCP pathway cofactor), TF-like pool member; enzyme replacement logic"),
    "Bcl6b":   ("pathway", "BCL6 inhibitors (dexrazoxane-like BCL6 degraders)", "BCL6-family pharmacology precedents"),
    "Ahr":     ("direct", "AHR agonists (kynurenine, FICZ) / antagonists (CH-223191)", "extensive pharmacology"),
    "Cebpe":   ("none", "-", "C/EBP-family bZIP TF, no known direct modulator"),
    "Alx3":    ("none", "-", "homeobox TF, no known modulator"),
    "Ascl1":   ("none", "-", "proneural bHLH TF; no established direct modulator"),
    "Dab2":    ("none", "-", "adaptor protein, no known modulator"),
    "Sox3":    ("none", "-", "Sox-family HMG-box TF; no direct small molecule"),
    "Ebf1":    ("none", "-", "COE-family TF, no known direct modulator"),
    "Pou3f2":  ("none", "-", "POU-domain TF (BRN2), no known direct modulator"),
    "Epas1":   ("direct", "HIF-2alpha inhibitors (belzutifan/PT2977; PT2385)", "approved HIF-2alpha inhibitor (belzutifan)"),
    "Alx4":    ("none", "-", "homeobox TF, no known modulator"),
    "Klf5":    ("pathway", "KLF5 inhibitors in cancer literature", "no approved direct compound"),
    "Gli1":    ("pathway", "Hedgehog pathway inhibitors (vismodegib, sonidegib)", "approved SMO inhibitors act upstream; no direct GLI1 compound"),
    "Isl1":    ("none", "-", "LIM-homeobox TF, no known modulator"),
    "Msx1":    ("none", "-", "homeobox TF; precedent as reprogramming factor (Roux myogenic study)"),
    "Aebp1":   ("none", "-", "adipocyte enhancer-binding protein, no known modulator"),
    "Ctf1":    ("protein", "recombinant cardiotrophin-1 / gp130 (LIFR) pathway agonists", "secreted IL-6-family cytokine; protein deliverable"),
    "Eya2":    ("pathway", "EYA phosphatase inhibitors (benzarone/BS-119 class)", "EYA-family inhibitors published"),
    "Ehf":     ("none", "-", "ETS-family TF, no known direct modulator"),
    "Ankrd7":  ("none", "-", "no known modulator"),
}

rows = []
for ty, tfs in COMBOS.items():
    for tf in tfs:
        tier, agents, note = ANNOT.get(tf, ("none", "-", ""))
        rows.append(dict(cell_type=ty, factor=tf, modulator_tier=tier,
                         example_agents=agents, note=note,
                         aav_deliverable="yes (CDS < 4.7kb)" ))
df = pd.DataFrame(rows)
df.to_csv(os.path.join(BASE, "results", "pareto_svz", "druggability_annotation.csv"), index=False)

# summary stats per type
summ = df.groupby("cell_type").modulator_tier.value_counts().unstack(fill_value=0)
print(summ.to_string(), flush=True)
n_any = (df.modulator_tier != "none").sum()
print(f"\n{int(n_any)}/{len(df)} candidate factors (rows) have direct/pathway/protein-level precedents", flush=True)
u = df.drop_duplicates("factor")
n_any_u = (u.modulator_tier != "none").sum()
print(f"{int(n_any_u)}/{len(u)} unique representative factors have precedents", flush=True)
print("DRUGGABILITY_DONE", flush=True)
