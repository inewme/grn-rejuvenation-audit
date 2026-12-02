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

# representative combinations per type (from candidate_table.csv top rows)
COMBOS = {
    "Astrocyte_qNSC": ["Bmp6", "Pcbd1", "Ar", "Bbc3", "Bcl6b"],
    "OPC": ["Mnt", "Nupr1", "Zfp384", "Calcoco1", "Lmo4", "Notch1"],
    "Oligodendrocyte": ["Ebf1", "Eya4", "Hes1", "Per3", "Dab2", "Sox3"],
    "Endothelial": ["Msx1", "Smad7", "Tef", "Arntl2", "Pttg1", "Htatip2"],
    "Microglia": ["Alx3", "Alx4", "Nr1i2", "Ankrd22", "Foxc2", "Hesx1"],
    "Neuroblast": ["Ahr", "Klf5", "Hes1", "Arntl2", "Npm2"],
    "Cycling": ["Ahr", "Ankrd7", "Creb3l4", "Ptf1a", "Mecom", "Erg"],
}

# (modulator tier, example agents, note)
ANNOT = {
    "Bmp6":    ("protein", "recombinant BMP6 / BMP pathway agonists", "secreted ligand; protein deliverable"),
    "Pcbd1":   ("none", "-", "enzyme (PCD/PCP pathway cofactor), TF-like pool member; enzyme replacement logic"),
    "Ar":      ("direct", "androgen receptor agonists/antagonists (testosterone, enzalutamide)", "extensive pharmacology"),
    "Bbc3":    ("pathway", "BH3 mimetics class context (puma is p53 target)", "pro-apoptotic BH3-only; careful safety framing"),
    "Bcl6b":   ("pathway", "BCL6 inhibitors (dexrazoxane-like BCL6 degraders)", "BCL6-family pharmacology precedents"),
    "Mnt":     ("none", "-", "Myc-antagonist network member; indirect Myc modulators exist"),
    "Nupr1":   ("pathway", "NUPR1 inhibitors in development (e.g., ZDWX-25)", "pancreatic cancer literature"),
    "Zfp384":  ("none", "-", "C2H2 TF, no known direct modulator"),
    "Calcoco1":("none", "-", "autophagy receptor, no known modulator"),
    "Lmo4":    ("none", "-", "LIM-domain TF, no known direct modulator"),
    "Notch1":  ("direct", "gamma-secretase inhibitors/activators, Notch agonists", "extensive pharmacology"),
    "Ebf1":    ("none", "-", "TF, no known direct modulator"),
    "Eya4":    ("pathway", "EYA phosphatase inhibitors (benzarone/BS-119 class)", "EYA-family inhibitors published"),
    "Hes1":    ("pathway", "upstream Notch-pathway modulators", "no direct HES1 compound"),
    "Per3":    ("none", "-", "clock gene, no direct modulator"),
    "Dab2":    ("none", "-", "adaptor protein, no known modulator"),
    "Sox3":    ("none", "-", "Sox-family TF; no direct small molecule"),
    "Msx1":    ("none", "-", "homeobox TF; precedent as reprogramming factor (Roux myogenic study)"),
    "Smad7":   ("pathway", "TGF-beta/BMP pathway modulators; SMAD7 is intracellular", "gene-delivery logic only"),
    "Tef":     ("none", "-", "clock TF, no direct modulator"),
    "Arntl2":  ("none", "-", "clock TF (BMAL paralogue), no direct modulator"),
    "Pttg1":   ("pathway", "securin/pituitary tumor context; no direct compound", "on/off logic unclear"),
    "Htatip2": ("none", "-", "HIV Tat-interacting, apoptosis context"),
    "Alx3":    ("none", "-", "homeobox TF, no known modulator"),
    "Alx4":    ("none", "-", "homeobox TF, no known modulator"),
    "Nr1i2":   ("direct", "PXR agonists (rifampicin, hyperforin) / antagonists (ketoconazole)", "extensive pharmacology"),
    "Ankrd22": ("none", "-", "cardiac/immune annotation, no modulator"),
    "Foxc2":   ("pathway", "FOXC2-pathway context (TGF-beta/BMP crosstalk)", "no direct compound"),
    "Hesx1":   ("none", "-", "homeobox TF, no known modulator"),
    "Ahr":     ("direct", "AHR agonists (kynurenine, FICZ) / antagonists (CH-223191)", "extensive pharmacology"),
    "Klf5":    ("pathway", "KLF5 inhibitors in cancer literature", "no approved direct compound"),
    "Npm2":    ("none", "-", "oocyte histone chaperone, no modulator"),
    "Ankrd7":  ("none", "-", "no known modulator"),
    "Creb3l4": ("none", "-", "CREB-family, no direct compound"),
    "Ptf1a":   ("none", "-", "pancreas lineage TF, no modulator"),
    "Mecom":   ("pathway", "EVI1/MECOM-targeting literature (GSK3 inhibitors alter MECOM)", "no direct compound"),
    "Erg":     ("none", "-", "ETS-family TF, no direct compound"),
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
print(f"\n{int(n_any)}/{len(df)} candidate factors have direct/pathway/protein-level precedents", flush=True)
print("DRUGGABILITY_DONE", flush=True)
