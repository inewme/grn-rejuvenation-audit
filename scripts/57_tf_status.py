# 57_tf_status.py: functional-class annotation of candidate_table.csv factors.
# Reviewer M4: "candidate pools of TFs" is imprecise — the NetID mouse-tfs.csv
# reference list is broad and includes non-DNA-binding regulators (Bmp6 ligand,
# Bbc3 BH3-only, Smad7, Pcbd1 enzyme ...). All 38 representative factors ARE in the
# reference list (verified), so the honest annotation is a knowledge-based
# functional class per factor; combinations are described as TF-and-regulator.
import os
import pandas as pd

BASE = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo"

FUNC = {
    # DNA-binding transcription factors
    "Ahr": "dna_binding_tf", "Alx3": "dna_binding_tf", "Alx4": "dna_binding_tf",
    "Ar": "dna_binding_tf", "Arntl2": "dna_binding_tf", "Bcl6b": "dna_binding_tf",
    "Creb3l4": "dna_binding_tf", "Ebf1": "dna_binding_tf", "Erg": "dna_binding_tf",
    "Foxc2": "dna_binding_tf", "Hes1": "dna_binding_tf", "Hesx1": "dna_binding_tf",
    "Klf5": "dna_binding_tf", "Mecom": "dna_binding_tf", "Mnt": "dna_binding_tf",
    "Msx1": "dna_binding_tf", "Nr1i2": "dna_binding_tf", "Ptf1a": "dna_binding_tf",
    "Sox3": "dna_binding_tf", "Tef": "dna_binding_tf", "Zfp384": "dna_binding_tf",
    "Ascl1": "dna_binding_tf", "Gli1": "dna_binding_tf", "Isl1": "dna_binding_tf",
    "Pou3f2": "dna_binding_tf", "Epas1": "dna_binding_tf",
    # transcriptional cofactors / non-DNA-binding regulators
    "Lmo4": "tf_cofactor", "Eya4": "tf_cofactor", "Nupr1": "tf_cofactor",
    "Eya2": "tf_cofactor",
    # signaling ligands / receptors / intracellular transducers
    "Bmp6": "signaling_ligand_receptor", "Notch1": "signaling_ligand_receptor",
    "Smad7": "signaling_ligand_receptor", "Dab2": "signaling_ligand_receptor",
    "Ctf1": "signaling_ligand_receptor", "Aebp1": "signaling_ligand_receptor",
    # cell-cycle / apoptosis regulators
    "Bbc3": "cell_cycle_apoptosis", "Htatip2": "cell_cycle_apoptosis",
    "Pttg1": "cell_cycle_apoptosis",
    # chromatin / chaperone / enzyme / autophagy
    "Npm2": "chromatin_or_chaperone", "Pcbd1": "enzyme",
    "Calcoco1": "autophagy_receptor", "Per3": "clock_protein",
    "Cebpe": "dna_binding_tf", "Ehf": "dna_binding_tf",
    # post-frontier-fix representative factors (v1.1.1 rerun)
    "Sox10": "dna_binding_tf", "Sox21": "dna_binding_tf", "Rfx4": "dna_binding_tf",
    "Maf": "dna_binding_tf", "Hlf": "dna_binding_tf", "Myt1": "dna_binding_tf",
    "Egr4": "dna_binding_tf",
    # poorly characterized
    "Ankrd22": "poorly_characterized", "Ankrd7": "poorly_characterized",
    "Pdcd11": "poorly_characterized",
}

ct_path = os.path.join(BASE, "results", "pareto_svz", "candidate_table.csv")
ct = pd.read_csv(ct_path)
allf = sorted(set(f.strip() for x in ct.factors for f in str(x).split(",")))
missing = [f for f in allf if f not in FUNC]
assert not missing, f"unannotated factors: {missing}"

ct["functional_classes"] = ct.factors.apply(
    lambda x: ",".join(sorted(set(FUNC[f.strip()] for f in str(x).split(",")))))
ct["n_dna_binding_tf"] = ct.factors.apply(
    lambda x: sum(1 for f in str(x).split(",") if FUNC[f.strip()] == "dna_binding_tf"))
ct.to_csv(ct_path, index=False)

from collections import Counter
cnt = Counter(FUNC[f] for f in allf)
for k, v in cnt.most_common():
    print(f"{k}: {v}")
db = cnt["dna_binding_tf"]
print(f"\n{db}/{len(allf)} representative factors are DNA-binding TFs "
      f"({100*db/len(allf):.0f}%); combinations mix TFs and regulatory proteins", flush=True)
print("TF_STATUS_DONE", flush=True)
