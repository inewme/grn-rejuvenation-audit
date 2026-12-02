# 48_inspect_sokm_msx1.py: inspect obs structure of the three unused Roux datasets
import sys
import anndata as ad
import pandas as pd
from pathlib import Path

RAW = Path(r"D:\code\bioinformatics\yinguojiyintiaokongwangluo\data\raw")

for name in ["msc_sokm", "adipo_sokm", "myo_msx1"]:
    hits = list(RAW.rglob(f"*{name}*.h5ad")) + list(RAW.rglob(f"*{name}*.h5ad.gz"))
    if not hits:
        print(f"== {name}: NOT FOUND"); continue
    f = hits[0]
    print(f"== {name}: {f} ({f.stat().st_size/1e9:.1f} GB)")
    a = ad.read_h5ad(f, backed="r")
    print("shape:", a.shape)
    for col in a.obs.columns:
        try:
            vals = a.obs[col]
            nuniq = vals.nunique()
            if nuniq <= 30:
                vc = vals.value_counts()
                print(f"  {col} ({nuniq}):", dict(vc) if nuniq <= 15 else f"{nuniq} unique")
            else:
                print(f"  {col}: {nuniq} unique")
        except Exception as e:
            print(f"  {col}: err {e}")
    print()
