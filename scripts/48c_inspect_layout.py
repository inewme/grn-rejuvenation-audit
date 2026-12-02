# 48c: dump h5 layout of obs columns for adipo_sokm + locate myo_msx1 file
import h5py
import numpy as np
from pathlib import Path

RAW = Path(r"D:\code\bioinformatics\yinguojiyintiaokongwangluo\data\raw")

print("== searching raw dir for myo/msx1 files:")
for p in RAW.rglob("*"):
    if p.is_file() and any(k in p.name.lower() for k in ("myo", "msx1")):
        print("  ", p, f"{p.stat().st_size/1e6:.0f} MB")

f = next(RAW.rglob("*adipo_sokm*.h5ad"))
print("\n== adipo_sokm layout:")
with h5py.File(f, "r") as h:
    obs = h["obs"]
    keys = list(obs.keys())
    print("obs keys:", keys[:30])
    for col in keys[:8]:
        g = obs[col]
        print(f"\n--- {col}: type={type(g).__name__}")
        if isinstance(g, h5py.Group):
            print("   subkeys:", list(g.keys()))
            for sk in list(g.keys())[:3]:
                sg = g[sk]
                if isinstance(sg, h5py.Dataset):
                    print(f"   {sk}: dtype={sg.dtype}, shape={sg.shape}, sample={sg[:3]}")
        else:
            print(f"   dtype={g.dtype}, shape={g.shape}, sample={g[:3]}")
