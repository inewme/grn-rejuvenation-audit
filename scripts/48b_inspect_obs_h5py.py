# 48b_inspect_obs_h5py.py: read only /obs (and shape) via h5py, no big arrays
import h5py
import numpy as np
from pathlib import Path

RAW = Path(r"D:\code\bioinformatics\yinguojiyintiaokongwangluo\data\raw")

def show(name):
    hits = list(RAW.rglob(f"*{name}*.h5ad"))
    if not hits:
        print(f"== {name}: NOT FOUND"); return
    f = hits[0]
    print(f"== {name}: {f}")
    with h5py.File(f, "r") as h:
        X = h["X"]
        shape = X.attrs.get("shape", None)
        if shape is None and isinstance(X, h5py.Dataset):
            shape = X.shape
        print("X shape:", shape, "storage:", type(X).__name__)
        obs = h["obs"]
        def col_values(g):
            dt = g["data"].dtype
            if dt.names and "codes" in dt.names and "categories" in dt.names:
                codes = g["data"]["codes"][:]
                cats = [x.decode() if isinstance(x, bytes) else x
                        for x in g["categories"]["data"][:]]
                return [cats[c] for c in codes]
            vals = g["data"][:]
            return [x.decode() if isinstance(x, bytes) else x for x in vals]
        for col in obs.keys():
            try:
                vals = col_values(obs[col])
                if len(vals) <= 40:
                    uq, ct = np.unique(vals, return_counts=True)
                    print(f"  {col} ({len(uq)}):", dict(zip([str(u) for u in uq], ct.tolist())))
                else:
                    print(f"  {col}: {len(set(map(str, vals)))} unique")
            except Exception as e:
                print(f"  {col}: err {e}")
    print()

for n in ["adipo_sokm", "myo_msx1"]:
    show(n)
