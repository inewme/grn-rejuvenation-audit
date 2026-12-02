# 53_myo_inspect.py: condition structure of the small myo_msx1 dataset
import h5py
import numpy as np
from pathlib import Path

f = next(Path(r"D:\code\bioinformatics\yinguojiyintiaokongwangluo\data\raw").rglob("*myo_msx1*.h5ad"))
with h5py.File(f, "r") as h:
    og = h["obs"]
    cats_all = og["__categories"]

    def col(name):
        g = og[name]
        codes = g[:].astype(int)
        cats = [x.decode() if isinstance(x, bytes) else x for x in cats_all[name][:]]
        return [cats[c] for c in codes]

    age = col("age")
    tr = col("sample_treatment")
    smp = col("sample")
    st = col("state") if "state" in og else None
    from collections import Counter
    print("age:", dict(Counter(age)))
    print("sample_treatment:", dict(Counter(tr)))
    print("sample:", dict(Counter(smp)))
    if st:
        print("state:", dict(Counter(st)))
    combo = Counter(zip(age, tr))
    print("age x treatment:", dict(combo))
    combo2 = Counter(zip(age, tr, smp))
    for k, v in sorted(combo2.items()):
        print("  ", k, v)
    # var index name
    vg = h["var"]
    print("var attrs:", dict(vg.attrs))
