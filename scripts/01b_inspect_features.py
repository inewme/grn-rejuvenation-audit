# -*- coding: utf-8 -*-
"""检查 features 文件：是否含 MULTI-seq 条码和转基因序列"""
import gzip
import re

for s in ["GSM7022371_3-1", "GSM7022368_2-1"]:
    path = rf"D:\code\bioinformatics\yinguojiyintiaokongwangluo\data\raw\GSE224438\{s}_features.tsv.gz"
    lines = gzip.open(path, "rt").read().splitlines()
    print(s, "n_features =", len(lines))
    print("  first3:", lines[:3])
    print("  last5:", lines[-5:])
    pat = re.compile(r"MULTI|CMO|Hash|hash|oligo|transgene|rtTA|rtta|OSKM|EGFP|GFP|tetO|Klf4|Pou5f1|Sox2|Myc\b", re.I)
    hits = [l for l in lines if pat.search(l)]
    print("  special hits (%d):" % len(hits))
    for h in hits[:15]:
        print("   ", h)
