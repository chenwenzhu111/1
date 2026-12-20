# -*- coding: utf-8 -*-
"""核查 unique 构成"""
import os
import sys, csv
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
from collections import Counter

sys.stdout.reconfigure(encoding='utf-8', errors='replace')
SRC = RP.data_path('01_library', 'MagicAngle_v4_Top5184.csv')
with open(SRC, 'r', encoding='utf-8-sig', newline='') as f:
    rows = list(csv.DictReader(f))

for core in sorted(set(r['core'] for r in rows)):
    sub = [r for r in rows if r['core'] == core]
    sym = [r for r in sub if r['type'] == 'symmetric']
    asym = [r for r in sub if r['type'] == 'asymmetric']
    print(f"{core}: 总{len(sub)} (sym{len(sym)}/asym{len(asym)}) | "
          f"unique总{len({r['SMILES'] for r in sub})} "
          f"unique sym {len({r['SMILES'] for r in sym})} "
          f"unique asym {len({r['SMILES'] for r in asym})}")

# 跨母核重复?
smis = Counter(r['SMILES'] for r in rows)
multi = {s: c for s, c in smis.items() if c > 1}
print(f"\n跨行重复 SMILES: {len(multi)} 个, 共额外重复 {sum(c-1 for c in multi.values())} 行")
