# -*- coding: utf-8 -*-
"""验证 + 按母核拆分 v4 + 母核/取代基清单 (verify_split_v4.py)"""
import os
import sys, os, csv
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
from collections import Counter

sys.stdout.reconfigure(encoding='utf-8', errors='replace')

SRC = RP.data_path('01_library', 'MagicAngle_v4_Top5184.csv')
OUT = RP.out_dir('01_library', 'split_by_core_v4')
os.makedirs(OUT, exist_ok=True)

with open(SRC, 'r', encoding='utf-8-sig', newline='') as f:
    rows = list(csv.DictReader(f))

print(f"总行数: {len(rows)}")
print(f"各母核: {dict(Counter(r['core'] for r in rows))}")
print(f"类型: {dict(Counter(r['type'] for r in rows))}")
print(f"unique SMILES: {len({r['SMILES'] for r in rows})}")
mws = [float(r['MW']) for r in rows]
print(f"MW 范围: {min(mws):.1f} ~ {max(mws):.1f}")
print(f"取代基类别组合: {dict(Counter(r['sub1_class'] + '-' + r['sub2_class'] for r in rows))}")

# 按母核拆分
fieldnames = list(rows[0].keys())
for core in sorted(set(r['core'] for r in rows)):
    sub = [r for r in rows if r['core'] == core]
    with open(os.path.join(OUT, f"MagicAngle_v4_{core}.csv"), 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(sub)
    print(f"  -> MagicAngle_v4_{core}.csv ({len(sub)})")
print(f"拆分目录: {OUT}")
