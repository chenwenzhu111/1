# -*- coding: utf-8 -*-
"""v4 去重: 每母核一个 CSV, 按取代基类别分组排序 (dedup_v4.py)"""
import os
import sys, os, csv
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
import substituent_ids as SID
from collections import Counter

sys.stdout.reconfigure(encoding='utf-8', errors='replace')

SRC = RP.data_path('01_library', 'MagicAngle_v4_Top5184.csv')
OUT = RP.out_dir('01_library', 'split_by_core_v4_dedup')
os.makedirs(OUT, exist_ok=True)

CLS_ORDER = {'稠环类': 0, '联苯类': 1, '杂环类': 2, '单苯取代类': 3}

with open(SRC, 'r', encoding='utf-8-sig', newline='') as f:
    rows = list(csv.DictReader(f))

total = 0
for core in sorted(set(r['core'] for r in rows)):
    sub = [r for r in rows if r['core'] == core]
    # canonical SMILES 去重 (保留首次出现)
    seen = set()
    dedup = []
    for r in sub:
        if r['SMILES'] not in seen:
            seen.add(r['SMILES'])
            dedup.append(r)
    # 按类别分组排序: sub1_class, sub2_class, sub1, sub2; 同类别内按编号的数值顺序 (S1 < S2 < ... < S24)
    dedup.sort(key=lambda r: (CLS_ORDER[r['sub1_class']], CLS_ORDER[r['sub2_class']],
                              int(r['sub1'][1:]), int(r['sub2'][1:])))
    path = os.path.join(OUT, f"MagicAngle_v4_{core}_dedup.csv")
    with open(path, 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(dedup)
    cls = Counter(r['sub1_class'] for r in dedup)
    total += len(dedup)
    print(f"{core}: 去重后 {len(dedup)} 条 (原 576) | sub1类别分布 {dict(cls)}")

print(f"\n去重后总计: {total} (应为 2700)")
print(f"输出目录: {OUT}")
