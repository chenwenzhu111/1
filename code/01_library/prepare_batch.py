# -*- coding: utf-8 -*-
"""生成批量输入: 每母核 smiles.txt + 2700 分子索引表 (prepare_batch.py)"""
import os
import sys, os, csv
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
import substituent_ids as SID

sys.stdout.reconfigure(encoding='utf-8', errors='replace')

SRC = os.path.join(RP.OUT, '01_library', 'split_by_core_v4_dedup')
OUT = RP.out_dir('01_library', 'magic-batch-input')

# 母核简称 -> 文件名 (与重命名后一致)
CORES = ['NDI', 'ADI', 'TDI', 'TDI2', 'NDI2', 'bNDI', 'bPDI', 'cTDI', '5DI']
# final core names used in the archive (data/01_library/index_2700.csv and data/02_csp_uma)
LABEL = {'5DI': 'DCDI', 'ADI': 'ADI', 'NDI': 'β-NDI', 'NDI2': 'NDI', 'TDI': 'C-6-DI',
         'TDI2': 'C-5-DI', 'bNDI': 'TETDI', 'bPDI': 'PDI', 'cTDI': 'TDI'}

index_rows = []
total = 0
# the deduplicated per-core files are named by the original core code (C8, C629, ...); the mapping
# code -> short name is in data/01_library/母核英文名对照_v4.csv
CLS_ORDER = {'稠环类': 0, '联苯类': 1, '杂环类': 2, '单苯取代类': 3}
NAME = {}
with open(RP.data_path('01_library', '母核英文名对照_v4.csv'), 'r', encoding='utf-8-sig', newline='') as f:
    for r in csv.DictReader(f):
        NAME[r['简称']] = r['原编号']

for core in CORES:
    csv_path = os.path.join(SRC, f"MagicAngle_v4_{NAME.get(core, core)}_dedup.csv")
    if not os.path.exists(csv_path):
        csv_path = os.path.join(SRC, f"MagicAngle_v4_{core}_dedup.csv")
    if not os.path.exists(csv_path):
        csv_path = os.path.join(SRC, f"MagicAngle_v4_{core}.csv")
    if not os.path.exists(csv_path):
        print(f"!! 缺失: {csv_path}")
        continue
    with open(csv_path, 'r', encoding='utf-8-sig', newline='') as f:
        rows = list(csv.DictReader(f))
    # molecule index 0001-0300 (and every file named by mol_idx) keeps the order in which the
    # labels were the cdxml fragment ids ("S<frag>" compared as strings); see substituent_ids.py
    rows.sort(key=lambda r: (CLS_ORDER[r['sub1_class']], CLS_ORDER[r['sub2_class']],
                             SID.mol_idx_key(r['sub1']), SID.mol_idx_key(r['sub2'])))
    core_dir = os.path.join(OUT, core)
    os.makedirs(core_dir, exist_ok=True)
    with open(os.path.join(core_dir, 'smiles.txt'), 'w', newline='', encoding='utf-8') as f:
        for i, r in enumerate(rows, 1):
            idx = f"{i:04d}"
            smi = r['SMILES'].strip()
            f.write(f"{idx}\t{smi}\n")
            index_rows.append([LABEL[core], idx, r['sub1'], r['sub1_class'], r['sub2'], r['sub2_class'], smi, r['MW']])
    total += len(rows)
    print(f"{core}: {len(rows)} 行 -> {core_dir}\\smiles.txt")

with open(os.path.join(OUT, 'index_2700.csv'), 'w', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f)
    w.writerow(['core', 'idx', 'sub1', 'sub1_class', 'sub2', 'sub2_class', 'SMILES', 'MW'])
    w.writerows(index_rows)
print(f"\n总计 {total} 分子 -> {OUT}")
