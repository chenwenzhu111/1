# -*- coding: utf-8 -*-
"""生成 v4 母核清单 + 取代基分类清单 (make_lists_v4.py)"""
import sys, os, csv, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
import substituent_ids as SID
from rdkit import Chem
from rdkit.Chem import Descriptors

sys.stdout.reconfigure(encoding='utf-8', errors='replace')

BASE = RP.data_path('01_library', 'input')
OUT = RP.out_dir('01_library')

with open(os.path.join(BASE, 'parsed_cores_subs.json'), 'r', encoding='utf-8') as f:
    data = json.load(f)

# 母核
core_rows = []
for i, c in enumerate(data["cores"], 1):
    core_rows.append([f"C{c['frag']}", f"母核{i}", c["SMILES"], c["MW"]])
with open(os.path.join(OUT, "母核清单_v4.csv"), 'w', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f)
    w.writerow(["core", "说明", "SMILES", "MW"])
    w.writerows(core_rows)

# 取代基 + 分类 (复用 gen_magic_v4 的 classify)
import importlib.util
spec = importlib.util.spec_from_file_location("gv4", os.path.join(BASE, 'gen_magic_v4.py'))
g = importlib.util.module_from_spec(spec)
# 不执行主流程: 手动重新定义 classify
def classify(smi):
    m = Chem.MolFromSmiles(smi)
    ri = m.GetRingInfo()
    rings = ri.AtomRings()
    arom_rings = [r for r in rings if all(m.GetAtomWithIdx(i).GetIsAromatic() for i in r)]
    if not arom_rings:
        return "稠环类"
    hetero = False
    for r in arom_rings:
        for i in r:
            if m.GetAtomWithIdx(i).GetSymbol() in ('N', 'O', 'S'):
                hetero = True
    if hetero:
        return "杂环类"
    if len(arom_rings) >= 2:
        ring_idx = {}
        for r_i, r in enumerate(arom_rings):
            for i in r:
                ring_idx.setdefault(i, set()).add(r_i)
        biaryl = False
        for b in m.GetBonds():
            if b.GetBondType() != Chem.BondType.SINGLE:
                continue
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            if i in ring_idx and j in ring_idx and not (ring_idx[i] & ring_idx[j]):
                biaryl = True
        return "联苯类" if biaryl else "稠环类"
    return "单苯取代类"

# 取代基清单: 只列库中使用的 24 种 (S1-S24); cdxml 片段号另存一列以便追溯,
# 重复片段 (1632 与 74 为同一结构) 不进入清单
seen = set()
sub_rows = []
for s in data["subs"]:
    can = Chem.MolToSmiles(Chem.MolFromSmiles(s["SMILES"]))
    if can in seen:
        continue
    seen.add(can)
    sub_rows.append([SID.label(s["frag"]), s["SMILES"], classify(s["SMILES"]), s["MW"], s["frag"]])
sub_rows.sort(key=lambda r: int(r[0][1:]))
with open(os.path.join(OUT, "取代基清单_v4.csv"), 'w', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f)
    w.writerow(["sub", "SMILES", "类别", "MW", "cdxml_fragment"])
    w.writerows(sub_rows)

print("== 取代基 24 种 (类别) ==")
for r in sub_rows:
    print(f"  {r[0]:<6} {r[2]:<6} MW={r[3]:<8} cdxml={r[4]:<6} {r[1]}")
from collections import Counter
print("类别统计:", dict(Counter(r[2] for r in sub_rows)))
print("已保存: 母核清单_v4.csv / 取代基清单_v4.csv")
