# -*- coding: utf-8 -*-
"""生成母核英文名/简称对照表 (name_cores_v4.py)"""
import sys, os, csv, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP

sys.stdout.reconfigure(encoding='utf-8', errors='replace')

BASE = RP.data_path('01_library', 'input')
OUT = RP.out_dir('01_library')

with open(os.path.join(BASE, 'parsed_cores_subs.json'), 'r', encoding='utf-8') as f:
    data = json.load(f)

# 命名方案: frag -> (简称, 英文名, 类型)
NAMES = {
    '8':    ('NDI',  "Naphthalene Diimide (N,N'-dimethyl-1,4,5,8-naphthalenetetracarboxylic diimide)", "common"),
    '629':  ('ADI',  "Anthracene Diimide (N,N'-dimethyl-anthracenetetracarboxylic diimide)", "less common in literature"),
    '981':  ('TDI',  "Terrylene Diimide (N,N'-dimethyl-terrylenetetracarboxylic diimide)", "common series"),
    '1091': ('TDI2', "Terrylene Diimide, isomer (N,N'-dimethyl, C30H14N2O4)", "proposed"),
    '3767': ('NDI2', "Naphthalene Diimide, isomer (N,N'-dimethyl, C16H10N2O4)", "proposed"),
    '3824': ('bNDI', "Benzannulated Naphthalene Diimide (N,N'-dimethyl)", "proposed"),
    '5585': ('bPDI', "Benzannulated Perylene Diimide (N,N'-dimethyl)", "proposed"),
    '5666': ('cTDI', "Core-extended Terrylene Diimide (N,N'-dimethyl)", "proposed"),
    '5780': ('5DI',  "Pentarylene-type Diimide (N,N'-dimethyl)", "proposed (literature series 5DI)"),
}

rows = []
for c in data["cores"]:
    abbr, ename, typ = NAMES[c["frag"]]
    rows.append([f"C{c['frag']}", abbr, ename, typ, c["SMILES"], c["MW"]])

with open(os.path.join(OUT, "core_name_map_v4.csv"), 'w', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f)
    w.writerow(["original_code", "short_name", "english_name", "naming_type", "SMILES", "MW"])
    w.writerows(rows)

for r in rows:
    print(f"  {r[0]:<6} -> {r[1]:<6} [{r[3]}]  {r[2]}")
print("\n已保存: core_name_map_v4.csv")
