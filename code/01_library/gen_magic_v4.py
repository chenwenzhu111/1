# -*- coding: utf-8 -*-
"""
魔角分子库 v4 —— 9 cdxml 母核 x 24 种取代基, 24*24*9 = 5184 (gen-Magic-v4.py)

拼接规则 (用户新规则):
  1) 取代基的甲基 = 连接点, 拼接后甲基删除不保留
  2) 母核的甲基 = 位点, 拼接后保留为亚甲基 (N-CH2-)
  3) 产物 = 母核-CH2-[取代基主体], 取代基与母核之间仅一个亚甲基
取代基编号: S1-S24 (code/common/substituent_ids.py; cdxml 中的重复片段 1632 与 74 同一结构, 只保留后者)
组合: 每母核 24x24 = 576 (有序笛卡尔积, 含对称+非对称), 9 母核 = 5184; 按规范 SMILES 去重后每母核 300 个, 共 2700
字段: core, sub1, sub1_class, sub2, sub2_class, SMILES, MW, type
"""
import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
import substituent_ids as SID
import json
import csv
import os
from rdkit import Chem
from rdkit.Chem import Descriptors

sys.stdout.reconfigure(encoding='utf-8', errors='replace')

BASE = RP.data_path('01_library', 'input')
OUT_DIR = RP.out_dir('01_library')


# ---------- 1. 载入解析结果 ----------
with open(os.path.join(BASE, 'parsed_cores_subs.json'), 'r', encoding='utf-8') as f:
    data = json.load(f)
CORES = data["cores"]   # [{frag, SMILES, MW}]
SUBS = data["subs"]

# 取代基编号 S1-S24: cdxml 片段号 -> 编号; 重复片段 (1632 = 74) 丢弃, 枚举只使用 24 种
SEEN_SMI = set()
SUB_LABELS = {}
_unique = []
for _s in SUBS:
    _can = Chem.MolToSmiles(Chem.MolFromSmiles(_s["SMILES"]))
    if _can in SEEN_SMI:
        continue
    SEEN_SMI.add(_can)
    _unique.append(_s)
    SUB_LABELS[_s["frag"]] = SID.label(_s["frag"])
assert len(_unique) == 24 and len(set(SUB_LABELS.values())) == 24


# ---------- 2. 取代基分类 (稠环/联苯/杂环/单苯取代) ----------
def classify(smi):
    """对取代基分子分类 (含连接甲基, 分类只与骨架有关). 返回类别名。"""
    m = Chem.MolFromSmiles(smi)
    ri = m.GetRingInfo()
    rings = ri.AtomRings()
    arom_rings = [r for r in rings if all(m.GetAtomWithIdx(i).GetIsAromatic() for i in r)]
    if not arom_rings:
        # 无芳香环: 多环稠合或脂环 -> 稠环类
        return "稠环类"
    # 环内杂原子 (S/N/O 且非酰亚胺羰基? 直接看芳香环内原子)
    hetero = False
    for r in arom_rings:
        for i in r:
            a = m.GetAtomWithIdx(i)
            if a.GetSymbol() in ('N', 'O', 'S'):
                hetero = True
    if hetero:
        return "杂环类"
    if len(arom_rings) >= 2:
        # 两个及以上芳香环: 联苯类 (环间单键相连) vs 稠环类 (共享键)
        shared = set()
        for b in m.GetBonds():
            a1, a2 = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            if a1 in shared or a2 in shared:
                pass
        # 找环间单键: 两端分别在两个不同芳香环
        ring_idx = {}
        for r_i, r in enumerate(arom_rings):
            for i in r:
                ring_idx.setdefault(i, set()).add(r_i)
        biaryl = False
        for b in m.GetBonds():
            if b.GetBondType() != Chem.BondType.SINGLE:
                continue
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            if i in ring_idx and j in ring_idx:
                if not (ring_idx[i] & ring_idx[j]):  # 属于不同环且无共享
                    biaryl = True
        return "联苯类" if biaryl else "稠环类"
    return "单苯取代类"


# ---------- 3. 母核模板: N-CH3 甲基上挂 dummy ----------
_TEMPLATE_CACHE = {}
def core_template(smi):
    if smi in _TEMPLATE_CACHE:
        return Chem.RWMol(_TEMPLATE_CACHE[smi])
    m = Chem.RWMol(Chem.MolFromSmiles(smi))
    targets = [a.GetIdx() for a in m.GetAtoms()
               if a.GetAtomicNum() == 6 and a.GetDegree() == 1
               and a.GetNeighbors()[0].GetAtomicNum() == 7]
    if len(targets) != 2:
        raise ValueError(f"母核甲基位点 != 2 ({smi})")
    for t in targets:
        d = m.AddAtom(Chem.Atom(0))
        m.AddBond(t, d, Chem.BondType.SINGLE)
    tmpl = m.GetMol()
    _TEMPLATE_CACHE[smi] = tmpl
    return Chem.RWMol(tmpl)


# ---------- 4. 取代基连接甲基判定 ----------
def find_attach_point(m):
    """返回连接甲基原子 idx (度1 CH3, 排除甲氧基/异丙基内部甲基)。"""
    cands = []
    for a in m.GetAtoms():
        if a.GetAtomicNum() == 6 and a.GetDegree() == 1 and a.GetTotalNumHs() >= 3:
            n = a.GetNeighbors()[0]
            nsym = n.GetSymbol()
            if nsym in ('O', 'S'):
                continue  # 甲氧基/硫醚甲基
            if nsym == 'C':
                nC = n
                # 排除 iPr/tBu 的甲基: 邻居 C 连 >=2 个 CH3
                n_ch3 = sum(1 for nn in nC.GetNeighbors()
                            if nn.GetAtomicNum() == 6 and nn.GetDegree() == 1 and nn.GetTotalNumHs() >= 3)
                if n_ch3 >= 2:
                    continue
            cands.append(a.GetIdx())
    if len(cands) == 1:
        return cands[0]
    if len(cands) > 1:
        # 优先取邻居为芳香原子的
        for i in cands:
            if m.GetAtomWithIdx(i).GetNeighbors()[0].GetIsAromatic():
                return i
        return cands[0]
    return None


# ---------- 5. 拼接: 母核-CH2-[取代基主体] ----------
def attach_one(base_mol, sub_smi):
    sub = Chem.MolFromSmiles(sub_smi)
    if sub is None:
        return None
    sub0 = find_attach_point(sub)
    if sub0 is None:
        raise ValueError(f"取代基无连接甲基: {sub_smi}")
    sub_attach = sub.GetAtomWithIdx(sub0).GetNeighbors()[0].GetIdx()
    # 基座 = 已含上次拼接结果的分子
    mol = Chem.CombineMols(base_mol, sub)
    rw = Chem.RWMol(mol)
    didx = next(a.GetIdx() for a in rw.GetAtoms() if a.GetAtomicNum() == 0)
    core_atom = rw.GetAtomWithIdx(didx).GetNeighbors()[0].GetIdx()
    sub_first = mol.GetNumAtoms() - sub.GetNumAtoms()
    sub_methyl = sub_first + sub0
    sub_conn = sub_first + sub_attach
    rw.AddBond(core_atom, sub_conn, Chem.BondType.SINGLE)
    # 先删大索引: 取代基甲基, 再删 dummy
    rm = sorted([sub_methyl, didx], reverse=True)
    for x in rm:
        rw.RemoveAtom(x)
    return rw.GetMol()


def build_full(core_smi, s1, s2):
    base = core_template(core_smi)
    m1 = attach_one(base, s1)
    if m1 is None:
        return None
    m2 = attach_one(m1, s2)
    if m2 is None:
        return None
    return m2


# ---------- 6. 主流程 ----------
if __name__ == "__main__":
    core_list = [(f"C{c['frag']}", c["SMILES"]) for c in CORES]
    sub_list = []
    for s in _unique:
        smi = s["SMILES"]
        if smi.startswith("PARSE_FAIL"):
            raise SystemExit(f"取代基解析失败: {smi}")
        cls = classify(smi)
        lbl = SUB_LABELS[s["frag"]]
        sub_list.append((lbl, smi, cls))
        print(f"  {lbl:<8} {cls:<6} {smi}")

    print(f"\n母核 {len(core_list)} 个, 取代基 {len(sub_list)} 个")
    print(f"分类统计: " + str({c: sum(1 for _, _, c2 in sub_list if c2 == c) for c in
                                ['稠环类', '联苯类', '杂环类', '单苯取代类']}))

    all_rows = []
    fail = 0
    for ci, (core_name, core_smi) in enumerate(core_list):
        rows = []
        for s1_name, s1_smi, s1_cls in sub_list:
            for s2_name, s2_smi, s2_cls in sub_list:
                m = build_full(core_smi, s1_smi, s2_smi)
                if m is None:
                    fail += 1
                    print(f"  [FAIL] {core_name} + {s1_name}/{s2_name}")
                    continue
                try:
                    full = Chem.MolToSmiles(m)
                    Chem.SanitizeMol(Chem.MolFromSmiles(full))
                except Exception as e:
                    fail += 1
                    print(f"  [SAN] {core_name} + {s1_name}/{s2_name}: {e}")
                    continue
                rows.append({
                    'core': core_name,
                    'sub1': s1_name, 'sub1_class': s1_cls,
                    'sub2': s2_name, 'sub2_class': s2_cls,
                    'SMILES': full,
                    'MW': round(Descriptors.ExactMolWt(Chem.MolFromSmiles(full)), 3),
                    'type': 'symmetric' if s1_name == s2_name else 'asymmetric',
                })
        all_rows.extend(rows)
        print(f"{core_name}: {len(rows)} 个 (对称 {sum(1 for r in rows if r['type']=='symmetric')} / "
              f"非对称 {sum(1 for r in rows if r['type']=='asymmetric')})")

    print(f"\n总计: {len(all_rows)} (目标 5184)")
    if len(all_rows) != 5184 or fail:
        print(f"!! 失败 {fail} 条, 实际 {len(all_rows)} != 5184")

    out_path = os.path.join(OUT_DIR, "MagicAngle_v4_Top5184.csv")
    with open(out_path, 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=['core', 'sub1', 'sub1_class', 'sub2', 'sub2_class',
                                          'SMILES', 'MW', 'type'])
        w.writeheader()
        w.writerows(all_rows)
    print(f"已保存: {out_path}")

    print("\n示例:")
    for r in all_rows[:8]:
        print(f"  {r['core']} {r['sub1']}({r['sub1_class']}) + {r['sub2']}({r['sub2_class']}) "
              f"{r['type']} MW={r['MW']}")
        print(f"     {r['SMILES']}")
