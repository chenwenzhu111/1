# -*- coding: utf-8 -*-
"""cdxml 解析 v4: RWMol + AROMATIC 键, Element 原子序数/缺省 C (parse_v4.py)"""
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
import json
import xml.etree.ElementTree as ET
from rdkit import Chem
from rdkit.Chem import Descriptors

sys.stdout.reconfigure(encoding='utf-8', errors='replace')


def parse_cdxml(path):
    tree = ET.parse(path)
    root = tree.getroot()
    out = []
    for frag in root.iter('fragment'):
        fid = frag.get('id', '?')
        atoms = []  # (cdx_id, atomic_num)
        for n in frag.iter('n'):
            nid = n.get('id')
            if nid is None:
                continue
            el = n.get('Element')
            an = int(el) if el and el.isdigit() else 6
            if an == 1:
                continue
            atoms.append((nid, an))
        bonds = []  # (cdx_a, cdx_b, rdkit_bondtype)
        for b in frag.iter('b'):
            b1, b2 = b.get('B'), b.get('E')
            if b1 is None or b2 is None:
                continue
            o = b.get('Order')
            if o in ('1.5', '2.5'):
                bt = Chem.BondType.AROMATIC
            elif o == '3':
                bt = Chem.BondType.TRIPLE
            elif o == '2':
                bt = Chem.BondType.DOUBLE
            else:
                bt = Chem.BondType.SINGLE
            bonds.append((b1, b2, bt))
        if len(atoms) < 2:
            continue
        idx = {cid: i for i, (cid, _) in enumerate(atoms)}
        m = Chem.RWMol()
        for _, an in atoms:
            m.AddAtom(Chem.Atom(an))
        for a, c, bt in bonds:
            m.AddBond(idx[a], idx[c], bt)
        try:
            mol = m.GetMol()
            Chem.SanitizeMol(mol)
            smi = Chem.MolToSmiles(mol)
            out.append({"frag": fid, "SMILES": smi, "n_atoms": mol.GetNumAtoms(),
                        "MW": round(Descriptors.ExactMolWt(mol), 3)})
        except Exception as e:
            out.append({"frag": fid, "SMILES": f"PARSE_FAIL: {e}",
                        "n_atoms": len(atoms), "MW": None})
    return out


if __name__ == "__main__":
    base = RP.data_path('01_library', 'input')
    cores = parse_cdxml(os.path.join(base, 'core_templates.cdxml'))
    subs = parse_cdxml(os.path.join(base, 'substituents.cdxml'))
    print("===== core templates (9) =====")
    for c in cores:
        print(f"  frag={c['frag']:<6} MW={c['MW']:<9} {c['SMILES']}")
    print("===== substituent fragments (25) =====")
    for s in subs:
        print(f"  frag={s['frag']:<6} MW={s['MW']:<9} {s['SMILES']}")
    with open(os.path.join(base, 'parsed_cores_subs.json'), 'w', encoding='utf-8') as f:
        json.dump({"cores": cores, "subs": subs}, f, ensure_ascii=False, indent=1)
    print(f"\ncores {len(cores)}, substituents {len(subs)} -> parsed_cores_subs.json")
