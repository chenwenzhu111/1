# -*- coding: utf-8 -*-
"""walk_check with the partner search centred on the current image (t + G4) instead of the fixed block G4."""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import extend as E, walk_check as W


def partners(info, M, m, t, face):
    cm = info[m]['c'] + t @ M
    out = []
    for k in range(len(info)):
        S = t + W.G4
        dcs = info[k]['c'] + S @ M - cm
        h = dcs @ info[m]['n'] * face
        for q in np.where((h > 2.9) & (h < 4.1) & (np.linalg.norm(dcs, axis=1) < 16))[0]:
            tk = S[q]
            if k == m and not np.any(tk - t):
                continue
            rel = tk - t
            key = E.canon(m, k, rel)
            if key[0] == m and key[1] == k and tuple(key[2]) == tuple(int(x) for x in rel):
                mm = E.judge(info[m], info[k], dcs[q], rel, M)
            else:
                mm = E.judge(info[k], info[m], -dcs[q], -rel, M)
            if not mm['pi'] and not mm['magic']:
                continue
            fk = 1 if (-dcs[q]) @ info[k]['n'] > 0 else -1
            out.append((k, tk.copy(), mm, fk))
    return out


W.partners = partners

if __name__ == '__main__':
    R = {(r['core'], r['mol_idx'], r['rank']): r for r in RP.load_json('03_screening', 'full50.json')}
    for d in RP.load_json('03_screening', 'walk_vs_graph_disagree.json'):
        r = R[(d['core'], d['mol_idx'], d['rank'])]
        Wr = W.classify(E.cif_path(dict(rawcore=r['rawcore'], mol_idx=r['mol_idx'], sample=r['sample'])))
        print(d['core'], d['mol_idx'], d['rank'], [(w['kind'], w['f'][0], w['b'][0]) for w in Wr])
