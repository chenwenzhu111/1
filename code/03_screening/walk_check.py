# -*- coding: utf-8 -*-
"""Independent check of the infinite-column classification: explicit walk in real space.
Start from the magic dimer A-B. From B, leave through the face opposite to A and look in a large block of
lattice images (shifts -4..4) for the pi partner on that face (parallel core, 3.0-4.0 A above the face, hull
overlap >= 0.10). Step to it, record whether the link is magic, and continue until the walk reaches a lattice
image of B entered through the same face (one full period: the column repeats forever) or no partner is found.
Then walk backwards from A the same way. No quotient graph, no cycle search."""
import sys, os, json, collections, itertools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import extend as E
A = E.A
G4 = np.array(list(itertools.product(range(-4, 5), repeat=3)))


def partners(info, M, m, t, face):
    """pi partners of image (m, t) on its face (+1 / -1 along its normal). returns list of (k, t', metrics, face_k)"""
    cm = info[m]['c'] + t @ M
    out = []
    for k in range(len(info)):
        cks = info[k]['c'] + G4 @ M
        dcs = cks - cm
        h = dcs @ info[m]['n'] * face
        for q in np.where((h > 2.9) & (h < 4.1) & (np.linalg.norm(dcs, axis=1) < 16))[0]:
            tk = G4[q]
            if k == m and not np.any(tk - t):
                continue
            rel = tk - t
            key = E.canon(m, k, rel)
            if key[0] == m and key[1] == k and tuple(key[2]) == tuple(int(x) for x in rel):
                mm = E.judge(info[m], info[k], dcs[q], rel, M)      # same reference molecule as production
            else:
                mm = E.judge(info[k], info[m], -dcs[q], -rel, M)
            if not mm['pi'] and not mm['magic']:
                continue
            fk = 1 if (-dcs[q]) @ info[k]['n'] > 0 else -1
            out.append((k, tk.copy(), mm, fk))
    return out


def walk(info, M, m, t, entry, maxstep=12):
    """walk forward from image (m, t) entered through face `entry`; returns (status, links, branch)"""
    start = (m, entry)
    links, branch = [], 0
    cur, ct, ce = m, t.copy(), entry
    for _ in range(maxstep):
        P = partners(info, M, cur, ct, -ce)
        if not P:
            return 'end', links, branch
        if len(P) > 1:
            branch += 1
        k, tk, mm, fk = max(P, key=lambda x: (x[2]['magic'], x[2]['ovl']))
        links.append(mm['magic'])
        cur, ct, ce = k, tk, fk
        if (cur, ce) == start:
            return 'period', links, branch
    return 'open', links, branch


def classify(path):
    cell, M, mols, info, bad = E.molinfo(path)
    C = E.contacts(info, M)
    res = []
    for c in C:
        if not c['magic']:
            continue
        i, j, s, dc = c['i'], c['j'], c['s'], c['dc']
        fi = 1 if dc @ info[i]['n'] > 0 else -1
        fj = 1 if (-dc) @ info[j]['n'] > 0 else -1
        st_f, lf, bf = walk(info, M, j, s, fj)            # beyond B
        st_b, lb, bb = walk(info, M, i, np.zeros(3, int), fi)   # beyond A
        if st_f == 'end' or st_b == 'end':
            kind = 'finite'
        elif st_f == 'period' and st_b == 'period' and all(lf) and all(lb):
            kind = 'all_magic_cycle'
        else:
            kind = 'ordinary_contact_cycle'
        res.append(dict(kind=kind, f=(st_f, lf), b=(st_b, lb), branch=bf + bb))
    return res


if __name__ == '__main__':
    R = RP.load_json('03_screening', 'extend_all.json')
    hits = [r for r in R if r.get('pmas') == 1]
    if len(sys.argv) > 1:
        hits = hits[:int(sys.argv[1])]
    agree = collections.Counter(); conf = collections.Counter(); br = 0; dis = []
    for r in hits:
        W = classify(E.cif_path(r))
        best = 'all_magic_cycle' if any(w['kind'] == 'all_magic_cycle' for w in W) else \
            'ordinary_contact_cycle' if any(w['kind'] == 'ordinary_contact_cycle' for w in W) else 'finite'
        g = 'all_magic_cycle' if r['stack_class'] in ('self_loop', 'multi_molecule_cycle') else r['stack_class']
        conf[(g, best)] += 1
        br += any(w['branch'] for w in W)
        if g != best:
            dis.append(dict(core=r['core'], mol=r['mol_idx'], rank=r['rank'], sample=r['sample'], graph_class=g, walk_class=best))
    print('graph vs walk confusion:')
    for k, v in sorted(conf.items()):
        print('  graph %-9s walk %-9s %5d' % (k[0], k[1], v))
    n = sum(conf.values()); a = sum(v for k, v in conf.items() if k[0] == k[1])
    print('agreement %d / %d = %.2f%%, CIFs with a branching face: %d' % (a, n, 100 * a / n, br))
    json.dump(dis, open(os.path.join(RP.out_dir('03_screening'), 'walk_disagree.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=0)
