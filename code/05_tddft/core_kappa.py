# -*- coding: utf-8 -*-
"""kappa^2 of the 79 slip-scan dimers from the nine N-methyl core bright-state dipoles.

Each dimer monomer (data/06_scan79/inputs/<name>_A.gjf, <name>_B.gjf) is matched to its core
by graph isomorphism on the element-labelled connectivity, Kabsch-aligned to the TD-DFT
optimised core (core_td.json), and the bright-state transition dipole is rotated into the
dimer frame.  The orientation factor uses the heavy-atom centroid of each monomer:
kappa^2 = (cos theta - 3 cos alpha cos beta)^2.
Output: output/06_scan79/kappa79.json and the updated kappa2 column of scan79_all.json.
"""
import os, sys, json
import numpy as np
import networkx as nx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'common'))
import repo_paths as RP

COV = {'H': 0.31, 'C': 0.76, 'N': 0.71, 'O': 0.66, 'F': 0.57, 'S': 1.05}
Z2EL = {1: 'H', 6: 'C', 7: 'N', 8: 'O', 9: 'F'}


def read_gjf(p):
    L = open(p).read().splitlines()
    k = L.index('0 1')
    el, xyz = [], []
    for l in L[k + 1:]:
        q = l.split()
        if len(q) < 4:
            break
        el.append(q[0]); xyz.append([float(q[1]), float(q[2]), float(q[3])])
    return el, np.array(xyz)


def graph(el, xyz):
    G = nx.Graph()
    for i, e in enumerate(el):
        G.add_node(i, el=e)
    D = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1)
    for i in range(len(el)):
        for j in range(i + 1, len(el)):
            if 0.1 < D[i, j] < 1.25 * (COV[el[i]] + COV[el[j]]):
                G.add_edge(i, j)
    return G


def match(core, mono):
    if len(core['el']) != len(mono['el']):
        return None
    gm = nx.algorithms.isomorphism.GraphMatcher(graph(core['el'], core['xyz']), graph(mono['el'], mono['xyz']),
                                                node_match=lambda a, b: a['el'] == b['el'])
    mm = gm.match()
    if mm is None:
        return None
    m = mm if isinstance(mm, dict) else next(mm, None)
    return None if m is None else np.array([m[i] for i in range(len(core['el']))])


def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def main():
    cores = json.load(open(os.path.join(RP.data_path('05_tddft_cores'), 'core_td.json'), encoding='utf-8'))
    C = {r['core']: dict(el=[Z2EL[z] for z in r['Z']], xyz=np.array(r['X']), mu=np.array(r['mu'])) for r in cores}
    rows = json.load(open(RP.data_path('06_scan79', 'scan79_all.json'), encoding='utf-8'))
    out = []
    for row in rows:
        core, name = row['core'], row['name']
        dip, cen = [], []
        for tag in ('A', 'B'):
            el, xyz = read_gjf(os.path.join(RP.data_path('06_scan79', 'inputs'), '%s_%s.gjf' % (name, tag)))
            order = match(C[core], {'el': el, 'xyz': xyz})
            if order is None:
                raise RuntimeError('no match ' + name)
            R, t = kabsch(C[core]['xyz'], xyz[order])
            dip.append(R @ C[core]['mu'])
            cen.append(xyz[np.array([e != 'H' for e in el])].mean(0))
        muA, muB = dip
        Rv = cen[1] - cen[0]; Rh = Rv / np.linalg.norm(Rv)
        cosT = float(muA @ muB / np.linalg.norm(muA) / np.linalg.norm(muB))
        cosA = float(muA @ Rh / np.linalg.norm(muA))
        cosB = float(muB @ Rh / np.linalg.norm(muB))
        k2 = (cosT - 3 * cosA * cosB) ** 2
        out.append(dict(name=name, core=core, cosine=cosT, cosA=cosA, cosB=cosB, kappa2=float(k2),
                        R_A=float(np.linalg.norm(Rv))))
        print('%-12s %-7s cosT=%+.2f cosA=%+.2f cosB=%+.2f k2=%.3f' % (name, core, cosT, cosA, cosB, k2))
        row['kappa2'] = float(k2)
    json.dump(out, open(os.path.join(RP.out_dir('06_scan79'), 'kappa79.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    json.dump(rows, open(os.path.join(RP.out_dir('06_scan79'), 'scan79_all.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('done', len(out))


if __name__ == '__main__':
    main()
