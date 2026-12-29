# COMPACK-like comparison: 15-molecule clusters, heavy atoms, graph-isomorphism atom mapping
import sys, os, numpy as np, networkx as nx
from networkx.algorithms import isomorphism as iso
from scipy.optimize import linear_sum_assignment
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '03_screening'))
import analyze_magic_universal as A
A.COV['I'] = 1.39

def heavy_mols(path):
    cell, cols, atoms = A.parse_cif(path)
    mols, M = A.build_molecules(cell, cols, atoms)
    out = []
    for m in mols:
        keep = [i for i, s in enumerate(m['sym']) if s != 'H']
        out.append((np.array([m['sym'][i] for i in keep]), m['xyz'][keep]))
    return out, M

def graph(sym, X):
    G = nx.Graph()
    for i, s in enumerate(sym): G.add_node(i, el=s)
    for i in range(len(sym)):
        for j in range(i + 1, len(sym)):
            if np.linalg.norm(X[i] - X[j]) < 1.2 * (A.COV.get(sym[i], 0.8) + A.COV.get(sym[j], 0.8)):
                G.add_edge(i, j)
    return G

def isos(Ge, Gp, cap=5000):
    gm = iso.GraphMatcher(Ge, Gp, node_match=lambda a, b: a['el'] == b['el'])
    out = []
    for mp in gm.isomorphisms_iter():
        out.append([mp[i] for i in range(len(mp))])  # exp index -> pred index
        if len(out) >= cap: break
    return np.array(out)

def cluster(mols, M, n=15):
    sizes = [len(s) for s, _ in mols]
    big = max(sizes)
    base = [k for k, s in enumerate(sizes) if s == big]
    c0 = mols[base[0]][1].mean(0)
    cand = []
    for k in base:
        X = mols[k][1]; c = X.mean(0)
        for a in range(-3, 4):
            for b in range(-3, 4):
                for g in range(-3, 4):
                    t = np.array([a, b, g]) @ M
                    cand.append((np.linalg.norm(c + t - c0), k, t))
    cand.sort(key=lambda x: x[0])
    return [mols[k][1] + t for _, k, t in cand[:n]], mols[base[0]][0]

def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    D = np.diag([1, 1, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, qc - pc @ R.T

def compare(exp_path, pred_path, n=15, want=False):
    em, EM = heavy_mols(exp_path); pm, PM = heavy_mols(pred_path)
    E, esym = cluster(em, EM, n); P, psym = cluster(pm, PM, n)
    if len(esym) != len(psym) or sorted(esym) != sorted(psym):
        return None
    Ge = graph(esym, E[0]); Gp = graph(psym, P[0])
    S = isos(Ge, Gp)
    if len(S) == 0:
        return None
    best = None
    Ec = np.array([x.mean(0) for x in E])
    for mirror in (1, -1):
        Pm = [x * np.array([mirror, 1, 1]) for x in P]
        inits = []
        for s in S:
            R, t = kabsch(Pm[0][s], E[0])
            if not any(np.abs(R - R0).max() < 0.15 for R0, _ in inits):
                inits.append((R, t))
        for R, t in inits:
            Pt = [x @ R.T + t for x in Pm]
            for _ in range(3):
                Pc = np.array([x.mean(0) for x in Pt])
                C = np.linalg.norm(Ec[:, None] - Pc[None], axis=-1)
                ri, ci = linear_sum_assignment(C)
                allE, allP, per = [], [], []
                for i, j in zip(ri, ci):
                    cands = Pt[j][S]                      # (niso, natom, 3)
                    r = np.sqrt(((cands - E[i][None]) ** 2).sum(-1).mean(-1))
                    k = int(r.argmin())
                    allE.append(E[i]); allP.append(Pt[j][S[k]]); per.append(r[k])
                R2, t2 = kabsch(np.vstack(allP), np.vstack(allE))
                Pt = [x @ R2.T + t2 for x in Pt]
            rms = float(np.sqrt(np.mean([((a - b) ** 2).sum(-1).mean() for a, b in zip(allE, allP)])))
            if best is None or rms < best[0]:
                best = (rms, mirror, np.array(per), allE, allP)
    rms, mirror, per, allE, allP = best
    out = {'rmsd15': rms, 'n_within_2A': int((per < 2.0).sum()), 'mirror_sign': mirror,
           'per_molecule_max_deviation_A': float(per.max()),
           'per_molecule_median_deviation_A': float(np.median(per))}
    if want:
        out['E'] = allE; out['P'] = allP; out['sym'] = esym; out['per'] = per
    return out
