# -*- coding: utf-8 -*-
"""S5: bright-state transition dipoles of the nine N-methyl cores (parent cores, R = H).

Reads <name>_td.fchk and <name>_td.log of the nine Gaussian TD-DFT jobs (B3LYP/6-31G(d),
NStates=20), selects the lowest state with f >= 0.1, and writes core_td.json with the
bright-state index, energy, oscillator strength, angle to the N-N axis and the transition
dipole vector.  The fchk files are a release asset (05_tddft_cores_fchk.tar.gz).
"""
import os, sys, re, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'common'))
sys.path.insert(0, os.path.join(HERE, '..', '06_scan79'))
import repo_paths as RP
from fchk_ao import read_fchk

FMIN = 0.1
CORES = ['C-6-DI', 'C-5-DI', 'PDI', 'TDI', 'DCDI', 'ADI', 'β-NDI', 'NDI', 'TETDI']
FILE = {'β-NDI': 'beta-NDI'}
COV = {'H': 0.31, 'C': 0.76, 'N': 0.71, 'O': 0.66, 'F': 0.57, 'S': 1.05}


def fchk_dir():
    return RP.core_td_fchk_dir()


def nn_pair(Z, X):
    D = np.linalg.norm(X[:, None] - X[None], axis=-1)
    R = np.array([COV.get(z, 0.8) for z in Z])
    B = (D < 1.25 * (R[:, None] + R[None])) & (D > 0.1)
    Ns = []
    for i in np.where(Z == 7)[0]:
        carb = [j for j in np.where(B[i])[0] if Z[j] == 6 and
                any(Z[k] == 8 and B[k].sum() == 1 for k in np.where(B[j])[0])]
        if len(carb) == 2:
            Ns.append(i)
    if len(Ns) != 2:
        Ns = list(np.where(Z == 7)[0])[:2]
    return Ns


def analyze(name, slot):
    stem = os.path.join(fchk_dir(), name)
    if not (os.path.exists(stem + '_td.fchk') and os.path.exists(stem + '_td.log')):
        return None
    log = open(stem + '_td.log', encoding='utf-8', errors='ignore').read()
    if 'Normal termination' not in log:
        return None
    st = re.findall(r' Excited State\s+(\d+):\s+Singlet-\S+\s+([\d.]+) eV\s+([\d.]+) nm\s+f=([\d.]+)', log)
    st = [(int(a), float(b), float(c), float(e)) for a, b, c, e in st]
    k = next((s for s in st if s[3] >= FMIN), max(st, key=lambda s: s[3]))
    d = read_fchk(stem + '_td.fchk')
    Z = d['Atomic numbers'].astype(int)
    X = d['Current cartesian coordinates'].reshape(-1, 3) * 0.529177
    mu = d['ETran state values'].reshape(-1, 16)[k[0] - 1, 1:4].astype(float)
    i, j = nn_pair(Z, X)
    nn = X[j] - X[i]; nn_d = float(np.linalg.norm(nn)); nn = nn / nn_d
    H = X[Z > 1]
    _, _, vt = np.linalg.svd(H - H.mean(0))
    nv = vt[2]
    ul = nn - (nn @ nv) * nv; ul /= np.linalg.norm(ul)
    us = np.cross(nv, ul)
    m = mu / np.linalg.norm(mu)
    ang3 = float(np.degrees(np.arccos(min(1.0, abs(m @ nn)))))
    inpl = float(np.hypot(m @ ul, m @ us))
    sgn = 1 if (m @ ul) >= 0 else -1
    signed = float(np.degrees(np.arctan2(sgn * (m @ us), sgn * (m @ ul))))
    # principal-axis length of the core (long axis of the heavy atoms), diagnostic only
    w = np.sort(np.linalg.eigvalsh((H - H.mean(0)).T @ (H - H.mean(0))))[::-1]
    return dict(core=slot, state=k[0], energy_eV=k[1], f=k[3], mu=mu.tolist(),
                mu_norm=float(np.linalg.norm(mu)), ang_NN=ang3, signed_inplane=signed,
                inplane_frac=inpl, NN_A=nn_d, Z=Z.tolist(), X=X.tolist())


if __name__ == '__main__':
    out = []
    for c in CORES:
        r = analyze(FILE.get(c, c), c)
        if r:
            out.append(r)
            print('%-7s S%2d  %5.3f eV  f=%.4f  ang=%5.2f  signed=%+5.2f  inplane=%.3f  NN=%.2f' % (
                c, r['state'], r['energy_eV'], r['f'], r['ang_NN'], r['signed_inplane'], r['inplane_frac'], r['NN_A']))
    json.dump(out, open(os.path.join(RP.out_dir('05_tddft'), 'core_td.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('done', len(out), 'cores')
