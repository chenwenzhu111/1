# Orientation factor kappa^2, point-dipole coupling and transition-charge Coulomb coupling for the 12 cases.
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fchk_ao import read_fchk, overlap, mo_coeff

D = RP.slipscan_fchk_dir()
HART = 27.211386
_meta = json.load(open(RP.data_path('06_scan79', 'case_list_12.json'), encoding='utf-8'))
cases = [m['name'] for m in _meta]
meta = {m['name']: m for m in _meta}


def mono(name):
    d = read_fchk('%s/%s.fchk' % (D, name))
    S, ao = overlap(d)
    C, e = mo_coeff(d)
    n = int(d['Number of alpha electrons'])
    w = C[:, n - 1] * (S @ C[:, n])
    Z = d['Atomic numbers']; X = d['Current cartesian coordinates'].reshape(-1, 3)
    q = np.array([w[ao == a].sum() for a in range(len(Z))])
    return q, (q[:, None] * X).sum(0), X, Z


rows = []
for c in cases:
    qA, muA, XA, ZA = mono(c + '_A')
    qB, muB, XB, ZB = mono(c + '_B')
    s = 1.0 if muA @ muB >= 0 else -1.0
    muB = s * muB; qB = s * qB
    cA = XA[ZA > 1].mean(0); cB = XB[ZB > 1].mean(0)
    R = cB - cA; Rn = np.linalg.norm(R); Rh = R / Rn
    mA, mB = np.linalg.norm(muA), np.linalg.norm(muB)
    cosT = (muA @ muB) / mA / mB
    cosA = (muA @ Rh) / mA; cosB = (muB @ Rh) / mB
    k2 = (cosT - 3 * cosA * cosB) ** 2
    Jdd = k2 ** 0.5 * mA * mB / Rn ** 3 * HART * 1000          # magnitude, meV
    r = np.linalg.norm(XA[:, None] - XB[None], axis=-1)
    JC = float(qA @ (1 / r) @ qB) * HART * 1000
    rows.append(dict(name=c, delta=meta[c]['delta'], d=meta[c]['d'], distance_A=Rn * 0.529177,
                     kappa2=k2, Jdd_meV=Jdd, JC_meV=JC, dipole_magnitude_au=mA))
json.dump(rows, open(os.path.join(RP.out_dir('06_scan79'), 'kappa.json'), 'w'), indent=1)
print('%-13s %6s %5s %5s %6s %8s %8s %7s' % ('case', 'delta', 'd', 'R', 'kappa2', 'J_dd', 'J_C', 'J_C/J_dd'))
for r in rows:
    print('%-13s %6.1f %5.2f %5.2f %6.3f %8.1f %8.1f %7.1f' % (r['name'], r['delta'], r['d'], r['distance_A'], r['kappa2'], r['Jdd_meV'], r['JC_meV'], r['JC_meV'] / max(r['Jdd_meV'], 1e-9)))
