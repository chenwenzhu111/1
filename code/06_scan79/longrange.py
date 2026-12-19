# Coulomb coupling between molecule 0 and its n-th neighbour in an ideal slip-stacked column built from monomer A
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
# and the displacement vector of each predicted dimer (transition charges of A, calibrated to its TD-DFT dipole).
import numpy as np, json, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fchk_ao import read_fchk, overlap, mo_coeff
import analyze_perf
R = analyze_perf.R
from analyze_perf import parse_states, tdm_of, HART, centroid_map
B2A = 0.529177
rows = list(csv.DictReader(open(RP.data_path('06_scan79', 'select_percore.csv'), encoding='utf-8-sig')))
out = []
for r in rows:
    tag = r['tag']
    dA = read_fchk('%s/%s_A.fchk' % (R, tag)); dB = read_fchk('%s/%s_B.fchk' % (R, tag))
    S, ao = overlap(dA); C, e = mo_coeff(dA); nocc = int(dA['Number of alpha electrons'])
    m = tdm_of(dA, 6); k = max(range(6), key=lambda i: m[i]['f'])
    st = parse_states('%s/%s_A.log' % (R, tag), C.shape[1], nocc)[k]
    T = C[:, :nocc] @ (st['X'] + st['Y']) @ C[:, nocc:].T
    M = 0.5 * (np.einsum('ij,ji->i', T, S) + np.einsum('ij,ji->i', S, T))
    Z = dA['Atomic numbers']; XA = dA['Current cartesian coordinates'].reshape(-1, 3)
    q = np.array([M[ao == a].sum() for a in range(len(Z))]); mu = m[k]['mu']
    mq = (q[:, None] * XA).sum(0); q = q * (mq @ mu) / (mq @ mq)
    ZB = dB['Atomic numbers']; XB = dB['Current cartesian coordinates'].reshape(-1, 3)
    disp = XB[ZB > 1].mean(0) - XA[Z > 1].mean(0)
    Jn, Jp = [], []
    for n in range(1, 9):
        sh = n * disp
        rr = np.linalg.norm(XA[:, None] - (XA + sh)[None], axis=-1)
        Jn.append(float(q @ (1 / rr) @ q) * HART * 1000)
        Rn = np.linalg.norm(sh); Rh = sh / Rn
        Jp.append(float(mu @ mu - 3 * (mu @ Rh) ** 2) / Rn ** 3 * HART * 1000)
    out.append({'core': r['core'], 'tag': tag, 'D': float(r['D']), 'delta': float(r['delta']), 'R1': float(np.linalg.norm(disp)) * B2A, 'Jn': Jn, 'Jp': Jp})
json.dump(out, open(os.path.join(RP.out_dir('06_scan79'), 'longrange.json'), 'w'), indent=1)
for c in ['PDI', 'C-6-DI', 'C-5-DI']:
    print(c)
    for o in sorted([o for o in out if o['core'] == c], key=lambda o: o['D']):
        lr = sum(o['Jn'][1:])
        print('  D=%6.2f  R1=%.2f  J1=%6.1f  J2=%6.1f  J3=%6.2f  J4=%6.2f | sum(n>=2)=%6.2f meV | pd: J1=%7.1f J2=%6.1f J3=%6.2f' % (
            o['D'], o['R1'], o['Jn'][0], o['Jn'][1], o['Jn'][2], o['Jn'][3], lr, o['Jp'][0], o['Jp'][1], o['Jp'][2]))
