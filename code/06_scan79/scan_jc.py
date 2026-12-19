# Rigid-slip scan of the Coulomb coupling from monomer transition charges (Mulliken, calibrated to the TD-DFT transition dipole).
# B = copy of A shifted by X along the N-N long axis, Y along the short axis, d along the plane normal.
import sys, os, numpy as np, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
from fchk_ao import read_fchk, overlap, mo_coeff
import analyze_perf
analyze_perf.R = RP.slipscan_fchk_dir()
R = analyze_perf.R
from analyze_perf import parse_states, tdm_of, HART
B2A = 0.529177

def tcharges(tag):
    d = read_fchk('%s/%s_A.fchk' % (R, tag)); S, ao_atom = overlap(d); C, e = mo_coeff(d)
    nocc = int(d['Number of alpha electrons'])
    m = tdm_of(d, 6); k = max(range(len(m)), key=lambda i: m[i]['f'])
    st = parse_states('%s/%s_A.log' % (R, tag), C.shape[1], nocc)[k]
    T = st['X'] + st['Y']
    cHL = T[nocc - 1, 0]; wHL = cHL ** 2 / (T ** 2).sum()
    Tao = C[:, :nocc] @ T @ C[:, nocc:].T
    M = 0.5 * (np.einsum('ij,ji->i', Tao, S) + np.einsum('ij,ji->i', S, Tao))
    Z = d['Atomic numbers']; X = d['Current cartesian coordinates'].reshape(-1, 3)
    q = np.array([M[ao_atom == a].sum() for a in range(len(Z))])
    mu = m[k]['mu']; mq = (q[:, None] * X).sum(0); q = q * (mq @ mu) / (mq @ mq)
    return Z, X, q, mu, m[k], wHL

def frame(Z, X):
    N = np.where(Z == 7)[0]; ul = X[N[1]] - X[N[0]]; ul /= np.linalg.norm(ul)
    H = X[Z > 1]; c = H.mean(0); n = np.linalg.svd(H - c)[2][2]
    ul = ul - (ul @ n) * n; ul /= np.linalg.norm(ul); us = np.cross(n, ul)
    return c, ul, us, n

if __name__ == "__main__":
    out = {}
    for core, tag in [('PDI', 'bPDI_008745'), ('C-6-DI', 'TDI_008135'), ('C-5-DI', 'TDI2_000939')]:
        Z, X, q, mu, mk, wHL = tcharges(tag)
        c, ul, us, n = frame(Z, X)
        mu_ang = np.degrees(np.arccos(abs(mu @ ul) / np.linalg.norm(mu)))
        d = 3.40; Y = 0.90
        rows = []
        for x in np.arange(0, 12.01, 0.25):
            sh = (x * ul + Y * us + d * n) / B2A
            XB = X + sh
            r = np.linalg.norm(X[:, None] - XB[None], axis=-1)
            J = float(q @ (1 / r) @ q) * HART * 1000
            Rv = sh; Rn = np.linalg.norm(Rv); Rh = Rv / Rn
            Jdd = float(mu @ mu - 3 * (mu @ Rh) ** 2) / Rn ** 3 * HART * 1000
            delta = np.degrees(np.arctan2(np.hypot(d, Y), x))
            rows.append((x, delta, J, Jdd))
        zero = [rows[i][0] for i in range(1, len(rows)) if rows[i - 1][2] * rows[i][2] < 0]
        print('%s (%s): |mu|=%.2f au, f=%.2f, H->L share %.2f, TDM vs N-N %.1f deg' % (core, tag, np.linalg.norm(mu), mk['f'], wHL, mu_ang))
        for x, de, J, Jdd in rows:
            if abs(x - round(x)) < 1e-6 or abs(x - 2.5) < 1e-6 or abs(x - 1.95) < 0.13 or abs(x - 3.17) < 0.13:
                print('   X=%5.2f A  delta=%5.1f  J_C=%7.1f meV   J_pointdipole=%8.1f meV' % (x, de, J, Jdd))
        print('   J_C sign change at X =', zero, '-> delta =', [round(np.degrees(np.arctan2(np.hypot(d, Y), z)), 1) for z in zero])
        out[core] = {'tag': tag, 'rows': rows, 'zero_X': zero}
    json.dump(out, open(os.path.join(RP.out_dir('06_scan79'), 'scan_jc.json'), 'w'), indent=1)
