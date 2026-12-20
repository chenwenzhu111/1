# -*- coding: utf-8 -*-
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
"""kappa^2 from the TD-DFT bright-state transition dipole instead of the HOMO->LUMO transition charges.
The bright dipole is expressed in a local frame (N-N axis ul, in-plane us, normal nvec) for each core,
then re-applied to every dimer monomer of that core (substituents are truncated to N-CH3 in the dimers)."""
import sys, os, glob, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', '06_scan79'))
sys.path.insert(0, os.path.join(HERE, '..', 'common'))
import repo_paths as RP
import tdm
from fchk_ao import read_fchk as read_plain

CORE = {'5DI': 'DCDI', 'ADI': 'ADI', 'NDI': 'β-NDI', 'NDI2': 'NDI', 'TDI': 'C-6-DI', 'TDI2': 'C-5-DI',
        'bNDI': 'TETDI', 'bPDI': 'PDI', 'cTDI': 'TDI'}
SUB = {'S8': 'DTFMP', 'S10': 'TPh', 'S6': 'TMeOPh'}   # substituent labels S1-S24 (code/common/substituent_ids.py)
FCHK_DIR = RP.tddft_fchk_dir()
SLIP_DIR = RP.slipscan_fchk_dir()
REDO = {'ADI|TMeOPh': os.path.join(FCHK_DIR, 'redo_ADI_S6.fchk'),
        'C-5-DI|TMeOPh': os.path.join(FCHK_DIR, 'redo_TDI2_S6.fchk'),
        'β-NDI|TMeOPh': os.path.join(FCHK_DIR, 'redo_NDI_S6.fchk'),
        'NDI|TPh': os.path.join(FCHK_DIR, 'redo_NDI2_S10.fchk'),
        'NDI|TMeOPh': os.path.join(FCHK_DIR, 'redo_NDI2_S6.fchk')}


def NN_pair(Z, X):
    """imide N atoms: N bonded to two carbonyl C (same rule as tdm.analyze)."""
    D = np.linalg.norm(X[:, None] - X[None], axis=-1)
    R = np.array([tdm.COV.get(z, 0.8) for z in Z])
    B = (D < 1.25 * (R[:, None] + R[None])) & (D > 0.1)
    Ns = []
    for i in np.where(Z == 7)[0]:
        carb = [j for j in np.where(B[i])[0] if Z[j] == 6 and
                any(Z[k] == 8 and B[k].sum() == 1 for k in np.where(B[j])[0])]
        if len(carb) == 2:
            Ns.append(i)
    if len(Ns) != 2:                      # fall back to the two N atoms
        Ns = list(np.where(Z == 7)[0])[:2]
    return Ns


def frame(Z, X):
    """local frame: ul along N1->N2, nvec normal of the plane defined by N1N2 and the farthest heavy atom."""
    i, j = NN_pair(Z, X)
    nn = X[j] - X[i]; nn /= np.linalg.norm(nn)
    hv = [k for k in range(len(Z)) if Z[k] > 1 and k not in (i, j)]
    r = np.array([X[k] - X[i] for k in hv])
    d = np.linalg.norm(r - (r @ nn)[:, None] * nn, axis=1)
    k = hv[int(np.argmax(d))]
    nvec = np.cross(nn, X[k] - X[i]); nvec /= np.linalg.norm(nvec)
    us = np.cross(nvec, nn)
    return nn, us, nvec


def bright_mu(path, nstates):
    d = tdm.read_fchk(path)
    Z = d['Atomic numbers']; X = d['Current cartesian coordinates'].reshape(-1, 3)
    ev = d['ETran state values'].reshape(-1, 16)[:nstates]
    out = tdm.analyze(path, nstates)
    if nstates <= 5:
        k = int(np.argmax([o['f'] for o in out]))
    else:
        k = next((i for i, o in enumerate(out) if o['f'] >= 0.1), int(np.argmax([o['f'] for o in out])))
    return Z, X, ev[k, 1:4], out[k]


def angles(path, nstates):
    Z, X, mu, st = bright_mu(path, nstates)
    ul, us, nv = frame(Z, X)
    m = mu / np.linalg.norm(mu)
    a = np.degrees(np.arctan2(m @ us, m @ ul))
    b = np.degrees(np.arcsin(np.clip(m @ nv, -1, 1)))
    return a, b, st


if __name__ == '__main__':
    per = {}
    for f in sorted(glob.glob(os.path.join(FCHK_DIR, '*.fchk'))):
        raw, sub = os.path.basename(f)[:-5].rsplit('_', 1)
        if raw not in CORE or sub not in SUB: continue     # redo_* files are handled below
        c = CORE[raw]
        a, b, st = angles(f, 5)
        per.setdefault(c, []).append((a, b, st['f'], st['state'], SUB[sub]))
    for key, f in REDO.items():
        c = key.split('|')[0]
        a, b, st = angles(f, 20)
        per.setdefault(c, []).append((a, b, st['f'], st['state'], key.split('|')[1]))
    vec = {}
    for c, lst in per.items():
        good = [t for t in lst if t[2] >= 0.1]
        v = np.array([[np.cos(np.radians(b)) * np.cos(np.radians(a)),
                       np.cos(np.radians(b)) * np.sin(np.radians(a)),
                       np.sin(np.radians(b))] for a, b, *_ in good])
        v = v.mean(0); v /= np.linalg.norm(v)
        A = np.degrees(np.arctan2(v[1], v[0])); B = np.degrees(np.arcsin(v[2]))
        vec[c] = dict(alpha=float(A), beta=float(B), n=len(good),
                      raw=[(round(a, 1), round(b, 1), round(f, 2), s, sub) for a, b, f, s, sub in lst])
        print('%-7s alpha=%+6.1f beta=%+5.1f  %s' % (c, A, B, vec[c]['raw']))
    json.dump(vec, open(os.path.join(RP.out_dir('05_tddft'), 'bright_frames.json'), 'w', encoding='utf-8'), indent=1)


def fold(a):
    """fold an in-plane angle (deg) into (-90, 90]; a dipole along +/-ul is the same line."""
    a = (a + 90.0) % 180.0 - 90.0
    return a


def core_angles():
    """per-core (alpha, beta) from the bright-state TD-DFT dipoles, folded and vector-averaged."""
    per = {}
    for f in sorted(glob.glob(os.path.join(FCHK_DIR, '*.fchk'))):
        raw, sub = os.path.basename(f)[:-5].rsplit('_', 1)
        if raw not in CORE or sub not in SUB: continue     # redo_* files are handled below
        a, b, st = angles(f, 5)
        if st['f'] >= 0.1:
            per.setdefault(CORE[raw], []).append((fold(a), b))
    for key, f in REDO.items():
        c = key.split('|')[0]
        a, b, st = angles(f, 20)
        if st['f'] >= 0.1:
            per.setdefault(c, []).append((fold(a), b))
    out = {}
    for c, lst in per.items():
        v = np.array([[np.cos(np.radians(b)) * np.cos(np.radians(a)),
                       np.cos(np.radians(b)) * np.sin(np.radians(a)),
                       np.sin(np.radians(b))] for a, b in lst])
        v = v.mean(0); v /= np.linalg.norm(v)
        out[c] = (float(np.degrees(np.arctan2(v[1], v[0]))), float(np.degrees(np.arcsin(v[2]))))
    return out


C2P = {'DCDI': 'DCDI', 'ADI': 'ADI', 'β-NDI': 'bNDI', 'NDI': 'NDI', 'TETDI': 'TETDI',
       'TDI': 'TDI', 'PDI': 'PDI', 'C-6-DI': 'C6DI', 'C-5-DI': 'C5DI'}


def kappa_rows():
    """kappa^2 of the 79 slip-scan dimers from the bright-state dipole direction of each core.

    The bright dipole of a core is taken from core_angles() (27 monomer fchk + 5 redo fchk, release asset
    05_tddft_monomers_fchk.tar.gz). The monomer geometry (N-N axis, core plane) of each dimer is read from
    the 12 fchk files in 06_scan79_slipscan_fchk.tar.gz; the resulting kappa^2 values are archived in
    data/06_scan79/scan79_all.json (k2 = bright-state dipole, k2c = HOMO->LUMO transition charge).
    """
    rows = RP.load_json('06_scan79', 'scan79_all.json')
    if not os.path.exists(os.path.join(SLIP_DIR, '%s_A.fchk' % rows[0]['name'])):
        # the 79-dimers bright-dipole values are already archived
        return [dict(name=r['name'], core=r['core'], delta=r['delta'], k2b=r['k2'],
                     ct=None, ca=None, cb=None, k2c=r['k2c']) for r in rows]
    ang = core_angles()
    out = []
    for r in rows:
        name, core = r['name'], r['core']
        a, b = ang[core]
        mus = []
        for tag in ('A', 'B'):
            d = read_plain(os.path.join(SLIP_DIR, '%s_%s.fchk' % (name, tag)))
            Z = d['Atomic numbers']; X = d['Current cartesian coordinates'].reshape(-1, 3)
            ul, us, nv = frame(Z, X)
            m = np.cos(np.radians(b)) * (np.cos(np.radians(a)) * ul + np.sin(np.radians(a)) * us) + np.sin(np.radians(b)) * nv
            mus.append(m / np.linalg.norm(m))
        dA = read_plain(os.path.join(SLIP_DIR, '%s_A.fchk' % name))
        dB = read_plain(os.path.join(SLIP_DIR, '%s_B.fchk' % name))
        XA = dA['Current cartesian coordinates'].reshape(-1, 3); ZA = dA['Atomic numbers']
        XB = dB['Current cartesian coordinates'].reshape(-1, 3); ZB = dB['Atomic numbers']
        cA = XA[ZA > 1].mean(0); cB = XB[ZB > 1].mean(0)
        Rv = cB - cA; Rv /= np.linalg.norm(Rv)
        mA, mB = mus
        ct = mA @ mB; ca = mA @ Rv; cb = mB @ Rv
        k2 = (ct - 3 * ca * cb) ** 2
        out.append(dict(name=name, core=core, delta=r['delta'], k2b=float(k2),
                        ct=float(ct), ca=float(ca), cb=float(cb), k2c=r['k2c']))
    return out


if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'run':
    rows = kappa_rows()
    print('alpha/beta per core:')
    for c, (a, b) in core_angles().items(): print('  %-7s %+6.1f %+5.1f' % (c, a, b))
    print()
    for r in rows:
        print('%-10s %-7s %6.1f  k2_bright=%.3f (cosT %+.2f, ca %+.2f, cb %+.2f)%s' % (
            r['name'], r['core'], r['delta'], r['k2b'], r['ct'], r['ca'], r['cb'],
            '' if 'k2c' not in r else '  old=%.3f' % r['k2c']))
    json.dump(rows, open(os.path.join(RP.out_dir('05_tddft'), 'kappa_bright.json'), 'w', encoding='utf-8'), indent=1)
