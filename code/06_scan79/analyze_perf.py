# Analysis of one dimer from the per-core performance study (Gaussian B3LYP/6-31G(d) TD-DFT, files in perf_results/):
#  - monomer bright transition (dipole, energy) at the dimer geometry (jobs A, B)
#  - which two dimer states are the Frenkel pair of that monomer transition (projection of transition densities)
#  - exciton splitting, oscillator strengths, H/J pattern, CT fraction (TheoDORE-style Omega_AB)
#  - point-dipole Coulomb coupling from the monomer transition dipoles
#  - hole/electron transfer integrals (dimer projection, orthogonalised) for HOMO and LUMO
import re, json, sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fchk_ao import read_fchk, overlap, mo_coeff

HART = 27.211386
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
R = RP.perf_fchk_dir()
LINE = re.compile(r'^\s+(\d+)\s*(->|<-)\s*(\d+)\s+(-?\d+\.\d+)', re.M)
STATE = re.compile(r'^ Excited State\s+(\d+):\s+\S+\s+([\d.]+) eV\s+([\d.]+) nm\s+f=([\d.]+)', re.M)


def parse_states(path, nmo, nocc):
    txt = open(path).read()
    heads = list(STATE.finditer(txt))
    out = []
    for k, h in enumerate(heads):
        end = heads[k + 1].start() if k + 1 < len(heads) else txt.find('SavETr', h.end())
        if end < 0: end = len(txt)
        X = np.zeros((nocc, nmo - nocc)); Y = np.zeros((nocc, nmo - nocc))
        for m in LINE.finditer(txt, h.end(), end):
            i, a = int(m.group(1)) - 1, int(m.group(3)) - 1 - nocc
            (X if m.group(2) == '->' else Y)[i, a] = float(m.group(4))
        out.append({'n': int(h.group(1)), 'E': float(h.group(2)), 'f': float(h.group(4)), 'X': X, 'Y': Y})
    return out


def centroid_map(dD, dM):
    """indices of the dimer atoms that coincide with the atoms of monomer dM (same order)."""
    XD = dD['Current cartesian coordinates'].reshape(-1, 3); XM = dM['Current cartesian coordinates'].reshape(-1, 3)
    idx = []
    for x in XM:
        k = int(np.argmin(np.linalg.norm(XD - x, axis=1)))
        assert np.linalg.norm(XD[k] - x) < 1e-3, 'monomer atom not found in dimer'
        idx.append(k)
    assert idx == sorted(idx), 'atom order differs'
    return np.array(idx)


def ao_of_atoms(ao_atom, atoms):
    return np.where(np.isin(ao_atom, atoms))[0]


def tdm_of(d, nstates=6):
    ev = d['ETran state values'].reshape(-1, 16)[:nstates]
    out = []
    for row in ev:
        dE = row[0] - d['SCF Energy']
        mu = row[1:4].copy()
        out.append({'E': dE * HART, 'mu': mu, 'f': 2 / 3 * dE * float(mu @ mu)})
    return out


def analyze(tag, nstates=6):
    dD = read_fchk('%s/%s_D.fchk' % (R, tag)); dA = read_fchk('%s/%s_A.fchk' % (R, tag)); dB = read_fchk('%s/%s_B.fchk' % (R, tag))
    S, ao_atom = overlap(dD)
    C, eps = mo_coeff(dD); nmo = C.shape[1]; nocc = int(dD['Number of alpha electrons'])
    atA = centroid_map(dD, dA); atB = centroid_map(dD, dB)
    aoA = ao_of_atoms(ao_atom, atA); aoB = ao_of_atoms(ao_atom, atB)
    nbfA = int(dA['Number of basis functions']); nbfB = int(dB['Number of basis functions'])
    assert len(aoA) == nbfA and len(aoB) == nbfB
    CA, eA = mo_coeff(dA); CB, eB = mo_coeff(dB)
    noccA = int(dA['Number of alpha electrons']); noccB = int(dB['Number of alpha electrons'])
    # embed monomer MOs in the dimer AO basis
    def embed(Cm, aos):
        E = np.zeros((C.shape[0], Cm.shape[1])); E[aos, :] = Cm; return E
    EA = embed(CA, aoA); EB = embed(CB, aoB)
    # check the monomer orbitals in the dimer overlap metric
    errA = abs(EA.T @ S @ EA - np.eye(EA.shape[1])).max()
    # --- transfer integrals (dimer projection) ---
    F = (S @ C) * eps[None, :] @ (S @ C).T
    def t_int(i, j, EAm, EBm):
        a = EAm[:, i]; b = EBm[:, j]
        s = a @ S @ b; J = a @ F @ b; ea = a @ F @ a; eb = b @ F @ b
        return (J - 0.5 * (ea + eb) * s) / (1 - s * s), s
    tH, sH = t_int(noccA - 1, noccB - 1, EA, EB)
    tE, sE = t_int(noccA, noccB, EA, EB)
    # --- monomer transitions (embedded) ---
    mA = tdm_of(dA, nstates); mB = tdm_of(dB, nstates)
    kA = max(range(len(mA)), key=lambda k: mA[k]['f']); kB = max(range(len(mB)), key=lambda k: mB[k]['f'])
    logsA = parse_states('%s/%s_A.log' % (R, tag), CA.shape[1], noccA)
    logsB = parse_states('%s/%s_B.log' % (R, tag), CB.shape[1], noccB)
    def t_ao(st, Cfull_embedded, nocc_):
        T = st['X'] + st['Y']
        return Cfull_embedded[:, :nocc_] @ T @ Cfull_embedded[:, nocc_:].T
    TA = t_ao(logsA[kA], EA, noccA); TB = t_ao(logsB[kB], EB, noccB)
    ip = lambda T1, T2: float(np.sum((S @ T2 @ S) * T1))
    nA = ip(TA, TA); nB = ip(TB, TB)
    # --- dimer states ---
    states = parse_states('%s/%s_D.log' % (R, tag), nmo, nocc)[:nstates]
    isA = np.zeros(S.shape[0], bool); isA[aoA] = True; isB = np.zeros(S.shape[0], bool); isB[aoB] = True
    res = []
    for st in states:
        T = st['X'] + st['Y']
        Tao = C[:, :nocc] @ T @ C[:, nocc:].T
        nT = ip(Tao, Tao)
        wA = ip(TA, Tao) ** 2 / (nA * nT); wB = ip(TB, Tao) ** 2 / (nB * nT)
        DS = Tao @ S; SD = S @ Tao
        Om = DS * SD
        OAA = Om[np.ix_(isA, isA)].sum(); OBB = Om[np.ix_(isB, isB)].sum()
        OAB = Om[np.ix_(isA, isB)].sum(); OBA = Om[np.ix_(isB, isA)].sum()
        tot = OAA + OBB + OAB + OBA
        res.append({'n': st['n'], 'E': st['E'], 'f': st['f'], 'wA': wA, 'wB': wB, 'wFren': wA + wB,
                    'CT': (OAB + OBA) / tot, 'LE': (OAA + OBB) / tot})
    # --- geometry and point-dipole coupling ---
    ZD = dD['Atomic numbers']; XD = dD['Current cartesian coordinates'].reshape(-1, 3)
    heavy = ZD > 1
    cA = XD[atA][heavy[atA]].mean(0); cB = XD[atB][heavy[atB]].mean(0)
    Rv = cB - cA; Rn = np.linalg.norm(Rv); Rh = Rv / Rn
    muA = mA[kA]['mu'].copy(); muB = mB[kB]['mu'].copy()
    # Phase of each monomer transition is arbitrary; choose the phases so that the two transition dipoles are not antiparallel.
    # Then the sign of a Coulomb coupling is physical: J > 0 -> upper exciton state is bright (H), J < 0 -> lower one (J).
    sgnA = 1.0; sgnB = 1.0 if muA @ muB >= 0 else -1.0
    muB *= sgnB
    cosAB = float(muA @ muB / np.linalg.norm(muA) / np.linalg.norm(muB))
    # keep relative orientation (both are in the dimer frame already)
    Jdd = (muA @ muB - 3 * (muA @ Rh) * (muB @ Rh)) / Rn ** 3 * HART
    # --- transition-charge (Mulliken) Coulomb coupling between the two monomer transitions ---
    ao_at = ao_atom; SC = []
    def tcharges(T, atoms, mu):
        M = 0.5 * (np.einsum('ij,ji->i', T, S) + np.einsum('ij,ji->i', S, T))      # per-AO transition populations
        q = np.array([M[ao_at == k].sum() for k in atoms])
        mq = (q[:, None] * XD[atoms]).sum(0)
        sc = float(mq @ mu) / float(mq @ mq)                                          # calibrate to the TDM of the monomer job
        SC.append(sc)
        q = q * sc
        mq = (q[:, None] * XD[atoms]).sum(0)
        return q, float(np.linalg.norm(mq) / np.linalg.norm(mu)), float(np.degrees(np.arccos(min(1, (mq @ mu) / np.linalg.norm(mq) / np.linalg.norm(mu)))))
    qA, rA_, aA_ = tcharges(TA, atA, muA); qB, rB_, aB_ = tcharges(TB, atB, muB)
    rij = np.linalg.norm(XD[atA][:, None] - XD[atB][None], axis=-1)
    Jtr = float(qA @ (1 / rij) @ qB) * HART
    return {'tag': tag, 'Jtr_meV': Jtr * 1000, 'tr_scale': SC, 'coverage': sum(r_['wFren'] for r_ in res), 'sgn': [sgnA, sgnB], 'cosAB': cosAB, 'tr_dip_ratio': [rA_, rB_], 'tr_dip_ang': [aA_, aB_], 'nmo': nmo, 'nocc': nocc, 'errA': errA, 'tH': tH * HART * 1000, 'tE': tE * HART * 1000,
            'sH': sH, 'sE': sE, 'EA': mA[kA]['E'], 'EB': mB[kB]['E'], 'fA': mA[kA]['f'], 'fB': mB[kB]['f'],
            'kA': kA + 1, 'kB': kB + 1, 'muA': muA.tolist(), 'muB': muB.tolist(), 'R_A': Rn * 0.529177,
            'Jdd_meV': Jdd * 1000, 'states': res}


if __name__ == '__main__':
    r = analyze(sys.argv[1])
    print(json.dumps({k: v for k, v in r.items() if k != 'states'}, indent=1))
    for s in r['states']:
        print('S%d E=%.3f f=%.3f wA=%.2f wB=%.2f CT=%.2f LE=%.2f' % (s['n'], s['E'], s['f'], s['wA'], s['wB'], s['CT'], s['LE']))
