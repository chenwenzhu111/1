# Gaussian fchk reader + AO overlap matrix (s, p, SP, 6D cartesian shells) in plain numpy.
# Validated by checking C^T S C = 1 for the stored MO coefficients.
import re
import numpy as np

WANT = {'Atomic numbers', 'Current cartesian coordinates', 'Shell types', 'Number of primitives per shell',
        'Shell to atom map', 'Primitive exponents', 'Contraction coefficients', 'P(S=P) Contraction coefficients',
        'Coordinates of each shell', 'Alpha MO coefficients', 'Alpha Orbital Energies', 'ETran state values',
        'Number of basis functions', 'Number of alpha electrons', 'Number of independent functions', 'SCF Energy'}


def read_fchk(path):
    d = {}
    with open(path) as fh:
        L = fh.readline()
        while L:
            name = L[:43].strip()
            m = re.search(r'([IR])\s+N=\s*(\d+)', L)
            if m:
                n = int(m.group(2))
                if name in WANT:
                    toks = []
                    while len(toks) < n:
                        toks += fh.readline().split()
                    d[name] = np.array(toks[:n], dtype=float if m.group(1) == 'R' else int)
                else:
                    cnt = 0
                    per = 5 if m.group(1) == 'R' else 6
                    for _ in range((n + per - 1) // per):
                        fh.readline()
            elif name in WANT:
                d[name] = float(L.split()[-1])
            L = fh.readline()
    return d


CART = {0: [(0, 0, 0)], 1: [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
        2: [(2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1)]}
DFAC = {0: 1, 1: 1, 2: 3}   # (2l-1)!! per axis


def _prim_norm(a, lx, ly, lz):
    l = lx + ly + lz
    return (2 * a / np.pi) ** 0.75 * (4 * a) ** (l / 2.0) / np.sqrt(DFAC[lx] * DFAC[ly] * DFAC[lz])


def _s1d(a, b, A, B, i, j):
    """1D overlap of x^i exp(-a(x-A)^2) and x^j exp(-b(x-B)^2) (shifted to centres), broadcast arrays."""
    p = a + b
    P = (a * A + b * B) / p
    Pa, Pb = P - A, P - B
    K = np.sqrt(np.pi / p) * np.exp(-a * b / p * (A - B) ** 2)
    S = {(0, 0): K}
    h = 1.0 / (2 * p)
    for ii in range(0, i + 1):
        for jj in range(0, j + 1):
            if (ii, jj) in S:
                continue
            if ii > 0:
                S[(ii, jj)] = Pa * S[(ii - 1, jj)] + h * ((ii - 1) * S.get((ii - 2, jj), 0) + jj * S.get((ii - 1, jj - 1), 0))
            else:
                S[(ii, jj)] = Pb * S[(ii, jj - 1)] + h * (ii * S.get((ii - 1, jj - 1), 0) + (jj - 1) * S.get((ii, jj - 2), 0))
    return S[(i, j)]


def build_basis(d, d_norm='unit'):
    """Returns per-AO atom index, list of primitives and contraction matrix.
    d_norm 'unit': every cartesian d component normalised to 1; 'xx': all d components use the xx normalisation."""
    st = d['Shell types'].astype(int); npr = d['Number of primitives per shell'].astype(int)
    s2a = d['Shell to atom map'].astype(int) - 1
    ex = d['Primitive exponents']; cs = d['Contraction coefficients']
    cp = d.get('P(S=P) Contraction coefficients', np.zeros_like(cs))
    cen = d['Coordinates of each shell'].reshape(-1, 3)
    prim = []   # (centre, exponent, lx, ly, lz, ao, coefficient)
    ao_atom = []
    ao = 0; k = 0
    for sh in range(len(st)):
        t = st[sh]; n = npr[sh]
        a = ex[k:k + n]; c = cs[k:k + n]; c2 = cp[k:k + n]
        comps = []
        if t == 0: comps = [(0, 0, 0, c)]
        elif t == 1: comps = [(l, c) for l in CART[1]]; comps = [(l[0], l[1], l[2], c) for l in CART[1]]
        elif t == -1: comps = [(0, 0, 0, c)] + [(l[0], l[1], l[2], c2) for l in CART[1]]
        elif t == 2: comps = [(l[0], l[1], l[2], c) for l in CART[2]]
        else: raise ValueError('unsupported shell type %d' % t)
        for (lx, ly, lz, coef) in comps:
            for p in range(n):
                if d_norm == 'xx' and lx + ly + lz == 2:
                    nrm = _prim_norm(a[p], 2, 0, 0)
                else:
                    nrm = _prim_norm(a[p], lx, ly, lz)
                prim.append((cen[sh], a[p], lx, ly, lz, ao, coef[p] * nrm))
            ao_atom.append(s2a[sh]); ao += 1
        k += n
    return np.array(ao_atom), prim, ao


def overlap(d, d_norm='unit', renorm=None):
    ao_atom, prim, nao = build_basis(d, d_norm)
    P = len(prim)
    C = np.array([p[0] for p in prim]); A = np.array([p[1] for p in prim])
    LX = np.array([p[2] for p in prim]); LY = np.array([p[3] for p in prim]); LZ = np.array([p[4] for p in prim])
    AO = np.array([p[5] for p in prim]); W = np.array([p[6] for p in prim])
    types = {}
    for i in range(P):
        types.setdefault((LX[i], LY[i], LZ[i]), []).append(i)
    Sp = np.zeros((P, P))
    keys = list(types)
    for t1 in keys:
        i1 = np.array(types[t1])
        for t2 in keys:
            i2 = np.array(types[t2])
            a = A[i1][:, None]; b = A[i2][None, :]
            blk = 1.0
            for ax in range(3):
                blk = blk * _s1d(a, b, C[i1, ax][:, None], C[i2, ax][None, :], t1[ax], t2[ax])
            Sp[np.ix_(i1, i2)] = blk
    M = np.zeros((nao, P)); M[AO, np.arange(P)] = W
    S = M @ Sp @ M.T
    if renorm is None:
        renorm = (d_norm == 'unit')
    if renorm:   # contracted AOs normalised to 1 (primitive sums already close to it)
        dg = 1 / np.sqrt(np.diag(S)); S = S * dg[:, None] * dg[None, :]
    return S, ao_atom


def mo_coeff(d):
    nbf = int(d['Number of basis functions']); nmo = int(d['Number of independent functions'])
    return d['Alpha MO coefficients'].reshape(nmo, nbf).T, d['Alpha Orbital Energies']   # (nbf, nmo)


if __name__ == '__main__':
    import sys, time
    f = sys.argv[1]
    d = read_fchk(f)
    Cm, e = mo_coeff(d)
    for dn in ('unit', 'xx'):
        t0 = time.time(); S, _ = overlap(d, dn)
        err = Cm.T @ S @ Cm - np.eye(Cm.shape[1])
        print(dn, 'nbf', S.shape[0], 'max|C^T S C - 1| = %.2e (diag %.2e) %.0f s' % (abs(err).max(), abs(np.diag(err)).max(), time.time() - t0))
