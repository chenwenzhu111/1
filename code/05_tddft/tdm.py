# Parse Gaussian fchk TD results: excitation energy, oscillator strength, angle between transition dipole and imide N-N axis
import re, numpy as np
HART = 27.211386
COV = {1: 0.31, 6: 0.76, 7: 0.71, 8: 0.66, 9: 0.57, 16: 1.05, 17: 1.02, 35: 1.20, 53: 1.39}

def read_fchk(path):
    data = {}
    lines = open(path).read().splitlines()
    i = 0
    while i < len(lines):
        L = lines[i]; name = L[:43].strip()
        m = re.search(r'([IR])\s+N=\s*(\d+)', L)
        if m and name in ('Atomic numbers', 'Current cartesian coordinates', 'ETran state values'):
            t, n = m.group(1), int(m.group(2)); arr = []; i += 1
            while len(arr) < n:
                arr += lines[i].split(); i += 1
            data[name] = np.array(arr, dtype=float if t == 'R' else int); continue
        if name == 'SCF Energy':
            data['SCF'] = float(L.split()[-1])
        i += 1
    return data

def analyze(path, nstates=5):
    d = read_fchk(path)
    Z = d['Atomic numbers']; X = d['Current cartesian coordinates'].reshape(-1, 3) * 0.529177
    ev = d['ETran state values'].reshape(-1, 16)[:nstates]
    D = np.linalg.norm(X[:, None] - X[None], axis=-1)
    R = np.array([COV.get(z, 0.8) for z in Z])
    B = (D < 1.25 * (R[:, None] + R[None])) & (D > 0.1)
    Ns = []
    for i in np.where(Z == 7)[0]:
        carb = [j for j in np.where(B[i])[0] if Z[j] == 6 and
                any(Z[k] == 8 and B[k].sum() == 1 for k in np.where(B[j])[0])]
        if len(carb) == 2: Ns.append(i)
    nn = X[Ns[1]] - X[Ns[0]]; nn /= np.linalg.norm(nn)
    out = []
    for s, row in enumerate(ev):
        dE = row[0] - d['SCF']; mu = row[1:4]; m = np.linalg.norm(mu)
        f = 2 / 3 * dE * m * m
        ang = np.degrees(np.arccos(min(1.0, abs(mu @ nn) / m))) if m > 1e-6 else float('nan')
        out.append({'state': s + 1, 'E_eV': dE * HART, 'nm': 1239.84 / (dE * HART), 'f': f, 'mu_au': m, 'angle': ang})
    return out
