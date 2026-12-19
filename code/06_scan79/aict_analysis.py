# Parse AICT outputs and compute the Coulomb coupling from HOMO->LUMO transition charges for each case.
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
# Run after the fchk files are unpacked from 06_scan79_fchk.tar.gz into data/06_scan79_fchk/ and the
# AICT outputs are in data/06_scan79/aict/.
import os, re, json, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fchk_ao import read_fchk, overlap, mo_coeff

D = os.path.join(RP.data_path('06_scan79', 'aict'))
F = RP.scan79_fchk_dir()
HART = 27.211386


def parse_aict(path):
    rows = []
    for ln in open(path):
        p = ln.split()
        if len(p) == 10 and p[0].isdigit() and p[1].isdigit():
            rows.append([int(p[0]), int(p[1])] + [float(x) for x in p[2:]])
    return rows


def trans_charges_A(name):
    """HOMO->LUMO transition charges (Mulliken) of monomer A, from its fchk."""
    d = read_fchk('%s/%s_A.fchk' % (F, name))
    S, ao = overlap(d)
    C, e = mo_coeff(d)
    nocc = int(d['Number of alpha electrons'])
    h = C[:, nocc - 1]; l = C[:, nocc]
    w = h * (S @ l)                      # Mulliken transition population per AO
    Z = d['Atomic numbers']
    q = np.array([w[ao == a].sum() for a in range(len(Z))])
    X = d['Current cartesian coordinates'].reshape(-1, 3)
    mu = (q[:, None] * X).sum(0)         # transition dipole (length form, a.u.)
    return Z, X, q, mu, e, nocc


def coulomb(name, nA):
    ZA, XA, qA, muA, eA, nAocc = trans_charges_A(name)
    ZB, XB, qB, muB, eB, nBocc = trans_charges_A(name.replace('_magic', '_magic'))  # same file; B differs by geometry only
    return None


if __name__ == '__main__':
    for name in sys.argv[1:]:
        rows = parse_aict('%s/%s_AICT.out' % (D, name))
        top = sorted(rows, key=lambda r: (r[0], r[1]))
        print(name)
        for r in top:
            print('   %3d %3d  e1 %7.3f  e2 %7.3f  J %8.2f  S %6.3f  Je %8.2f meV' % (r[0], r[1], r[2], r[3], r[4], r[5], r[8]))
