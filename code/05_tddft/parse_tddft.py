# -*- coding: utf-8 -*-
"""Parse Gaussian TD-DFT logs, extract the S1 transition dipole, angle to the N-N axis.
Reads *.log from data/05_tddft_monomers/logs (or TDDFT_LOG_DIR) and the matching *.gjf from
data/05_tddft_monomers/gjf (or TDDFT_GJF_DIR); writes output/05_tddft/tddft_results_summary.csv."""
import os, re, csv, glob, math, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP

LOG_DIR = os.environ.get('TDDFT_LOG_DIR', RP.data_path('05_tddft_monomers', 'logs'))
GJF_DIR = os.environ.get('TDDFT_GJF_DIR', RP.data_path('05_tddft_monomers', 'gjf'))

def parse_log(path):
    with open(path, encoding='utf-8', errors='ignore') as f:
        txt = f.read()
    m = re.search(r'Excited State\s+1:.*?(\d+\.\d+)\s+eV.*?(\d+\.\d+)\s+nm\s+f=([\d.]+)', txt)
    if not m:
        return None
    energy_ev = float(m.group(1)); wavelength = float(m.group(2)); f = float(m.group(3))
    m2 = re.search(r'transition electric dipole moments \(Au\):\s*\n\s*state\s+X\s+Y\s+Z.*?\n\s*1\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)', txt)
    if not m2:
        return {'energy_ev':energy_ev,'wavelength':wavelength,'f':f,'mu':None}
    mu = np.array([float(m2.group(1)), float(m2.group(2)), float(m2.group(3))])
    return {'energy_ev':energy_ev,'wavelength':wavelength,'f':f,'mu':mu}

def parse_gjf_nn(path):
    """read the two N atoms from the gjf; return the N-N vector"""
    with open(path) as f:
        lines = f.readlines()
    coords = []
    started = False
    for line in lines:
        if line.strip() == '0 1':
            started = True; continue
        if started:
            parts = line.split()
            if len(parts) >= 4:
                el = parts[0]
                try:
                    x,y,z = float(parts[1]), float(parts[2]), float(parts[3])
                    coords.append((el, np.array([x,y,z])))
                except ValueError:
                    pass
    ns = [c for el,c in coords if el == 'N']
    if len(ns) < 2:
        return None
    nn_vec = ns[1] - ns[0]
    return nn_vec, ns[0], ns[1], coords

results = []
for log in sorted(glob.glob(os.path.join(LOG_DIR, '*.log'))):
    name = os.path.basename(log).replace('.log','')
    r = parse_log(log)
    gjf = os.path.join(GJF_DIR, f'{name}.gjf')
    nn = parse_gjf_nn(gjf) if os.path.exists(gjf) else None
    if r is None or nn is None or r['mu'] is None:
        print(f'FAIL {name}')
        continue
    nn_vec, n1, n2, coords = nn
    mu_debye = r['mu'] * 2.541746
    mu_norm = np.linalg.norm(mu_debye)
    cos_ang = abs(np.dot(r['mu'], nn_vec)) / (np.linalg.norm(r['mu']) * np.linalg.norm(nn_vec))
    cos_ang = min(1.0, cos_ang)
    angle = math.degrees(math.acos(cos_ang))
    results.append({
        'name': name,
        'core': name.rsplit('_',1)[0],
        'sub': name.rsplit('_',1)[1],
        'energy_eV': round(r['energy_ev'],3),
        'wavelength_nm': round(r['wavelength'],1),
        'oscillator_strength': round(r['f'],4),
        'mu_x_D': round(mu_debye[0],3),
        'mu_y_D': round(mu_debye[1],3),
        'mu_z_D': round(mu_debye[2],3),
        'mu_magnitude_D': round(mu_norm,3),
        'angle_deg': round(angle,2),
    })
    print(f'{name:20s} E={r["energy_ev"]:.2f}eV f={r["f"]:.3f} |mu|={mu_norm:.2f}D angle={angle:.1f}deg')

if results:
    out = os.path.join(RP.out_dir('05_tddft'), 'tddft_results_summary.csv')
    with open(out, 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=list(results[0].keys()))
        w.writeheader(); w.writerows(results)
    print(f'\nsaved {out}, {len(results)} rows')
else:
    print('no monomer logs found in', LOG_DIR)
