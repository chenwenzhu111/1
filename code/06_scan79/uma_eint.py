# UMA (omol head) interaction energy of the 79 slip-scan dimers: E_int = E_AB - E_A - E_B (kJ/mol)
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
import json, os, sys, yaml
import numpy as np
from ase.io import read
from fairchem.core.units.mlip_unit import load_predict_unit
from fairchem.core import FAIRChemCalculator

W = RP.uma_weights_dir()
atom_refs = yaml.safe_load(open(W + '/references/iso_atom_elem_refs.yaml'))
form_refs = yaml.safe_load(open(W + '/references/form_elem_refs.yaml'))['refs']
pu = load_predict_unit(W + '/checkpoints/uma-s-1p2.pt', device='cpu', atom_refs=atom_refs, form_elem_refs=form_refs)
calc = FAIRChemCalculator(pu, task_name='omol')
EV2KJ = 96.485

C = RP.data_path('06_scan79', 'inputs')
rows = json.load(open(RP.data_path('06_scan79', 'scan79_all.json'), encoding='utf-8'))


def energy(at):
    at = at.copy(); at.info = {'charge': 0, 'spin': 1}; at.calc = calc
    return at.get_potential_energy()


out = []
for r in rows:
    meta = json.load(open('%s/%s.json' % (C, r['name']), encoding='utf-8'))
    at = read('%s/%s.xyz' % (C, r['name']))
    n_atoms_per_monomer = meta['n_atoms_per_monomer']
    eAB, eA, eB = energy(at), energy(at[:n_atoms_per_monomer]), energy(at[n_atoms_per_monomer:])
    e = (eAB - eA - eB) * EV2KJ
    out.append({'name': r['name'], 'core': r['core'], 'delta': r['delta'], 'Eint_kJmol': e})
    print('%-12s %6.1f  %8.1f kJ/mol' % (r['name'], r['delta'], e), flush=True)
json.dump(out, open(os.path.join(RP.out_dir('06_scan79'), 'uma_eint.json'), 'w'), indent=1)
