# -*- coding: utf-8 -*-
"""
Experiment CIF re-check with the *same* geometry pipeline as
analyze_magic_universal.py (v2 criteria, ovl>=0.51).

Adds:
  - disorder handling: for each disorder assembly keep the major component
    (highest summed occupancy); optional sensitivity run keeps the minor one.
  - full contact inventory (all face-to-face contacts, ovl for every one).
  - per-structure representative contact: production rule (max ovl among
    d in [3.2,3.6] & delta in [50,59]) AND closest-to-54.7356 rule.

Outputs (output/04_experimental/):
  exp_summary.csv        one row per CIF / disorder choice
  exp_contacts.csv       every face-to-face contact with d in [2.8,4.0]
  exp_run.log
"""
import os, sys, glob, csv, math, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'common'))
import repo_paths as RP
CIF_DIR = RP.data_path('04_experimental', 'cifs')
SCRIPT = os.path.join(HERE, '..', '03_screening', 'analyze_magic_universal.py')
OUT_DIR = RP.out_dir('04_experimental')

spec = importlib.util.spec_from_file_location('amu', SCRIPT)
amu = importlib.util.module_from_spec(spec)
spec.loader.exec_module(amu)


def parse_filtered(path, keep='major'):
    """Parse CIF; for disordered assemblies keep one component.

    keep='major' -> highest summed occupancy per assembly
    keep='minor' -> lowest summed occupancy per assembly
    keep='all'   -> no filtering (reproduces raw behaviour)
    Returns cell, cols, atoms (symmetry-expanded).
    """
    cell, symops, atom_cols, asym = {}, [], [], []
    loop_cols, loop_has_data = None, False
    for ln in open(path, encoding='utf-8', errors='replace'):
        s = ln.strip()
        if not s or s.startswith('#'):
            continue
        if s.startswith('loop_'):
            loop_cols, loop_has_data = [], False
            continue
        if s.startswith('data_'):
            loop_cols, loop_has_data = None, False
            continue
        if s.startswith('_'):
            tok = s.split()[0]
            if loop_cols is not None and not loop_has_data:
                loop_cols.append(tok)
            else:
                loop_cols, loop_has_data = None, False
            if tok in amu._CELL_TAGS:
                try:
                    cell[amu._CELL_TAGS[tok]] = amu.strip_esd(s.split()[1])
                except (IndexError, ValueError):
                    pass
            continue
        if loop_cols is None:
            continue
        if '_space_group_symop_operation_xyz' in loop_cols:
            symops.append(s.strip("'\""))
            loop_has_data = True
            continue
        p = s.split()
        if len(p) != len(loop_cols):
            loop_cols, loop_has_data = None, False
            continue
        loop_has_data = True
        if '_atom_site_fract_x' in loop_cols:
            if not atom_cols:
                atom_cols = list(loop_cols)
            asym.append(p)
    if not symops:
        symops = ['x, y, z']

    if keep != 'all' and '_atom_site_disorder_group' in atom_cols:
        ig = atom_cols.index('_atom_site_disorder_group')
        ia = atom_cols.index('_atom_site_disorder_assembly') \
            if '_atom_site_disorder_assembly' in atom_cols else None
        io = atom_cols.index('_atom_site_occupancy') \
            if '_atom_site_occupancy' in atom_cols else None
        # group rows per assembly
        asm = {}
        for r in asym:
            g = r[ig] if len(r) == len(atom_cols) else '.'
            a = r[ia] if ia is not None and len(r) == len(atom_cols) else '.'
            if g == '.':
                continue
            key = a if a != '.' else '_'
            occ = amu.strip_esd(r[io]) if io is not None else 1.0
            asm.setdefault(key, {}).setdefault(g, 0.0)
            asm[key][g] += occ
        chosen = {}
        for key, groups in asm.items():
            if keep == 'major':
                chosen[key] = max(groups, key=groups.get)
            else:
                chosen[key] = min(groups, key=groups.get)
        kept = []
        for r in asym:
            if len(r) != len(atom_cols):
                kept.append(r)
                continue
            g = r[ig]
            a = r[ia] if ia is not None else '.'
            if g == '.':
                kept.append(r)
                continue
            key = a if a != '.' else '_'
            if chosen.get(key) == g:
                kept.append(r)
        asym = kept

    atoms = amu.apply_symops(atom_cols, asym, symops)
    return cell, atom_cols, atoms


def analyse(path, keep='major'):
    cell, cols, atoms = parse_filtered(path, keep=keep)
    mols, M = amu.build_molecules(cell, cols, atoms)
    info, ngeom_bad, core_n_seen = [], 0, set()
    for m in mols:
        ci, imide = amu.core_atoms(m)
        ni = [k for k, i in enumerate(ci) if m['sym'][i] == 'N']
        if len(ni) != 2 or len(ci) < amu.CORE_MIN:
            ngeom_bad += 1
            continue
        core_n_seen.add(len(ci))
        P = m['xyz'][ci]
        c, nrm = amu.fit_plane(P)
        dd = np.abs((P - c) @ nrm)
        flat_rms = float(np.sqrt((dd ** 2).mean()))
        flat_max = float(dd.max())
        ul = P[ni[1]] - P[ni[0]]
        ul = ul / np.linalg.norm(ul)
        us = np.cross(nrm, ul)
        us = us / np.linalg.norm(us)
        info.append({'c': c, 'n': nrm, 'long': ul, 'short': us, 'P': P,
                     'core_n': len(ci), 'natoms': len(m['sym']),
                     'flat_rms': flat_rms, 'flat_max': flat_max})

    res = {'file': os.path.basename(path), 'nmol_core': len(info),
           'nmol_all': len(mols), 'geom_warn': ngeom_bad,
           'core_n': sorted(core_n_seen), 'contacts': [], 'magic': []}
    if len(info) < 1:
        return res

    shifts = [np.array([x, y, z]) for x in (-1, 0, 1)
              for y in (-1, 0, 1) for z in (-1, 0, 1)]
    neigh, seen = [], set()
    for i in range(len(info)):
        for j in range(len(info)):
            for s in shifts:
                if i == j and not s.any():
                    continue
                key = (i, j, tuple(int(x) for x in s)) if i < j or (i == j and s.any()) \
                    else (j, i, tuple(int(-x) for x in s))
                if key in seen:
                    continue
                seen.add(key)
                dc = (info[j]['c'] + s @ M) - info[i]['c']
                if np.linalg.norm(dc) > 18:
                    continue
                mm = amu.pair_metrics(info[i], info[j], dc)
                mm.update({'i': i, 'j': j, 's': s, 'dc': dc})
                mm['flat_ok'] = (mm['flat_rms'] <= amu.FLAT_RMS_TOL
                                 and mm['flat_max'] <= amu.FLAT_MAX_TOL)
                mm['par_ok'] = (mm['pn'] < amu.PAR_TOL and mm['la'] < amu.LA_TOL)
                mm['face'] = (mm['par_ok'] and mm['flat_ok']
                              and mm['perp'] < amu.PERP_MAX
                              and mm['X'] < amu.X_MAX and mm['Y'] < amu.Y_MAX)
                neigh.append(mm)

    for c in neigh:
        if c['face']:
            c['ovl'], c['areaA'], c['areaB'] = amu.overlap_ratio(
                info[c['i']], info[c['j']], c['s'], M)
            c['meets_d_delta_criteria'] = (amu.D_RANGE[0] <= c['perp'] <= amu.D_RANGE[1]
                                  and amu.DELTA_RANGE[0] <= c['delta'] <= amu.DELTA_RANGE[1])
            c['qualifying_dimer'] = bool(c['meets_d_delta_criteria'] and c['ovl'] >= amu.OVL_MIN)
            res['contacts'].append(c)
    res['contacts'].sort(key=lambda c: c['L'])

    magic = [c for c in res['contacts'] if c['meets_d_delta_criteria']]
    res['magic'] = magic
    if magic:
        res['best_ovl'] = max(magic, key=lambda c: c['ovl'])
        res['best_angle'] = min(magic, key=lambda c: abs(c['delta'] - 54.7356))
    # shortest face-to-face pi stack (main stack)
    if res['contacts']:
        res['shortest'] = min(res['contacts'], key=lambda c: c['L'])
    return res


def row_of(res, keep, tag=None):
    r = {'file': res['file'] if tag is None else tag,
         'keep': keep,
         'nmol_core': res['nmol_core'], 'nmol_all': res['nmol_all'],
         'geom_warn': res['geom_warn'],
         'core_n': '/'.join(str(x) for x in res['core_n']),
         'n_contacts': len(res['contacts']),
         'n_meets_d_delta_criteria': len(res['magic']),
         'n_qualifying_dimers': sum(1 for c in res['magic'] if c['ovl'] >= amu.OVL_MIN)}
    for key in ('shortest', 'best_ovl', 'best_angle'):
        c = res.get(key)
        if not c:
            continue
        for f in ('L', 'perp', 'X', 'Y', 'delta', 'pn', 'la',
                  'flat_rms', 'flat_max', 'ovl', 'areaA', 'areaB'):
            r[f'{key}_{f}'] = round(float(c[f]), 4)
        r[f'{key}_ovl_ge_051'] = int(c['ovl'] >= amu.OVL_MIN)
    return r


def main():
    files = sorted(glob.glob(os.path.join(CIF_DIR, '*.cif')))
    rows, detail = [], []
    for f in files:
        for keep in ('major', 'minor', 'all'):
            try:
                res = analyse(f, keep=keep)
            except Exception as e:
                print('ERR', os.path.basename(f), keep, repr(e))
                continue
            rows.append(row_of(res, keep))
            if keep == 'major':
                for c in res['contacts']:
                    if 2.8 <= c['perp'] <= 4.0:
                        d = {'file': res['file'], 'L': round(c['L'], 4),
                             'd': round(c['perp'], 4), 'X': round(c['X'], 4),
                             'Y': round(c['Y'], 4), 'slip': round(c['slip'], 4),
                             'delta': round(c['delta'], 3), 'pn': round(c['pn'], 3),
                             'la': round(c['la'], 3),
                             'flat_rms': round(c['flat_rms'], 4),
                             'flat_max': round(c['flat_max'], 4),
                             'ovl': round(c['ovl'], 4),
                             'areaA': round(c['areaA'], 2), 'areaB': round(c['areaB'], 2),
                             'meets_d_delta_criteria': int(c['meets_d_delta_criteria']),
                             'qualifying_dimer': int(c['qualifying_dimer']),
                             'lattice_shift': ' '.join(str(int(x)) for x in c['s']),
                             'core_i': c['i'], 'core_j': c['j']}
                        detail.append(d)
    # union of keys
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    keys = ['file', 'keep'] + [k for k in keys if k not in ('file', 'keep')]
    with open(os.path.join(OUT_DIR, 'exp_summary.csv'), 'w', newline='',
              encoding='utf-8-sig') as fp:
        w = csv.DictWriter(fp, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    dkeys = ['file', 'L', 'd', 'X', 'Y', 'slip', 'delta', 'pn', 'la',
             'flat_rms', 'flat_max', 'ovl', 'areaA', 'areaB', 'meets_d_delta_criteria',
             'qualifying_dimer', 'lattice_shift', 'core_i', 'core_j']
    with open(os.path.join(OUT_DIR, 'exp_contacts.csv'), 'w', newline='',
              encoding='utf-8-sig') as fp:
        w = csv.DictWriter(fp, fieldnames=dkeys)
        w.writeheader()
        for r in detail:
            w.writerow(r)
    print(f'wrote {len(rows)} summary rows, {len(detail)} contact rows')


if __name__ == '__main__':
    main()
