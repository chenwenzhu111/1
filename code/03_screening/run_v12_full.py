# v12 full per-CIF screening: same production analyzer, d 3.2-3.6, delta 48-61, ovl >= 0.50, Top-10 list unchanged
import sys, os, csv, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multiprocessing import Pool
import analyze_magic_universal as A
A.OVL_MIN = 0.50
A.DELTA_RANGE = (48.0, 61.0)
COLS = ['core', 'rawcore', 'mol_idx', 'rank', 'sample', 'energy_eV', 'energy_source', 'has_qualifying_dimer', 'n_qualifying_dimers',
        'd', 'L', 'X', 'Y', 'slip', 'delta', 'la', 'ovl', 'areaA', 'areaB', 'nmol_core', 'core_n']


def job(r):
    f = RP.cif_path(r['rawcore'], r['mol_idx'], r['sample'], r['rank'])
    try:
        o = A.analyze(f)
    except Exception as e:
        o = {'has_qualifying_dimer': -1, 'err': repr(e)[:80]}
    g = lambda k, n=3: round(o[k], n) if o.get(k) is not None else ''
    return {'core': r['core'], 'rawcore': r['rawcore'], 'mol_idx': r['mol_idx'], 'rank': r['rank'], 'sample': r['sample'],
            'energy_eV': r['energy'], 'energy_source': r['source'], 'has_qualifying_dimer': o.get('has_qualifying_dimer', -1), 'n_qualifying_dimers': o.get('n_qualifying_dimers', ''),
            'd': g('d'), 'L': g('L'), 'X': g('X'), 'Y': g('Y'), 'slip': g('slip'), 'delta': g('delta', 2),
            'la': g('la', 2), 'ovl': g('ovl', 4), 'areaA': g('areaA', 1), 'areaB': g('areaB', 1),
            'nmol_core': o.get('nmol_core', ''), 'core_n': '/'.join(str(x) for x in o.get('core_n', []))}


if __name__ == '__main__':
    rows = list(csv.DictReader(open(RP.data_path('03_screening', 'top10_v9_ranked.csv'), encoding='utf-8-sig')))
    t0 = time.time()
    with Pool(16) as p:
        out = p.map(job, rows, chunksize=20)
    with open(os.path.join(RP.out_dir('03_screening'), 'magic_screen_v12_top10.csv'), 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=COLS)
        w.writeheader()
        w.writerows(out)
    print('done %d rows, hits %d, errors %d, %.0fs' % (len(out), sum(1 for x in out if x['has_qualifying_dimer'] == 1),
                                                       sum(1 for x in out if x['has_qualifying_dimer'] == -1), time.time() - t0))
