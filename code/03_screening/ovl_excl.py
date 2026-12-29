# -*- coding: utf-8 -*-
"""CIFs that pass d and delta but fail ovl: how many, and the best ovl among their d+delta-passing dimers"""
import sys, os, json, csv, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import extend as E
A = E.A


def job(r):
    try:
        cell, M, mols, info, bad = E.molinfo(E.cif_path(r))
        if len(info) < 1:
            return None
        C = E.contacts(info, M)
        c = [x for x in C if x['pn'] < A.PAR_TOL and x['la'] < A.LA_TOL and x['flat_rms'] <= A.FLAT_RMS_TOL
             and x['flat_max'] <= A.FLAT_MAX_TOL and A.D_RANGE[0] <= x['perp'] <= A.D_RANGE[1]
             and A.DELTA_RANGE[0] <= x['delta'] <= A.DELTA_RANGE[1]]
        if not c:
            return None
        best = max((x['ovl'] for x in c if x['ovl'] is not None), default=None)
        return best
    except Exception:
        return None


if __name__ == '__main__':
    from multiprocessing import Pool
    F = RP.load_json('03_screening', 'funnel.json')
    keep = [(i, r) for i, r in enumerate(F) if r['stage_contact_counts'] and r['stage_contact_counts'][4] > 0 and r['stage_contact_counts'][5] == 0]
    rows = list(csv.DictReader(open(RP.data_path('03_screening', 'magic_screen_top10.csv'), encoding='utf-8-sig')))
    sel = [rows[i] for i, r in keep]
    with Pool(20) as p:
        res = p.map(job, sel, chunksize=20)
    v = [x for x in res if x is not None and x >= 0]
    print('n', len(sel), 'with ovl', len(v), 'median best ovl %.3f' % np.median(v), 'max %.3f' % max(v))
    json.dump(dict(n_cifs_passing_d_delta=len(sel), n_cifs_with_qualifying_dimer=len(v),
                   median_best_ovl=float(np.median(v)), max_best_ovl=float(max(v))),
              open(os.path.join(RP.out_dir('03_screening'), 'ovl_excl.json'), 'w'))
