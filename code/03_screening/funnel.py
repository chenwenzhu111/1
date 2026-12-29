# -*- coding: utf-8 -*-
"""per-CIF funnel under +-3 enumeration: how many CIFs still have >=1 dimer after each cumulative criterion"""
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
            return dict(core=r['core'], mol_idx=r['mol_idx'], rank=int(r['rank']), sample=int(r['sample']), stage_contact_counts=[0] * 6)
        C = E.contacts(info, M)
        st = [len(C)]
        cur = [c for c in C if c['pn'] < A.PAR_TOL and c['la'] < A.LA_TOL]
        st.append(len(cur))
        cur = [c for c in cur if c['flat_rms'] <= A.FLAT_RMS_TOL and c['flat_max'] <= A.FLAT_MAX_TOL]
        st.append(len(cur))
        cur = [c for c in cur if A.D_RANGE[0] <= c['perp'] <= A.D_RANGE[1]]
        st.append(len(cur))
        cur = [c for c in cur if A.DELTA_RANGE[0] <= c['delta'] <= A.DELTA_RANGE[1]]
        st.append(len(cur))
        cur = [c for c in cur if c['ovl'] is not None and c['ovl'] >= A.OVL_MIN]
        st.append(len(cur))
    except Exception as e:
        return dict(core=r['core'], mol_idx=r['mol_idx'], rank=int(r['rank']), sample=int(r['sample']), stage_contact_counts=None, err=repr(e)[:60])
    return dict(core=r['core'], mol_idx=r['mol_idx'], rank=int(r['rank']), sample=int(r['sample']), stage_contact_counts=st)


if __name__ == '__main__':
    from multiprocessing import Pool
    rows = list(csv.DictReader(open(RP.data_path('03_screening', 'magic_screen_top10.csv'), encoding='utf-8-sig')))
    t0 = time.time()
    with Pool(20) as p:
        res = p.map(job, rows, chunksize=50)
    json.dump(res, open(os.path.join(RP.out_dir('03_screening'), 'funnel.json'), 'w', encoding='utf-8'))
    print('done %d in %.0f s err %d' % (len(res), time.time() - t0, sum(1 for r in res if r.get('err'))))
