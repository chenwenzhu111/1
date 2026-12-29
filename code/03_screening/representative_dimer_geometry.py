# -*- coding: utf-8 -*-
"""X/Y/slip and column period for the representative dimer of every hit CIF"""
import sys, os, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import extend as E


def job(r):
    info = None
    try:
        cell, M, mols, info, bad = E.molinfo(E.cif_path(dict(rawcore=r['rawcore'], mol_idx=r['mol_idx'], sample=r['sample'])))
        b = r['representative_dimer']
        i, j, s = b['i'], b['j'], np.array(b['s'], int)
        dc = info[j]['c'] + s @ M - info[i]['c']
        return dict(core=r['core'], mol_idx=r['mol_idx'], rank=r['rank'], sample=r['sample'], stack_class=r['stack_class'],
                    X=abs(float(dc @ info[i]['long'])), Y=abs(float(dc @ info[i]['short'])),
                    slip=float(np.linalg.norm(dc - (dc @ info[i]['n']) * info[i]['n'])),
                    column_slip_angle=b['column_slip_angle'], stack_period=b['stack_period'], ovl=b['ovl'], d=b['d'], delta=b['delta'])
    except Exception as e:
        return dict(core=r['core'], mol_idx=r['mol_idx'], rank=r['rank'], sample=r['sample'], err=repr(e)[:60])


if __name__ == '__main__':
    from multiprocessing import Pool
    R = [r for r in RP.load_json('03_screening', 'full50.json') if r['rank'] < 10 and r['pmas'] == 1]
    print(len(R))
    t0 = time.time()
    with Pool(20) as p:
        res = p.map(job, R, chunksize=20)
    json.dump(res, open(os.path.join(RP.out_dir('03_screening'), 'representative_dimer_geometry.json'), 'w', encoding='utf-8'))
    print('done in %.0f s err %d' % (time.time() - t0, sum(1 for r in res if 'err' in r)))
