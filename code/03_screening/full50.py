# -*- coding: utf-8 -*-
"""full 50-candidate run under the infinite-column criterion; lean records"""
import sys, os, json, csv, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import extend as E


def best(cs):
    """representative dimer: prefer contacts on an infinite strict column, then mixed, then nothing"""
    ok = [c for c in cs if c['kind'] in ('T', 'NT') and c['col_ok']] or [c for c in cs if c['kind'] in ('T', 'NT')] or \
         [c for c in cs if c['kind'] == 'mixed']
    if not ok:
        return None
    c = max(ok, key=lambda x: (x['ovl'] if x['ovl'] is not None else -1))
    return dict(kind=c['kind'], delta=c['delta'], d=c['d'], ovl=c['ovl'], dcol=c['dcol'], period=c['period'],
                col_ok=c['col_ok'], i=c['i'], j=c['j'], s=c['s'])


def job(r):
    try:
        o, _ = E.analyse(E.cif_path(dict(rawcore=r['rawcore'], mol_idx=r['idx'], sample=r['sample'])))
    except Exception as e:
        o = {'err': repr(e)[:80]}
    b = best(o.get('contacts', [])) if 'contacts' in o else None
    return dict(core=r['core'], rawcore=r['rawcore'], mol_idx=r['idx'], rank=int(r['rank']), sample=int(r['sample']),
                nmol=o.get('nmol'), nmol_core=o.get('nmol_core'), bad=o.get('bad'),
                n_magic_orig=o.get('n_magic_orig'), n_magic_full=o.get('n_magic_full'), missed=o.get('missed'),
                cls=o.get('cls'), strict=o.get('strict'), strict_col=o.get('strict_col'),
                hit=int(o.get('cls') in ('T', 'NT', 'mixed')), rep=b, err=o.get('err'))


if __name__ == '__main__':
    from multiprocessing import Pool
    rows = list(csv.DictReader(open(RP.data_path('03_screening', 'rank_all50_v9.csv'), encoding='utf-8-sig')))
    if len(sys.argv) > 1:
        rows = rows[:int(sys.argv[1])]
    t0 = time.time()
    with Pool(20) as p:
        res = p.map(job, rows, chunksize=200)
    json.dump(res, open(os.path.join(RP.out_dir('03_screening'), 'full50.json'), 'w', encoding='utf-8'))
    print('done %d in %.0f s err %d' % (len(res), time.time() - t0, sum(1 for r in res if r.get('err'))))
