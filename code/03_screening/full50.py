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
    ok = [c for c in cs if c['stack_class'] in ('self_loop', 'multi_molecule_cycle') and c['column_slip_in_window']] or [c for c in cs if c['stack_class'] in ('self_loop', 'multi_molecule_cycle')] or \
         [c for c in cs if c['stack_class'] == 'ordinary_contact_cycle']
    if not ok:
        return None
    c = max(ok, key=lambda x: (x['ovl'] if x['ovl'] is not None else -1))
    return dict(stack_class=c['stack_class'], delta=c['delta'], d=c['d'], ovl=c['ovl'],
                column_slip_angle=c['column_slip_angle'], stack_period=c['stack_period'],
                column_slip_in_window=c['column_slip_in_window'], i=c['i'], j=c['j'], s=c['s'])


def job(r):
    try:
        o, _ = E.analyse(E.cif_path(dict(rawcore=r['rawcore'], mol_idx=r['mol_idx'], sample=r['sample'])))
    except Exception as e:
        o = {'err': repr(e)[:80]}
    b = best(o.get('contacts', [])) if 'contacts' in o else None
    return dict(core=r['core'], rawcore=r['rawcore'], mol_idx=r['mol_idx'], rank=int(r['rank']), sample=int(r['sample']),
                nmol=o.get('nmol'), nmol_core=o.get('nmol_core'), bad=o.get('bad'),
                n_qualifying_contacts_baseline=o.get('n_qualifying_contacts_baseline'),
                n_qualifying_contacts_full=o.get('n_qualifying_contacts_full'),
                n_qualifying_contacts_missed=o.get('n_qualifying_contacts_missed'),
                stack_class=o.get('stack_class'), all_magic_cycle=o.get('all_magic_cycle'), all_magic_cycle_in_window=o.get('all_magic_cycle_in_window'),
                pmas=int(o.get('stack_class') in ('self_loop', 'multi_molecule_cycle', 'ordinary_contact_cycle')),
                representative_dimer=b, err=o.get('err'))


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
