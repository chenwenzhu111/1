# -*- coding: utf-8 -*-
"""all statistics for v16 (lenient infinite-column hit, +-3 neighbour search, Top-10)"""
import json, collections, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
import numpy as np
ORDER = ['C-6-DI', 'C-5-DI', 'PDI', 'TDI', 'DCDI', 'ADI', 'β-NDI', 'NDI', 'TETDI']
R = RP.load_json('03_screening', 'full50.json')
TOP = [r for r in R if r['rank'] < 10]
G = {(r['core'], r['mol_idx'], r['rank'], r['sample']): r for r in RP.load_json('03_screening', 'rep_geom_hits.json')}
hits = [r for r in TOP if r['hit'] == 1]
mols = collections.defaultdict(int); allm = set()
for r in TOP:
    m = (r['core'], r['mol_idx']); allm.add(m)
    if r['hit']: mols[m] += 1
S = {'n_cif': len(TOP), 'n_mol': len(allm), 'hit_cif': len(hits),
     'hit_mol': sum(1 for m in allm if mols[m] > 0), 'avg': len(hits) / len(allm)}
S['magic_cif'] = sum(1 for r in TOP if r['cls'] in ('T', 'NT', 'mixed', 'finite'))
S['cls'] = dict(collections.Counter(r['cls'] for r in TOP))
S['strict_cif'] = sum(1 for r in TOP if r['cls'] in ('T', 'NT'))
S['strict_mol'] = len(set((r['core'], r['mol_idx']) for r in TOP if r['cls'] in ('T', 'NT')))
S['bins'] = [sum(1 for m in allm if mols[m] == k) for k in range(11)]
S['bins6'] = [sum(1 for m in allm if mols[m] == k) for k in range(6)] + [sum(1 for m in allm if mols[m] >= 6)]
S['mol_le2'] = sum(1 for m in allm if mols[m] <= 2)
S['mol_1_3'] = sum(1 for m in allm if 1 <= mols[m] <= 3)
S['mol_ge4'] = sum(1 for m in allm if mols[m] >= 4)
S['rank_rate'] = [round(100 * sum(1 for r in TOP if r['rank'] == k and r['hit']) / 2700, 1) for k in range(10)]
S['hit_by_decade'] = [sum(1 for r in R if a <= r['rank'] < a + 10 and r['hit']) for a in range(0, 50, 10)]
S['decade_rate'] = [round(100 * x / 27000, 1) for x in S['hit_by_decade']]
core = {}
for c in ORDER:
    hc = [r for r in hits if r['core'] == c]
    ms = [m for m in allm if m[0] == c]
    k = collections.Counter(r['cls'] for r in hc)
    core[c] = dict(n=len(ms), hit_cif=len(hc), cif_rate=round(100 * len(hc) / 3000, 1),
                   hit_mol=sum(1 for m in ms if mols[m] > 0), mol_rate=round(100 * sum(1 for m in ms if mols[m] > 0) / len(ms), 1),
                   avg=round(len(hc) / len(ms), 2), T=k['T'], NT=k['NT'], mixed=k['mixed'],
                   strict_share=round(100 * (k['T'] + k['NT']) / len(hc), 1),
                   bins6=[sum(1 for m in ms if min(mols[m], 6) == q) for q in range(6)] + [sum(1 for m in ms if mols[m] >= 6)],
                   ovl_med=round(float(np.median([r['rep']['ovl'] for r in hc if r['rep']])), 3))
S['core'] = core
# distributions of the representative dimer
def q(v):
    v = np.array([x for x in v if x is not None], float)
    return [round(float(np.median(v)), 3), round(float(np.percentile(v, 5)), 3), round(float(np.percentile(v, 95)), 3)]
D = {}
for k in ('d', 'delta', 'ovl'):
    D[k] = q([r['rep'][k] for r in hits])
for k in ('X', 'Y', 'slip'):
    D[k] = q([G[(r['core'], r['mol_idx'], r['rank'], r['sample'])][k] for r in hits])
S['dist'] = D
dd = np.array([r['rep']['delta'] for r in hits], float)
S['delta_ge_54.7'] = round(100 * float((dd >= 54.7356).mean()), 1)
S['delta_lt_50'] = round(100 * float((dd < 50).mean()), 1)
xx = np.array([G[(r['core'], r['mol_idx'], r['rank'], r['sample'])]['X'] for r in hits])
S['X_in_2.2_3.0'] = round(100 * float(((xx >= 2.2) & (xx <= 3.0)).mean()), 1)
S['period'] = dict(collections.Counter(G[(r['core'], r['mol_idx'], r['rank'], r['sample'])]['period'] for r in hits
                                      if r['cls'] == 'NT'))
S['period_T'] = dict(collections.Counter(G[(r['core'], r['mol_idx'], r['rank'], r['sample'])]['period'] for r in hits
                                        if r['cls'] == 'T'))
# funnel (CIF counts) per core
F = RP.load_json('03_screening', 'funnel.json')
ATT = {}
for c in ORDER + ['合计']:
    rows = [r for r in F if c == '合计' or r['core'] == c]
    ATT[c] = [sum(1 for r in rows if r['stages'][k] > 0) for k in range(6)]
S['attrition'] = ATT
# new hits from the wider search
S['n_magic_no_col'] = S['magic_cif']
S['finite_share'] = round(100 * S['cls']['finite'] / S['magic_cif'], 1)
# extra fields: CIFs with no contact at all, ovl-excluded summary, rank-50 rate
S['ovl_excluded'] = {'n': RP.load_json('03_screening', 'ovl_excluded.json')['n'],
                     'median_best_ovl': round(float(RP.load_json('03_screening', 'ovl_excluded.json')['median']), 3)}
S['rank50'] = [sum(1 for r in R if r['rank'] == 49 and r['hit']), round(100 * sum(1 for r in R if r['rank'] == 49 and r['hit']) / 2700, 1)]
S['attrition_cif0'] = sum(1 for r in F if r['stages'] and r['stages'][0] > 0)
json.dump(S, open(os.path.join(RP.out_dir('03_screening'), 'stats.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
print(json.dumps(S, ensure_ascii=False, indent=1)[:4000])
