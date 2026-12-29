# -*- coding: utf-8 -*-
import json, csv, collections, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
import numpy as np
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys_rows = list(csv.DictReader(open(RP.data_path('03_screening', 'magic_screen_top10.csv'), encoding='utf-8-sig')))
names = ['Baseline', 'ovl −10% (0.45)', 'ovl +10% (0.55)', 'd half-width −10% (3.22–3.58 Å)',
         'd half-width +10% (3.18–3.62 Å)', 'd upper bound 3.68 Å', 'δ half-width −10% (48.65°–60.35°)',
         'δ half-width +10% (47.35°–61.65°)', 'δ lower bound 50°', 'δ lower bound 46°',
         'δ upper bound 59°', 'Residual coupling on both sides ≤10% (δ=50.8°–58.9°)',
         'Residual coupling on both sides ≤20% (δ=46.9°–63.4°)', 'pn, la −10% (9°)', 'pn, la +10% (11°)',
         'flat −10% (0.135/0.315 Å)', 'flat +10% (0.165/0.385 Å)']
ORDER = ['C-6-DI', 'C-5-DI', 'PDI', 'TDI', 'DCDI', 'ADI', 'β-NDI', 'NDI', 'TETDI']
res = []
for k, nm in enumerate(names):
    h = RP.load_json('03_screening', 'sens', 'sens_%02d.json' % k)
    mols = collections.Counter(); allm = set()
    for r, v in zip(sys_rows, h):
        m = (r['core'], r['mol_idx']); allm.add(m)
        if v: mols[m] += 1
    cif = sum(h)
    hm = sum(1 for m in allm if mols[m] > 0)
    avg = {c: sum(mols[m] for m in allm if m[0] == c) / 300 for c in ORDER}
    res.append(dict(perturbation=nm, hit_cifs=cif, hit_rate_pct=round(100 * cif / 27000, 1),
                    hit_molecules=hm, mean_hits_per_molecule=avg,
                    core_order=' > '.join(sorted(ORDER, key=lambda c: -avg[c]))))
base = res[0]


def rank(a):
    a = np.array(a); o = a.argsort().argsort()
    return o


for r in res:
    r['relative_hit_cif_pct'] = round(100 * (r['hit_cifs'] - base['hit_cifs']) / base['hit_cifs'], 1)
    r['relative_hit_molecule_pct'] = round(100 * (r['hit_molecules'] - base['hit_molecules']) / base['hit_molecules'], 1)
    r['spearman_rho'] = round(float(np.corrcoef(rank([base['mean_hits_per_molecule'][c] for c in ORDER]),
                                               rank([r['mean_hits_per_molecule'][c] for c in ORDER]))[0, 1]), 3)
# Top-n variants from full50.json
R = RP.load_json('03_screening', 'full50.json')
for nm, lim in (('Top-5', 5), ('Top-20', 20), ('All 50', 50)):
    sub = [r for r in R if r['rank'] < lim]
    mols = collections.Counter(); allm = set()
    for r in sub:
        m = (r['core'], r['mol_idx']); allm.add(m)
        if r['pmas']: mols[m] += 1
    cif = sum(1 for r in sub if r['pmas'])
    avg = {c: sum(mols[m] for m in allm if m[0] == c) / 300 for c in ORDER}
    d = dict(perturbation=nm, hit_cifs=cif, hit_rate_pct=round(100 * cif / (2700 * lim), 1),
             hit_molecules=sum(1 for m in allm if mols[m] > 0), mean_hits_per_molecule=avg,
             core_order=' > '.join(sorted(ORDER, key=lambda c: -avg[c])))
    d['relative_hit_cif_pct'] = round(100 * (cif - base['hit_cifs']) / base['hit_cifs'], 1)
    d['relative_hit_molecule_pct'] = round(100 * (d['hit_molecules'] - base['hit_molecules']) / base['hit_molecules'], 1)
    d['spearman_rho'] = round(float(np.corrcoef(rank([base['mean_hits_per_molecule'][c] for c in ORDER]),
                                               rank([d['mean_hits_per_molecule'][c] for c in ORDER]))[0, 1]), 3)
    res.append(d)
json.dump(res, open(os.path.join(RP.out_dir('03_screening'), 'sensitivity.json'), 'w', encoding='utf-8'),
          ensure_ascii=False, indent=1)
for r in res:
    print('%-40s %6d %5.1f%% %5d %+6.1f %+6.1f %.3f  %s' % (
        r['perturbation'], r['hit_cifs'], r['hit_rate_pct'], r['hit_molecules'],
        r['relative_hit_cif_pct'], r['relative_hit_molecule_pct'], r['spearman_rho'], r['core_order']))
