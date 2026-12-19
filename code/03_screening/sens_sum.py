# -*- coding: utf-8 -*-
import json, csv, collections, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
import numpy as np
sys_rows = list(csv.DictReader(open(RP.data_path('03_screening', 'magic_screen_top10.csv'), encoding='utf-8-sig')))
names = ['基准', 'ovl −10%（0.45）', 'ovl +10%（0.55）', 'd 半宽 −10%（3.22—3.58 Å）', 'd 半宽 +10%（3.18—3.62 Å）',
         'd 上界 3.68 Å', 'δ 半宽 −10%（48.65°—60.35°）', 'δ 半宽 +10%（47.35°—61.65°）', 'δ 下界 50°', 'δ 下界 46°',
         'δ 上界 59°', '两侧残余耦合均 ≤10%（δ=50.8°—58.9°）', '两侧残余耦合均 ≤20%（δ=46.9°—63.4°）',
         'pn、la −10%（9°）', 'pn、la +10%（11°）', 'flat −10%（0.135/0.315 Å）', 'flat +10%（0.165/0.385 Å）']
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
    res.append(dict(name=nm, hit_cif=cif, cif_rate=round(100 * cif / 27000, 1), hit_mol=hm, avg=avg,
                    order=' > '.join(sorted(ORDER, key=lambda c: -avg[c]))))
base = res[0]
def rank(a):
    a = np.array(a); o = a.argsort().argsort()
    return o
for r in res:
    r['dcif'] = round(100 * (r['hit_cif'] - base['hit_cif']) / base['hit_cif'], 1)
    r['dmol'] = round(100 * (r['hit_mol'] - base['hit_mol']) / base['hit_mol'], 1)
    r['rho'] = round(float(np.corrcoef(rank([base['avg'][c] for c in ORDER]), rank([r['avg'][c] for c in ORDER]))[0, 1]), 3)
# Top-n variants from full50.json
R = RP.load_json('03_screening', 'full50.json')
for nm, lim in (('Top-5', 5), ('Top-20', 20), ('全部 50 个', 50)):
    sub = [r for r in R if r['rank'] < lim]
    mols = collections.Counter(); allm = set()
    for r in sub:
        m = (r['core'], r['mol_idx']); allm.add(m)
        if r['hit']: mols[m] += 1
    cif = sum(1 for r in sub if r['hit'])
    avg = {c: sum(mols[m] for m in allm if m[0] == c) / 300 for c in ORDER}
    d = dict(name=nm, hit_cif=cif, cif_rate=round(100 * cif / (2700 * lim), 1),
             hit_mol=sum(1 for m in allm if mols[m] > 0), avg=avg, order=' > '.join(sorted(ORDER, key=lambda c: -avg[c])))
    d['dcif'] = round(100 * (cif - base['hit_cif']) / base['hit_cif'], 1)
    d['dmol'] = round(100 * (d['hit_mol'] - base['hit_mol']) / base['hit_mol'], 1)
    d['rho'] = round(float(np.corrcoef(rank([base['avg'][c] for c in ORDER]), rank([d['avg'][c] for c in ORDER]))[0, 1]), 3)
    res.append(d)
json.dump(res, open(os.path.join(RP.out_dir('03_screening'), 'sens.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
for r in res:
    print('%-40s %6d %5.1f%% %5d %+6.1f %+6.1f %.3f  %s' % (r['name'], r['hit_cif'], r['cif_rate'], r['hit_mol'], r['dcif'], r['dmol'], r['rho'], r['order']))
