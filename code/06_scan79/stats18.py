import json, numpy as np
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
R = json.load(open(RP.data_path('06_scan79', 'scan79_all.json'), encoding='utf-8'))
cores = ['PDI', 'C-6-DI', 'C-5-DI', 'DCDI', 'ADI', 'β-NDI', 'NDI', 'TETDI', 'TDI']
inw = lambda r: 48 <= r['delta'] <= 61
med = np.median
print('%-7s %5s | %6s %6s %5s | %5s %5s %5s | %5s %5s %5s | %7s %7s %5s' % ('core', 'n', 'k2in', 'k2out', 'rat', 'thin', 'thout', 'rat', 'tein', 'teout', 'rat', 'Ein', 'Eout', 'rat'))
agg = {}
for c in cores:
    g = [r for r in R if r['core'] == c]
    I = [r for r in g if inw(r)]; O = [r for r in g if not inw(r)]
    f = lambda S, k: med([abs(r[k]) if k in ('th_meV', 'te_meV') else r[k] for r in S])
    row = dict(kappa2=(f(I, 'kappa2'), f(O, 'kappa2')), th=(f(I, 'th_meV'), f(O, 'th_meV')),
               te=(f(I, 'te_meV'), f(O, 'te_meV')), E=(f(I, 'Eint_kJmol'), f(O, 'Eint_kJmol')))
    agg[c] = row
    print('%-7s %2d/%2d | %6.3f %6.3f %5.1f | %5.0f %5.0f %5.2f | %5.0f %5.0f %5.2f | %7.1f %7.1f %5.2f' % (
        c, len(I), len(O), row['kappa2'][0], row['kappa2'][1], row['kappa2'][1] / row['kappa2'][0],
        row['th'][0], row['th'][1], row['th'][0] / row['th'][1],
        row['te'][0], row['te'][1], row['te'][0] / row['te'][1],
        row['E'][0], row['E'][1], row['E'][0] / row['E'][1]))
I = [r for r in R if inw(r)]; O = [r for r in R if not inw(r)]
print('n in/out', len(I), len(O))
for k in ('kappa2', 'th_meV', 'te_meV', 'Eint_kJmol'):
    v = lambda S: [abs(r[k]) if k in ('th_meV', 'te_meV') else r[k] for r in S]
    print(k, 'in min/max %.3f %.3f' % (min(v(I)), max(v(I))), 'out min/max %.3f %.3f' % (min(v(O)), max(v(O))))
# joint criteria
for lab, cond in [('th>60', lambda r: abs(r['th_meV']) > 60), ('te>60', lambda r: abs(r['te_meV']) > 60),
                  ('max>60', lambda r: max(abs(r['th_meV']), abs(r['te_meV'])) > 60),
                  ('both>60', lambda r: min(abs(r['th_meV']), abs(r['te_meV'])) > 60),
                  ('th>50', lambda r: abs(r['th_meV']) > 50),
                  ('max>100', lambda r: max(abs(r['th_meV']), abs(r['te_meV'])) > 100)]:
    a = sum(1 for r in I if r['kappa2'] < 0.05 and cond(r)); b = sum(1 for r in O if r['kappa2'] < 0.05 and cond(r))
    c_ = sum(1 for r in I if cond(r)); d_ = sum(1 for r in O if cond(r))
    print('%-8s joint in %d/%d out %d/%d | cond alone in %d out %d' % (lab, a, len(I), b, len(O), c_, d_))
# E_int relative to molecule's best (most negative) dimer
for c in cores:
    g = [r for r in R if r['core'] == c]; emin = min(r['Eint_kJmol'] for r in g)
    print(c, 'in rel', ['%.2f' % (r['Eint_kJmol'] / emin) for r in g if inw(r)],
          'out rel', ['%.2f' % (r['Eint_kJmol'] / emin) for r in g if not inw(r)])
rat_in = [r['Eint_kJmol'] / med([q['Eint_kJmol'] for q in R if q['core'] == r['core'] and not inw(q)]) for r in I]
print('in-window E / out median: min %.2f max %.2f median %.2f' % (min(rat_in), max(rat_in), med(rat_in)))
for r in R:
    if r['delta'] > 80 or r['Eint_kJmol'] > -50:
        print('wide', r['name'], '%.1f' % r['delta'], 'd=%.2f' % r['d'], 'ovl=%.2f' % r['ovl'],
              'kappa2=%.3f' % r['kappa2'], 'th=%.0f te=%.0f E=%.1f' % (r['th_meV'], r['te_meV'], r['Eint_kJmol']))
# small slip side
S = [r for r in R if r['delta'] < 48]
print('small-slip', len(S), sorted('%.0f' % abs(r['th_meV']) for r in S), sorted('%.0f' % abs(r['te_meV']) for r in S))
json.dump(R, open(os.path.join(RP.out_dir('06_scan79'), 'scan18.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
