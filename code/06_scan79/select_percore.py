# Per-core selection of predicted dimers for the performance discussion (user design, 2026-12-04):
# top-3 cores by mean hit count (v12: C-6-DI 3.56, C-5-DI 3.47, PDI 3.23); samples are only compared within a core.
# Stage 1: 10 dimers per core = 5 |D| strata x 2 sides (J: D<0, H: D>0), D = delta - 54.7356 deg.
# Rule inside a stratum: (d, ovl) closest to the core's pool medians; distinct molecules; no use of UMA rank or substituent.
import csv, collections, math, json, statistics, gzip, os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
TH0 = math.degrees(math.acos(1 / math.sqrt(3)))
CORES = ['C-6-DI', 'C-5-DI', 'PDI']
EDGES = [0.0, 1.5, 3.5, 6.0, 9.0, 15.0]
top = list(csv.DictReader(open(RP.data_path('03_screening', 'top10_v9_ranked.csv'), encoding='utf-8-sig')))
dim = collections.defaultdict(list)
for r in csv.DictReader(gzip.open(RP.data_path('03_screening', 'dimers_all.csv.gz'), 'rt', encoding='utf-8')):
    if r['d'] in ('', 'ERR'):
        continue
    dim[(r['rawcore'], r['mol_idx'], r['sample'])].append(tuple(float(r[k]) for k in ('d', 'delta', 'ovl', 'pn', 'la', 'flat_rms', 'flat_max')))
pool = collections.defaultdict(list)
for r in top:
    if r['core'] not in CORES:
        continue
    L = [x for x in dim.get((r['rawcore'], r['mol_idx'], r['sample']), [])
         if x[3] < 10 and x[4] < 10 and x[5] <= 0.15 and x[6] <= 0.35 and 3.2 <= x[0] <= 3.6 and x[2] >= 0.50]
    if not L:
        continue
    b = max(L, key=lambda x: x[2])
    pool[r['core']].append(dict(core=r['core'], rawcore=r['rawcore'], mol_idx=r['mol_idx'], rank=int(r['rank']) + 1, sample=r['sample'],
                                d=b[0], delta=b[1], ovl=b[2], delta_offset_deg=b[1] - TH0, flat_rms=b[5]))
sel = []
summary = {}
for c in CORES:
    P = pool[c]
    d0 = statistics.median(p['d'] for p in P); o0 = statistics.median(p['ovl'] for p in P)
    summary[c] = dict(pool=len(P), pool_in_window=sum(1 for p in P if 48 <= p['delta'] <= 61), d0=round(d0, 3), ovl0=round(o0, 3))
    key = lambda p: ((p['d'] - d0) / 0.10) ** 2 + ((p['ovl'] - o0) / 0.08) ** 2
    used = set()
    for k in range(5):
        for sg, side in ((-1, 'J'), (1, 'H')):
            C = [p for p in P if EDGES[k] <= abs(p['delta_offset_deg']) < EDGES[k + 1] and (p['delta_offset_deg'] > 0) == (sg > 0) and p['mol_idx'] not in used]
            if not C:
                print('EMPTY', c, k, side); continue
            C.sort(key=key)
            q = dict(C[0], stratum='%.1f-%.1f' % (EDGES[k], EDGES[k + 1]), side=side)
            used.add(q['mol_idx']); sel.append(q)
print(json.dumps(summary, ensure_ascii=False, indent=1))
sel.sort(key=lambda p: (CORES.index(p['core']), abs(p['delta_offset_deg'])))
for i, p in enumerate(sel):
    p['tag'] = '%s_%s%s' % (p['rawcore'], p['mol_idx'], p['sample'].zfill(2))
    print('%2d %-6s %-12s %s %s/%s rank%2d d %.3f delta %6.2f D %+6.2f ovl %.3f flat %.3f' % (
        i + 1, p['core'], p['stratum'], p['side'], p['mol_idx'], p['sample'], p['rank'], p['d'], p['delta'], p['delta_offset_deg'], p['ovl'], p['flat_rms']))
w = csv.DictWriter(open(os.path.join(RP.out_dir('06_scan79'), 'select_percore.csv'), 'w', newline='', encoding='utf-8-sig'), fieldnames=list(sel[0].keys()))
w.writeheader(); w.writerows(sel)
json.dump(summary, open(os.path.join(RP.out_dir('06_scan79'), 'select_percore_summary.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
