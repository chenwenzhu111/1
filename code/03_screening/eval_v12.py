# Fast v9 statistics from per-dimer table (dimers_all.csv) + v9 Top-10 list; also threshold sensitivity
import csv, collections, sys, json, gzip, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
TOP = RP.data_path('03_screening', 'top10_v9_ranked.csv')
DIM = RP.data_path('03_screening', 'dimers_all.csv.gz')
ORDER = ['C-6-DI', 'C-5-DI', 'PDI', 'TDI', 'DCDI', 'ADI', 'NDI', 'β-NDI', 'TETDI']
BASE = dict(dlo=3.2, dhi=3.6, alo=48, ahi=61, omin=0.50, pn=10, la=10, fr=0.15, fm=0.35)

dim = collections.defaultdict(list)
for r in csv.DictReader(gzip.open(DIM, 'rt', encoding='utf-8')):
    if r['d'] in ('', 'ERR'):
        continue
    dim[(r['rawcore'], r['mol_idx'], int(r['sample']))].append(
        tuple(float(r[k]) for k in ('d', 'delta', 'ovl', 'pn', 'la', 'flat_rms', 'flat_max')))
top = list(csv.DictReader(open(TOP, encoding='utf-8')))

def passing(L, p):
    return [x for x in L if x[3] < p['pn'] and x[4] < p['la'] and x[5] <= p['fr'] and x[6] <= p['fm']
            and p['dlo'] <= x[0] <= p['dhi'] and p['alo'] <= x[1] <= p['ahi'] and x[2] >= p['omin']]

def run(**kw):
    p = dict(BASE, **kw)
    per = collections.defaultdict(lambda: collections.Counter())
    hits = []; molscore = collections.Counter(); mols = set()
    for r in top:
        key = (r['rawcore'], r['mol_idx'], int(r['sample']))
        m = (r['core'], r['mol_idx']); mols.add(m)
        ok = passing(dim.get(key, []), p)
        if ok:
            molscore[m] += 1
            hits.append((r, max(ok, key=lambda x: x[2])))
    return p, hits, molscore, mols

def summary(hits, molscore, mols):
    core = {}
    for c in ORDER:
        ms = [m for m in mols if m[0] == c]
        bins = collections.Counter(min(molscore[m], 6) for m in ms)
        nh = sum(molscore[m] for m in ms)
        core[c] = dict(n=len(ms), hitcif=nh, hitmol=sum(1 for m in ms if molscore[m] > 0), avg=nh / len(ms),
                       bins=[bins.get(k, 0) for k in range(7)])
    tot = dict(n=len(mols), hitcif=len(hits), hitmol=sum(1 for m in mols if molscore[m] > 0))
    return core, tot

if __name__ == '__main__':
    p, hits, ms, mols = run()
    core, tot = summary(hits, ms, mols)
    print('CIF rows', len(top), 'molecules', tot['n'], 'hit CIF', tot['hitcif'], 'hit mol', tot['hitmol'])
    for c in ORDER:
        print(c, core[c])
    if '--sens' in sys.argv:
        tests = [('base', {}), ('ovl0.51', dict(omin=0.51)), ('ovl0.45', dict(omin=0.45)), ('ovl0.55', dict(omin=0.55)),
                 ('d3.68', dict(dhi=3.68)), ('d3.24-3.56', dict(dlo=3.24, dhi=3.56)),
                 ('delta49-60', dict(alo=49, ahi=60)), ('delta48', dict(alo=48)), ('delta51-58', dict(alo=51, ahi=58)),
                 ('pnla9', dict(pn=9, la=9)), ('pnla11', dict(pn=11, la=11)),
                 ('flat-10%', dict(fr=0.135, fm=0.315)), ('flat+10%', dict(fr=0.165, fm=0.385))]
        for name, kw in tests:
            _, h, m, mo = run(**kw); cc, t = summary(h, m, mo)
            print('SENS', name, t['hitcif'], t['hitmol'], ' '.join('%s:%.2f' % (c, cc[c]['avg']) for c in ORDER))
