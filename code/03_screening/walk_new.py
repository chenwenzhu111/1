# -*- coding: utf-8 -*-
import sys, os, json, collections
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import extend as E, walk_check as W
R = RP.load_json('03_screening', 'full50.json')
elig = [r for r in R if r['rank'] < 10 and r.get('pmas') == 1]
conf = collections.Counter(); dis = []; br = 0
for n, r in enumerate(elig):
    path = E.cif_path(dict(rawcore=r['rawcore'], mol_idx=r['mol_idx'], sample=r['sample']))
    Wr = W.classify(path)
    best = 'all_magic_cycle' if any(w['kind'] == 'all_magic_cycle' for w in Wr) else \
        'ordinary_contact_cycle' if any(w['kind'] == 'ordinary_contact_cycle' for w in Wr) else 'finite'
    g = 'all_magic_cycle' if r['stack_class'] in ('self_loop', 'multi_molecule_cycle') else r['stack_class']
    conf[(g, best)] += 1
    br += any(w['branch'] for w in Wr)
    if g != best:
        dis.append(dict(core=r['core'], mol=r['mol_idx'], rank=r['rank'], sample=r['sample'], graph_class=g, walk_class=best))
    if n % 1000 == 0:
        print(n, flush=True)
for k, v in sorted(conf.items()):
    print('graph %-9s walk %-9s %5d' % (k[0], k[1], v))
n = sum(conf.values()); a = sum(v for k, v in conf.items() if k[0] == k[1])
print('agreement %d / %d = %.2f%%, branching %d, disagreements %d' % (a, n, 100 * a / n, br, len(dis)))
json.dump(dis, open(os.path.join(RP.out_dir('03_screening'), 'walk_disagree.json'), 'w', encoding='utf-8'), ensure_ascii=False)
