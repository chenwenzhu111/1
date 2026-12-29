# -*- coding: utf-8 -*-
"""sensitivity of the infinite-column hit count to the criteria (Top-10, +-3 search)"""
import sys, os, json, csv, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import extend as E
A = E.A

CFG = [
    ('Baseline', {}),
    ('ovl −10% (0.45)', dict(OVL_MIN=0.45)),
    ('ovl +10% (0.55)', dict(OVL_MIN=0.55)),
    ('d half-width −10% (3.22–3.58 Å)', dict(D=(3.22, 3.58))),
    ('d half-width +10% (3.18–3.62 Å)', dict(D=(3.18, 3.62))),
    ('d upper bound 3.68 Å', dict(D=(3.2, 3.68))),
    ('δ half-width −10% (48.65°–60.35°)', dict(DELTA=(48.65, 60.35))),
    ('δ half-width +10% (47.35°–61.65°)', dict(DELTA=(47.35, 61.65))),
    ('δ lower bound 50°', dict(DELTA=(50.0, 61.0))),
    ('δ lower bound 46°', dict(DELTA=(46.0, 61.0))),
    ('δ upper bound 59°', dict(DELTA=(48.0, 59.0))),
    ('Residual coupling on both sides ≤10% (δ=50.8°–58.9°)', dict(DELTA=(50.8, 58.9))),
    ('Residual coupling on both sides ≤20% (δ=46.9°–63.4°)', dict(DELTA=(46.9, 63.4))),
    ('pn, la −10% (9°)', dict(PAR=9.0)),
    ('pn, la +10% (11°)', dict(PAR=11.0)),
    ('flat −10% (0.135/0.315 Å)', dict(FLAT=(0.135, 0.315))),
    ('flat +10% (0.165/0.385 Å)', dict(FLAT=(0.165, 0.385))),
]


def apply(c):
    A.OVL_MIN = c.get('OVL_MIN', 0.50)
    A.D_RANGE = c.get('D', (3.2, 3.6))
    A.DELTA_RANGE = c.get('DELTA', (48.0, 61.0))
    A.PAR_TOL = c.get('PAR', 10.0)
    A.LA_TOL = c.get('PAR', 10.0)
    A.FLAT_RMS_TOL, A.FLAT_MAX_TOL = c.get('FLAT', (0.15, 0.35))


def job(r):
    try:
        o, _ = E.analyse(E.cif_path(r))
        return int(o.get('stack_class') in ('self_loop', 'multi_molecule_cycle', 'ordinary_contact_cycle'))
    except Exception:
        return 0


def init(c):
    apply(c)


if __name__ == '__main__':
    from multiprocessing import Pool
    k = int(sys.argv[1])
    name, c = CFG[k]
    rows = list(csv.DictReader(open(RP.data_path('03_screening', 'magic_screen_top10.csv'), encoding='utf-8-sig')))
    t0 = time.time()
    with Pool(20, initializer=init, initargs=(c,)) as p:
        res = p.map(job, rows, chunksize=50)
    json.dump(res, open(os.path.join(RP.out_dir('03_screening', 'sens'), 'sens_%02d.json' % k), 'w'))
    print('%02d %s hit %d in %.0f s' % (k, name, sum(res), time.time() - t0))
