import sys, os, csv, time, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compack as C
from multiprocessing import Pool
R = RP.cif_root()
def job(t):
    exp, idx, s = t
    try:
        r = C.compare(exp if os.path.exists(exp) else RP.data_path('04_experimental', 'cifs', exp + '.cif'),
                      RP.cif_path('bPDI', idx, s))
    except Exception as e:
        r = {'err': repr(e)[:100]}
    return exp, idx, s, r
if __name__ == '__main__':
    pairs = json.loads(sys.argv[1]); out = sys.argv[2]
    tasks = [(e, i, s) for e, i in pairs for s in range(50)]
    t0 = time.time()
    with Pool(12) as p:
        res = p.map(job, tasks, chunksize=2)
    with open(out, 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['exp_cif', 'mol_idx', 'sample', 'rmsd15', 'n_within_2A', 'per_molecule_median_deviation_A', 'per_molecule_max_deviation_A', 'mirror_sign', 'error'])
        for e, i, s, r in res:
            if r is None: w.writerow([e, i, s, '', '', '', '', '', 'no-iso'])
            elif 'err' in r: w.writerow([e, i, s, '', '', '', '', '', r['err']])
            else: w.writerow([e, i, s, '%.3f' % r['rmsd15'], r['n_within_2A'], '%.3f' % r['per_molecule_median_deviation_A'], '%.3f' % r['per_molecule_max_deviation_A'], r['mirror_sign'], ''])
    print('done %.0fs' % (time.time() - t0))
