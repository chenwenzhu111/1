# v9 energy ranking: original UMA energies where finite, task-omc re-computation where the original was inf.
# Reads the Clari batch output root (CLARI_OUT, default data/02_csp_uma/clari_runs) and the optional omc re-rank
# results (data/02_csp_uma/uma_omc or output/02_csp_uma/uma_omc, written by omc_rerank.py).
# Output: output/02_csp_uma/top10_v9.csv (one row per selected CIF).
import csv, os, math, sys, collections
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP

R = RP.clari_out_dir()
OMC = [RP.data_path('02_csp_uma', 'uma_omc'), os.path.join(RP.OUT, '02_csp_uma', 'uma_omc')]
CORES = ['5DI', 'ADI', 'NDI', 'NDI2', 'TDI', 'TDI2', 'bNDI', 'bPDI', 'cTDI']
LABEL = {'5DI': 'DCDI', 'ADI': 'ADI', 'NDI': 'β-NDI', 'NDI2': 'NDI', 'TDI': 'C-6-DI',
         'TDI2': 'C-5-DI', 'bNDI': 'TETDI', 'bPDI': 'PDI', 'cTDI': 'TDI'}
TOP = 10

def load_omc(rc, idx):
    out = {}
    for d in OMC:
        p = f'{d}/{rc}/{idx}/energies.csv'
        if os.path.exists(p):
            for r in csv.DictReader(open(p)):
                e = float(r['energies'])
                if math.isfinite(e):
                    out[int(r['sample_idx'])] = e
    return out

rows, log = [], collections.Counter()
missing = []
for rc in CORES:
    for idx in sorted(x for x in os.listdir(f'{R}/{rc}') if x.isdigit()):
        orig = {int(r['sample_idx']): float(r['energies']) for r in csv.DictReader(open(f'{R}/{rc}/{idx}/energies.csv'))}
        fin = {s: e for s, e in orig.items() if math.isfinite(e)}
        E, src = dict(fin), {s: 'orig' for s in fin}
        if len(fin) < len(orig):
            om = load_omc(rc, idx)
            for s in orig:
                if s not in fin and s in om:
                    E[s] = om[s]; src[s] = 'omc'
            nmiss = len(orig) - len(E)
            if nmiss:
                missing.append((rc, idx, nmiss))
            log['all_inf' if not fin else 'partial'] += 1
        else:
            log['finite'] += 1
        order = sorted(E, key=E.get)[:TOP]
        for k, s in enumerate(order):
            rows.append([LABEL[rc], rc, idx, k, s, '%.6f' % E[s], src[s]])
out = RP.out_dir('02_csp_uma')
with open(os.path.join(out, 'top10_v9.csv'), 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f); w.writerow(['core', 'rawcore', 'mol_idx', 'rank', 'sample', 'energy', 'source'])
    w.writerows(rows)
print(dict(log), 'rows', len(rows), 'molecules with still-missing energies', len(missing), missing[:5])
