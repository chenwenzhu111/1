# Re-rank the 608 molecules with UMA uma-s-1p2, task omc (same as Clari compute_energies.py).
# Environment variables:
#   CLARI_HOME  path to the Clari source tree (contains the `clari` package)
#   OMC_ROOT    directory with <core>/<mol>/cifs/*.cif (default: data/02_csp_uma/uma_retry/cifs_root)
#   OMC_OUT     output directory, one energies.csv per molecule (default: output/02_csp_uma/uma_omc)
import os, sys, csv, json, math, time, traceback
os.environ.setdefault("OMP_NUM_THREADS", "4")
import torch
torch.set_num_threads(4)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
CLARI_HOME = os.environ.get("CLARI_HOME")
if CLARI_HOME:
    sys.path.insert(0, CLARI_HOME)
from clari.evaluation import compute_energies as CE
from clari.chem import Crystal
from fairchem.core.datasets.atomic_data import AtomicData, atomicdata_list_to_batch

ROOT_IN = os.environ.get("OMC_ROOT", os.path.join(ROOT, "data", "02_csp_uma", "uma_retry", "cifs_root"))
OUT = os.environ.get("OMC_OUT", os.path.join(ROOT, "output", "02_csp_uma", "uma_omc"))
only = sys.argv[1:]  # optional "core/idx" filters

pred = CE._load_uma_predictor("cuda")
print("task:", CE.TASK_NAME, flush=True)

def energy_one(atoms):
    d = AtomicData.from_ase(atoms, task_name=CE.TASK_NAME)
    b = atomicdata_list_to_batch([d]).to(pred.device)
    with torch.no_grad():
        with torch.autocast(device_type="cuda", dtype=torch.bfloat16, enabled=True):
            p = pred.predict(b)
    return CE.extract_energies(p)[0]

mols = sorted((c, m) for c in os.listdir(ROOT_IN) for m in os.listdir(os.path.join(ROOT_IN, c)))
if only:
    mols = [x for x in mols if "%s/%s" % x in only]
t0 = time.time(); stat = {"ok": 0, "fail_cif": 0, "fail_e": 0}
for k, (core, mol) in enumerate(mols):
    odir = os.path.join(OUT, core, mol); os.makedirs(odir, exist_ok=True)
    fo = os.path.join(odir, "energies.csv")
    if os.path.exists(fo) and not only:
        continue
    cdir = os.path.join(ROOT_IN, core, mol, "cifs")
    rows = []
    for fn in sorted(os.listdir(cdir)):
        idx = int(fn.split("_")[-1].split(".")[0]); err = ""
        try:
            atoms = Crystal.ase_from_cif(open(os.path.join(cdir, fn)).read())
        except Exception as e:
            rows.append((idx, float("inf"), "cif:" + repr(e)[:120])); stat["fail_cif"] += 1; continue
        try:
            e = energy_one(atoms); stat["ok"] += 1
        except Exception as ex:
            e = float("inf"); err = "e:" + repr(ex)[:120]; stat["fail_e"] += 1
            torch.cuda.empty_cache()
        rows.append((idx, e, err))
    with open(fo, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["sample_idx", "energies", "err"])
        for r in sorted(rows): w.writerow([r[0], "%.8f" % r[1] if math.isfinite(r[1]) else "inf", r[2]])
    print("[%d/%d] %s/%s  %.0fs %s" % (k + 1, len(mols), core, mol, time.time() - t0, json.dumps(stat)), flush=True)
print("DONE", json.dumps(stat), flush=True)
