# -*- coding: utf-8 -*-
"""Repository-relative path helpers (no absolute paths, no network, no remote host).

Layout assumed (all paths relative to the repository root, i.e. two levels above this file):

    data/    archived inputs and intermediate results (committed)
    output/  everything written by the scripts (created on demand)
    code/    the scripts

Large inputs are distributed as release assets (see LARGE_FILES.md) and must be unpacked
into data/ (or pointed to with the environment variables below):

    CIF_ROOT          Top-10 candidate CIFs        data/top10_cifs/        (top10_cifs.zip)
    SCAN79_FCHK       Gaussian fchk of the 79 dimers data/06_scan79_fchk/  (06_scan79_fchk.tar.gz)
    CORE_TD_FCHK      Gaussian opt/TD logs and fchk of the nine N-methyl cores data/05_tddft_cores_fchk/ (05_tddft_cores_fchk.tar.gz)
    SLIPSCAN_FCHK     monomer fchk of the 12-case comparison data/06_scan79_slipscan_fchk/ (06_scan79_slipscan_fchk.tar.gz)
    UMA_WEIGHTS       UMA checkpoint directory (uma-s-1p2.pt, references/) - not redistributed
    CLARI_OUT         Clari batch output root <core>/<mol>/cifs/*.cif - not redistributed (produced by run_batch_local.sh)
    PERF_FCHK         legacy 30-dimer TD-DFT set (not redistributed; see README "Legacy scripts")
"""
import glob
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
DATA = os.path.join(ROOT, 'data')
OUT = os.path.join(ROOT, 'output')

# rawcore (Clari directory name) -> core name used in the manuscript
RAW_TO_LABEL = {'5DI': 'DCDI', 'ADI': 'ADI', 'NDI': 'β-NDI', 'NDI2': 'NDI', 'TDI': 'C-6-DI',
                'TDI2': 'C-5-DI', 'bNDI': 'TETDI', 'bPDI': 'PDI', 'cTDI': 'TDI'}
# rawcore -> directory name inside top10_cifs.zip (β-NDI is written bNDI there)
RAW_TO_ZIP = {'5DI': 'DCDI', 'ADI': 'ADI', 'NDI': 'bNDI', 'NDI2': 'NDI', 'TDI': 'C-6-DI',
              'TDI2': 'C-5-DI', 'bNDI': 'TETDI', 'bPDI': 'PDI', 'cTDI': 'TDI'}


def out_dir(*parts):
    """Return (and create) a directory under output/."""
    p = os.path.join(OUT, *parts)
    os.makedirs(p, exist_ok=True)
    return p


def data_path(*parts):
    return os.path.join(DATA, *parts)


def cif_root():
    return os.environ.get('CIF_ROOT', os.path.join(DATA, 'top10_cifs'))


def cif_path(rawcore, mol_idx, sample, rank=None):
    """Path of one candidate CIF.

    Supported layouts under CIF_ROOT:
      1. Clari batch output:        <rawcore>/<mol_idx>/cifs/sample_XXXXXX.cif
      2. top10_cifs.zip unpacked:   <core>/<mol_idx>/rank_RRRR_sample_XXXXXX.cif
    """
    base = cif_root()
    s = int(sample)
    cands = [os.path.join(base, rawcore, mol_idx, 'cifs', 'sample_%06d.cif' % s)]
    z = RAW_TO_ZIP.get(rawcore, rawcore)
    if rank is not None:
        cands.append(os.path.join(base, z, mol_idx, 'rank_%04d_sample_%06d.cif' % (int(rank), s)))
    cands += sorted(glob.glob(os.path.join(base, z, mol_idx, 'rank_*_sample_%06d.cif' % s)))
    cands.append(os.path.join(base, rawcore, mol_idx, 'rank_*_sample_%06d.cif' % s))
    for p in cands:
        if '*' in p:
            g = sorted(glob.glob(p))
            if g:
                return g[0]
        elif os.path.exists(p):
            return p
    return cands[0]


def scan79_fchk_dir():
    return os.environ.get('SCAN79_FCHK', os.path.join(DATA, '06_scan79_fchk'))


def core_td_fchk_dir():
    return os.environ.get('CORE_TD_FCHK', os.path.join(DATA, '05_tddft_cores_fchk'))


def slipscan_fchk_dir():
    return os.environ.get('SLIPSCAN_FCHK', os.path.join(DATA, '06_scan79_slipscan_fchk'))


def perf_fchk_dir():
    return os.environ.get('PERF_FCHK', os.path.join(DATA, '06_scan79_perf_results'))


def uma_weights_dir():
    return os.environ.get('UMA_WEIGHTS', os.path.join(ROOT, 'uma_weights'))


def clari_out_dir():
    return os.environ.get('CLARI_OUT', os.path.join(DATA, '02_csp_uma', 'clari_runs'))


def load_json(*parts, data=True):
    """Load a JSON file from output/ (if present) or from data/; accepts .gz-compressed files."""
    import gzip, json
    name = parts[-1]
    cands = [os.path.join(OUT, *parts), os.path.join(DATA, *parts)]
    if not name.endswith('.gz'):
        cands += [os.path.join(OUT, *parts[:-1], name + '.gz'), os.path.join(DATA, *parts[:-1], name + '.gz')]
    for p in cands:
        if os.path.exists(p):
            op = gzip.open if p.endswith('.gz') else open
            with op(p, 'rt', encoding='utf-8') as f:
                return json.load(f)
    raise FileNotFoundError(' / '.join(cands))
