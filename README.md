# Magic-angle stacking in conjugated diimide crystals: data and code archive

This repository accompanies the manuscript **"High-Throughput Prediction and Screening of Magic-Angle Stacking in Conjugated Diimide Crystals"** and its Supporting Information.

It contains the molecular library, the UMA energy rankings of all Clari-sampled candidates, the per-CIF geometric screening results, the experimental reference structures, the TD-DFT checks of the nine N-methyl cores, and the 79-dimer slip-angle scan (inputs, outputs and summary), together with the scripts that produced them.

## Repository layout

```
code/
  common/            repo_paths.py — repository-relative path helper used by all scripts;
                     substituent_ids.py — substituent labels S1-S24 and their cdxml fragment ids
  01_library/        RDKit library construction (9 cores x 24 substituents -> 2700 molecules)
  02_csp_uma/        Clari batch sampling wrapper and UMA ranking/reranking scripts
  03_screening/      Magic-angle geometric screening, infinite-stack test, statistics, sensitivity
  04_experimental/   Analysis of the 14 experimental magic-angle crystals
  05_tddft/          TD-DFT bright-state transition dipoles of the nine N-methyl cores (N-N axis proxy, kappa^2)
  06_scan79/         Slip-angle scan of 79 predicted dimers: kappa^2, J_C, AICT transfer integrals
  07_mbpbi/          mb-PBI (COD 8000265) vs PDI/0275 comparison (15-molecule cluster, PXRD, dimers)
data/
  01_library/        Molecule index (2700), full 5184 library (24 substituents x 24 x 9), core/substituent lists, cdxml inputs
  02_csp_uma/        UMA energy and rank of all 135000 Clari candidates
  03_screening/      magic_screen_top10.csv (27000 rows) + statistics + sensitivity + intermediate tables
  04_experimental/   14 experimental CIFs and geometric statistics
  05_tddft_cores/    TD-DFT results of the nine N-methyl cores (core_td.json, logs)
  06_scan79/         79-dimer summary, source CIFs, Gaussian/AICT inputs, AICT outputs, metadata, summary tables
  07_mbpbi/          mb-PBI comparison data and PDI/0275 Top-10 predicted CIFs
figures/             Figures used in the manuscript and SI
```

Large binary files (Gaussian fchk files, the 27000 Top-10 CIFs) are distributed as release assets; see **LARGE_FILES.md**.

## Data dictionary

See **[DATA_DICTIONARY.md](DATA_DICTIONARY.md)** for the fields of every table.

## Terminology used in data files

The data field names follow the manuscript:

- A **qualifying dimer** satisfies the seven geometric criteria of the screening. `n_qualifying_dimers` counts such dimers in a CIF (`has_qualifying_dimer` is 1 if at least one exists); this is a geometric property and does not by itself imply a PMAS.
- A **periodic magic-angle stack (PMAS)** additionally requires that a qualifying dimer lies on an infinite stack. `pmas` is 1 only for such CIFs.
- `stack_class` describes how the qualifying dimer extends along the stack: `self_loop` (period of one molecule; translation self-loop), `multi_molecule_cycle` (a cycle through symmetry-independent molecules, all contacts qualifying), `ordinary_contact_cycle` (the cycle continues through an ordinary π contact), `finite` (no closed cycle), `none` (no qualifying dimer), or `no_core_pair` (no core pair could be identified in the CIF).
- `representative_*` columns describe the representative dimer of a PMAS CIF (the qualifying dimer with the largest `ovl` on the infinite stack). `representative_column_slip_angle` is the angle between the net translation vector of the cycle and the N–N long axis; `stack_period` is the number of molecules in the period.
- In the 79-dimer scan, `th_meV` and `te_meV` are hole and electron transfer integrals, `kappa2` is the bright-state transition-dipole orientation factor, `kappa2_hl` is the HOMO→LUMO transition-charge orientation factor used only as a method check, `JC_meV` is the near-field Coulomb coupling, and `Jdd_meV` is the point-dipole coupling of the bright-state dipole.

## Screening criteria

The default PMAS criteria are stored in `code/03_screening/criteria.json`:

```json
{
  "name": "PMAS (magic-angle stack)",
  "pair": {"pn_max": 10.0, "la_max": 10.0, "flat_rms_max": 0.15, "flat_max_max": 0.35,
           "d_range": [3.2, 3.6], "delta_range": [48.0, 61.0], "ovl_min": 0.50},
  "stack": {"ordinary_pn_max": 15.0, "ordinary_d_range": [3.0, 4.0], "ordinary_ovl_min": 0.10},
  "search": {"core_min_atoms": 14, "top_n": 10}
}
```

`analyze_magic_universal.load_criteria(path)` reads any file of this form and sets the thresholds used by
`analyze()`; the infinite-stack test (`extend.py`) uses the `stack` block for the ordinary π contacts that may
close a cycle. A different criterion file can be selected with the environment variable `CRITERIA_FILE` without
editing the code, so the same pipeline can be retargeted to another packing motif or tolerance set.

## Running the code locally

All scripts are plain Python (plus one bash wrapper for Clari batch sampling). They use only paths relative to the repository root (`code/common/repo_paths.py`) and never contact any remote host. Scripts read archived inputs from `data/` and write results to `output/` (created on demand).

1. **Clone the repository** and unpack the release assets you need into `data/` (see `LARGE_FILES.md`):

   | asset | unpack to | needed for |
   |---|---|---|
   | `top10_cifs.zip` | `data/top10_cifs/` | 03_screening, 04_experimental, 05_tddft, 06_scan79, 07_mbpbi (full re-run) |
   | `06_scan79_fchk.tar.gz` | `data/06_scan79_fchk/` | 06_scan79 (`kappa.py`, `scan_jc.py`, `aict_analysis.py`) |
   | `05_tddft_cores_fchk.tar.gz` | `data/05_tddft_cores_fchk/` | 05_tddft (`core_td.py`, `core_kappa.py`) |
   | `06_scan79_slipscan_fchk.tar.gz` | `data/06_scan79_slipscan_fchk/` | 06_scan79 (`scan_jc.py`, `kappa.py`) |

   Every path can be overridden with an environment variable: `CIF_ROOT`, `SCAN79_FCHK`, `CORE_TD_FCHK`, `SLIPSCAN_FCHK`, `UMA_WEIGHTS`, `CLARI_OUT`, `PERF_FCHK` (see the docstring of `code/common/repo_paths.py`).

2. **Install the Python dependencies**:

   ```
   pip install numpy scipy matplotlib rdkit networkx openpyxl ase pyyaml
   ```

   Only the generative steps need extra packages: Clari (`clari` package and `clari-huge.ckpt`, from the Clari release) and UMA/fairchem (`fairchem-core`, `uma-s-1p2.pt` and its `references/` folder, from the FairChem release). Model weights are not redistributed here.

3. **External programs** (called as command-line tools, not bundled):

   - Gaussian 16 Revision A.03 — TD-DFT of the nine N-methyl cores and dimer single points
   - AICT (Y. Yi) — orthogonalized-projection transfer integrals
   - Clari (`python -m clari.inference.core/rank/export`) — crystal structure sampling (see `code/02_csp_uma/run_batch_local.sh`)

### What can be re-run from the archive alone

Many scripts are post-processing steps whose inputs are archived tables and can be run immediately after cloning:

| script | reads | writes |
|---|---|---|
| `code/01_library/parse_v4.py`, `gen_magic_v4.py`, `dedup_v4.py`, `prepare_batch.py` | `data/01_library/input/*.cdxml` | `output/01_library/` (reproduces `index_2700.csv`, 2700 molecules) |
| `code/03_screening/eval_v12.py` | `data/03_screening/top10_v9_ranked.csv`, `dimers_all.csv.gz` | statistics on stdout |
| `code/03_screening/stats.py`, `sens_sum.py` | archived `full50.json.gz`, `funnel.json`, `sens/*.json` | `output/03_screening/stats.json`, `sensitivity.json` |
| `code/04_experimental/exp_contacts.py`, `exp_dimers.py`, `exp_screen.py` | `data/04_experimental/cifs/*.cif` | `output/04_experimental/` |
| `code/06_scan79/stats18.py`, `make_xlsx9.py`, `select_percore.py` | `data/06_scan79/scan79_all.json`, `meta/*.json` | `output/06_scan79/` |
| `code/07_mbpbi/fig_mbpbi.py`, `fig7_v9.py` | `data/07_mbpbi/` | `output/07_mbpbi/fig_mbpbi.png`, `fig7.png` |

The screening scripts that touch the 27000 CIFs (`run_v12_full.py`, `extend.py`, `funnel.py`, `ovl_excl.py`, `representative_dimer_geometry.py`, `sens.py`, `walk_check.py`) need `top10_cifs.zip` unpacked into `data/top10_cifs/`. The fchk-based scripts (`core_td.py`, `core_kappa.py`, `kappa.py`, `scan_jc.py`) need the corresponding fchk release assets, and `omc_rerank.py` / `rank_v9.py` / `run_batch_local.sh` need Clari (`CLARI_HOME`, `CKPT`, `CLARI_OUT`).

### Software versions used for the production run

- Python 3.12, NumPy, SciPy, RDKit, NetworkX, matplotlib, openpyxl, ASE, PyYAML
- Clari (`clari-huge` checkpoint) — generative crystal structure prediction
- UMA (`uma-s-1p2`, task `omc` for ranking)
- Gaussian 16 Revision A.03 (B3LYP/6-31G(d) TD-DFT; B3LYP/6-31G(d,p) dimer single points)
- AICT (orthogonalized projection transfer integrals)

Model weights are not redistributed here; please obtain them from the original releases.

## How to cite

Manuscript: https://github.com/chenwenzhu111/1

Archive of the large files (27000 Top-10 CIFs, Gaussian fchk): Zenodo, https://doi.org/10.5281/zenodo.25438096
(concept DOI, always resolves to the latest version; also attached to GitHub Release v1.0-data).

## Notes on file naming

- Substituents are labelled `S1`-`S24` in the order of SI Fig. S3 (phenyl, biphenyl, heterocyclic, fused-ring). The label-to-structure table is `data/01_library/substituent_list_v4.csv` (column `cdxml_fragment` gives the fragment id in `input/substituents.cdxml`; the file has 24 rows because two cdxml fragments, 74 and 1632, are the same structure). `mol_idx` keeps the order fixed when the labels were the cdxml fragment ids, so the index is unchanged.
- `core` uses the final names: `C-6-DI`, `C-5-DI`, `PDI`, `TDI`, `DCDI`, `ADI`, `β-NDI`, `NDI`, `TETDI`.
- `rawcore` is the original directory name used by Clari: `5DI`=DCDI, `ADI`=ADI, `NDI`=β-NDI, `NDI2`=NDI, `TDI`=C-6-DI, `TDI2`=C-5-DI, `bNDI`=TETDI, `bPDI`=PDI, `cTDI`=TDI. In `top10_cifs.zip` β-NDI is written `bNDI`.
- `rank` in data files is 0-based (0 = lowest UMA energy); the manuscript rank is `rank` + 1.
- `sample` is the Clari sampling index (0–49).
- `mol_idx` is the molecule index within a core (0001–0300), consistently named across tables. Earlier files used `idx`; all archived tables now use `mol_idx`.
