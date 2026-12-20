# Data dictionary

All tables are UTF-8 CSV unless noted. "rank" is 0-based (0 = lowest UMA energy); the manuscript rank is rank + 1.
"sample" is the Clari sampling index 0–49. Core name mapping: rawcore 5DI=DCDI, ADI=ADI, NDI=β-NDI, NDI2=NDI,
TDI=C-6-DI, TDI2=C-5-DI, bNDI=TETDI, bPDI=PDI, cTDI=TDI.

## data/01_library/

| file | rows | content |
|---|---|---|
| `index_2700.csv` | 2700 | final library: core, idx (0001–0300), sub1, sub1_class, sub2, sub2_class, SMILES, MW |
| `MagicAngle_v4_Top5184.csv` | 5184 | all ordered core × substituent × substituent combinations before deduplication (24 substituents, S1–S24; core, sub1, sub1_class, sub2, sub2_class, SMILES, MW, type) |
| `母核清单_v4.csv` | 9 | core SMILES (N-methyl form): core, 说明, SMILES, MW |
| `取代基清单_v4.csv` | 24 | substituent SMILES: sub (S1–S24), SMILES, 类别, MW, cdxml_fragment (fragment id in 取代基.cdxml) |
| `母核英文名对照_v4.csv` | — | mapping of core codes to English abbreviations |
| `input/` | — | cdxml inputs (`魔角母核.cdxml`, `取代基.cdxml`) and `parsed_cores_subs.json` |

## data/02_csp_uma/

| file | rows | content |
|---|---|---|
| `uma_rankings_all50.csv` | 135000 | core, rawcore, mol_idx, sample, energy_eV (UMA uma-s-1p2, task omc, eV), source (orig = original run, omc = re-evaluation of samples whose original energy was inf), rank (0 = lowest energy, per molecule) |

## data/03_screening/

`magic_screen_top10.csv` — one row per Top-10 candidate CIF (27000 rows; 2700 molecules × 10 ranks).

| column | meaning | unit |
|---|---|---|
| core, rawcore, mol_idx, rank, sample | identifiers (see top) | — |
| energy_eV | UMA single-point energy | eV |
| energy_source | orig / omc | — |
| n_ok2 | number of qualifying magic-angle dimers (geometric criteria only, before the infinite-stack test) | count |
| d, L, X, Y, slip | representative dimer: interplanar distance, centroid distance, long-axis/short-axis components, in-plane slip | Å |
| delta | slip angle between centroid vector and N–N long axis | ° |
| la | angle between the two cores' N–N long axes | ° |
| ovl | convex-hull projection overlap (intersection / smaller hull) | 0–1 |
| areaA, areaB | hull projection areas | Å² |
| nmol_core, core_n | number of cores recognised in the CIF, core atom count | count |
| hit_geom | geometric hit before the infinite-stack test (0/1) | — |
| hit | final hit: a qualifying dimer lies on an infinite stack (0/1) | — |
| cls | infinite-stack class: T (translation self-loop), NT (cycle through different molecules), mixed (only via a non-magic π contact), finite (no cycle), none | — |
| rep_delta, rep_d, rep_ovl, rep_X, rep_Y, rep_slip | representative dimer of a hit CIF (largest-ovl qualifying dimer on the infinite stack) | °, Å |
| rep_dcol, period | column slip angle of the cycle and the number of molecules in the period | °, count |

Note: the geometric columns `n_ok2, d, L, X, Y, slip, delta, la, ovl, areaA, areaB, hit_geom` come from the production
screening run (v12, neighbour search over lattice shifts -1..1). The `hit, cls, rep_*` columns come from the final
infinite-stack analysis (v16, shifts -3..3, 5971 hits). The two differ for 50 CIFs: they are hits found only with the
wider shift search, so their production geometric columns are empty and their representative geometry is in `rep_*`.
Among the remaining hits the representative dimer of `rep_*` can also differ from the v12 columns because the final
analysis prefers a dimer that lies on an infinite stack.

Other files:
- `stats.json` — all aggregate statistics quoted in the manuscript (hit counts, per-core averages, bins, rank-decade rates).
- `sensitivity.json` — threshold sensitivity analysis (20 rows, same structure as Table S11).
- `funnel.json` — per-CIF cumulative criterion funnel (6 stages per CIF).
- `extend_all.json` — per-CIF infinite-stack analysis (contact classes, hit flag).
- `rep_geom_hits.json` — representative-dimer geometry for the 5971 hit CIFs.
- `ovl_excluded.json` — CIFs excluded by ovl < 0.50 (count and ovl distribution).
- `walk_vs_graph_disagree.json` — the 8 CIFs where the independent real-space walk differs from the state-graph test.
- `mixed_column_links.json` — contacts linking a magic dimer to a non-magic π contact (mixed columns).
- `top10_v9_ranked.csv`, `rank_all50_v9.csv` — energy-rank lists (Top-10 and all 50 samples).
- `dimers_all.csv.gz` — per-dimer metrics (d, delta, ovl, pn, la, flat_rms, flat_max) of every sampled CIF (370200 rows), used for threshold sweeps.
- `full50.json.gz` — per-CIF infinite-stack classification for all 50 samples of every molecule (135000 records).
- `sens/sens_XX.json` — per-CIF hit flags for each of the 17 threshold-sensitivity configurations plus the baseline.

## data/04_experimental/

- `cifs/` — the experimental crystal structures: the 14 magic-angle crystals (mb-PBI = COD 8000265 included) and the 5 additional comparison CIFs (46_68_810, 4PFP-Py, pbi-4CH3, pbi_2NAP_α, pbi_2NAP_β).
- `exp_dimers_15.csv` — representative dimers of the 14 crystals (15 dimers): cif, L, d, delta, ovl, X, Y, flat_rms, flat_max, pn, la.
- `exp_contacts.csv` — all face-to-face contacts found in these crystals.
- `exp_summary.csv` — per-CIF summary of the experimental screening.

## data/05_tddft_monomers/

- `monomer_td_27.json` — 27 optimized monomers (3 substituents × 9 cores): core, sub, S1_eV, S1_f, bright, E (bright-state energy, eV), nm, f, ang (angle between bright transition dipole and N–N axis, °).
- `td_vectors_27.json` — per-monomer transition dipole vectors in the local frame, angle, in-plane component, N–N distance, 2D core projection P, symbol list.
- `crystal_td_6.json` — 6 crystal-structure TD-DFT checks (experimental/predicted structures).

## data/06_scan79/

`scan79_summary.csv` — the 79 slip-angle-scan dimers (9 molecules, one per core).

| column | meaning | unit |
|---|---|---|
| name | dimer tag (e.g. PDI_r04) | — |
| molecule | molecule identifier (core/index) | — |
| core, rawcore, mol_idx, sample | identifiers | — |
| uma_rank | UMA rank (1-based, as in the manuscript) | — |
| delta, d, ovl | dimer geometry | °, Å |
| th_meV, te_meV | hole and electron transfer integrals from AICT | meV |
| kappa2 | Förster orientation factor from the bright-state transition dipole | — |
| kappa2_hl | orientation factor from the HOMO→LUMO transition charge | — |
| JC_meV | near-field Coulomb coupling from HOMO→LUMO transition charges | meV |
| Eint_kJmol | UMA (omol head) dimer interaction energy | kJ/mol |

- `cifs/` — source CIFs of the 79 dimers.
- `inputs/` — Gaussian inputs (`*_A.gjf`, `*_B.gjf`, `*_D.gjf`), AICT inputs (`*_aict.inp`), geometries (`*.xyz`) and metadata (`*.json`).
- `meta/` — per-dimer metadata (core, index, sample, geometry).
- `aict/` — AICT outputs (`*_AICT.out`).
- `scan79_all.json` — merged per-dimer table: name, core, rawcore, mol_idx, sample, delta, d, ovl, th, te, Sh, k2 (bright-state dipole), k2c (HOMO->LUMO transition charge), JC, Jdd, Eint.
- `uma_eint.json` — UMA (omol head) interaction energy of the 79 dimers.
- `scan_meta.json` — metadata of the 79 dimers (name, rawcore, idx, sample, class, nA, natoms, geometry).
- `case_list_12.json` — metadata of the 12-case comparison (3 cores x 4 packing types).
- `select_percore.csv` — the 30-dimer legacy selection table (performance discussion).
- `column_n.json`, `column_zero.json` — ideal slipped-column coupling vs neighbour index.
- Gaussian outputs (fchk) are in the release assets; see LARGE_FILES.md.

## data/07_mbpbi/

- `align_s49.pkl` — 15-molecule cluster alignment (E, P coordinates, RMSD15).
- `pxrd_mbpbi.json` — simulated PXRD patterns (experiment and PDI/0275).
- `sim_mbpbi_15cluster.csv` — cluster matching per candidate.
- `compack.py` — 15-molecule cluster comparison code (now under `code/07_mbpbi/compack.py`).
- `cifs_pdi0275_top10/` — the 10 Top-10 predicted CIFs of PDI/0275.

## External / large files

See `LARGE_FILES.md`.
