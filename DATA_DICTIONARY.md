# Data dictionary

All tables are UTF-8 CSV unless noted. `rank` is 0-based (0 = lowest UMA energy); the manuscript rank is `rank` + 1.
`sample` is the Clari sampling index (0–49). `mol_idx` is the molecule index within a core (0001–0300).
Core-name mapping: `rawcore` is the original Clari directory identifier — `5DI`=DCDI, `ADI`=ADI,
`NDI`=β-NDI, `NDI2`=NDI, `TDI`=C-6-DI, `TDI2`=C-5-DI, `bNDI`=TETDI, `bPDI`=PDI, `cTDI`=TDI.
The manuscript uses the final `core` names.

A **qualifying dimer** satisfies the seven geometric criteria only. A **hit** additionally requires that a qualifying
dimer lies on an infinite stack. `stack_class` uses the classes of the infinite-stack test: `self_loop`,
`multi_molecule_cycle`, `ordinary_contact_cycle`, `finite`, `none`, or `no_core_pair`.

## data/01_library/

| file | rows | content |
|---|---|---|
| `index_2700.csv` | 2700 | final library: core, mol_idx, sub1, sub1_class, sub2, sub2_class, SMILES, MW |
| `MagicAngle_v4_Top5184.csv` | 5184 | all ordered core × substituent × substituent combinations before deduplication (24 substituents, S1–S24; core, sub1, sub1_class, sub2, sub2_class, SMILES, MW, type) |
| `core_list_v4.csv` | 9 | core SMILES (N-methyl form): core, description, SMILES, MW |
| `substituent_list_v4.csv` | 24 | substituent SMILES: sub (S1–S24), SMILES, class, MW, cdxml_fragment (fragment id in `input/substituents.cdxml`) |
| `core_name_map_v4.csv` | 9 | mapping of original core codes to short names and English names: original_code, short_name, english_name, naming_type, SMILES, MW |
| `input/` | — | cdxml inputs (`core_templates.cdxml`, `substituents.cdxml`) and `parsed_cores_subs.json` |

Substituent classes are `phenyl`, `biphenyl`, `heterocyclic` and `fused-ring` (SI Fig. S3 order). `type` is
`symmetric` or `asymmetric`.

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
| n_qualifying_dimers | number of qualifying magic-angle dimers (geometric criteria only, before the infinite-stack test) | count |
| d, L, X, Y, slip | representative dimer from the production geometric scan: interplanar distance, centroid distance, long-axis/short-axis components, in-plane slip | Å |
| delta | slip angle between centroid vector and N–N long axis | ° |
| la | angle between the two cores' N–N long axes | ° |
| ovl | convex-hull projection overlap (intersection / smaller hull) | 0–1 |
| areaA, areaB | hull projection areas | Å² |
| nmol_core, core_n | number of molecules with an identified core, core atom count | count |
| has_qualifying_dimer | 1 if at least one qualifying dimer exists under the final analysis (0/1) | — |
| hit | final hit: a qualifying dimer lies on an infinite stack (0/1) | — |
| stack_class | infinite-stack class: `self_loop` (translation self-loop), `multi_molecule_cycle` (cycle through different molecules, all contacts qualifying), `ordinary_contact_cycle` (cycle includes an ordinary π contact), `finite` (no cycle), `none` (no qualifying dimer), `no_core_pair` (no core pair identified) | — |
| representative_delta, representative_d, representative_ovl, representative_X, representative_Y, representative_slip | representative dimer of a hit CIF (largest-ovl qualifying dimer on the infinite stack) | °, Å |
| representative_column_slip_angle, stack_period | column slip angle of the cycle (angle between net translation vector and N–N long axis) and number of molecules in the period | °, count |

Note: the columns `n_qualifying_dimers, d, L, X, Y, slip, delta, la, ovl, areaA, areaB` come from the production
screening run (neighbour search over lattice shifts −1..1, 6238 CIFs with a qualifying dimer). `has_qualifying_dimer`,
`hit`, `stack_class` and `representative_*` come from the final analysis (shifts −3..3; 6381 CIFs with a qualifying
dimer and 5971 hits). The two searches differ for 143 CIFs (135 hits and 8 finite CIFs found only with the wider
search), whose production geometric columns are zero/empty and whose representative geometry is in `representative_*`.
Among the remaining hits the representative dimer can also differ because the final analysis prefers a dimer that
lies on an infinite stack.

Other files:
- `stats.json` — aggregate statistics quoted in the manuscript: hit counts, per-core averages, bins, rank-decade
  rates, stack-class counts, representative-dimer geometry distributions and the geometry funnel. `stack_class`
  uses the same class names as the CSV; `all_magic_cycle_*` refers to `self_loop` or `multi_molecule_cycle` CIFs.
- `sensitivity.json` — threshold sensitivity analysis (20 rows, same structure as Table S11): perturbation,
  hit_cifs, hit_rate_pct, hit_molecules, mean_hits_per_molecule, core_order, relative_hit_cif_pct,
  relative_hit_molecule_pct, spearman_rho.
- `funnel.json` — per-CIF cumulative criterion funnel: core, mol_idx, rank, sample, `stage_contact_counts`
  (6 counts: all contacts, +orientation, +flatness, +d, +delta, +ovl).
- `extend_all.json` — per-CIF infinite-stack analysis (contact classes, hit flag, qualifying-contact counts).
  `n_qualifying_dimers_replica` is the production enumeration replica; `n_qualifying_contacts_baseline`,
  `n_qualifying_contacts_full` and `n_qualifying_contacts_missed` compare the ±1 and ±3 searches.
- `representative_dimer_geometry.json` — representative-dimer geometry (X, Y, slip, column_slip_angle,
  stack_period) for the 5971 hit CIFs.
- `ovl_excluded.json` — CIFs passing d and delta but failing ovl: `n_cifs_passing_d_delta`,
  `n_cifs_with_qualifying_dimer`, `median_best_ovl`, `max_best_ovl`.
- `walk_vs_graph_disagree.json` — the 8 CIFs where the independent real-space walk differs from the state-graph
  test; fields core, mol_idx, rank, sample, graph_class, walk_class.
- `mixed_column_links.json` — contacts linking a qualifying dimer to a non-magic π contact:
  qualifying_delta/d/ovl, stack_period, n_ordinary_contacts, ordinary_delta/d/ovl/pn/la, reason.
- `top10_v9_ranked.csv`, `rank_all50_v9.csv` — energy-rank lists (Top-10 and all 50 samples).
- `dimers_all.csv.gz` — per-dimer metrics (d, delta, ovl, pn, la, flat_rms, flat_max) of every sampled CIF
  (370200 rows), used for threshold sweeps.
- `full50.json.gz` — per-CIF infinite-stack classification for all 50 samples of every molecule (135000 records).
- `sens/sens_XX.json` — per-CIF hit flags for each of the 17 threshold-sensitivity configurations plus the baseline.

## data/04_experimental/

- `cifs/` — the experimental crystal structures: the 14 magic-angle crystals (mb-PBI = COD 8000265 included)
  and the 5 additional comparison CIFs (46_68_810, 4PFP-Py, pbi-4CH3, pbi_2NAP_α, pbi_2NAP_β).
- `exp_dimers_15.csv` — representative dimers of the 14 crystals (15 dimers): cif, L, d, delta, ovl, X, Y,
  flat_rms, flat_max, pn, la.
- `exp_contacts.csv` — all face-to-face contacts found in these crystals: file, L, d, X, Y, slip, delta, pn, la,
  flat_rms, flat_max, ovl, areaA, areaB, meets_d_delta_criteria, qualifying_dimer, lattice_shift, core_i, core_j.
  Here `qualifying_dimer` means that this experimental dimer satisfies all geometric criteria; it does not test
  infinite-stack extension.
- `exp_summary.csv` — per-CIF summary of the experimental screening. `n_meets_d_delta_criteria` and
  `n_qualifying_dimers` count contacts; `shortest_*`, `best_ovl_*` and `best_angle_*` give the geometry of the
  shortest contact, the largest-ovl qualifying dimer and the qualifying dimer closest to the magic angle.

## data/05_tddft_monomers/

- `monomer_td_27.json` — 27 optimised monomers (3 substituents × 9 cores), final values: core, sub, state,
  energy_eV, wavelength_nm, oscillator_strength, angle_deg (angle between the bright transition dipole and the
  N–N axis, °). For the five molecules whose bright state lies above state 5, the redo values (NStates=20) are used.
- `td_vectors_27.json` — per-monomer transition-dipole vectors in the local frame: core, sub, state,
  energy_eV, oscillator_strength, angle_deg, signed_angle_deg, inplane_fraction, NN_distance_A,
  core_projection_xy, symbols, N_positions_xy.
- `crystal_td_6.json` — 6 crystal-structure TD-DFT checks (experimental/predicted structures): name, state,
  transition energy `E` (eV), wavelength `nm`, oscillator strength `f`, dipole component `mu_NN`, geometry
  `d`, `delta`, `theta`, `ovl`, and geometric factors `g_delta`, `g_theta`.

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
| kappa2_hl | orientation factor from the HOMO→LUMO transition charge (method check) | — |
| JC_meV | near-field Coulomb coupling from HOMO→LUMO transition charges | meV |
| Eint_kJmol | UMA (omol head) dimer interaction energy | kJ/mol |

- `cifs/` — source CIFs of the 79 dimers.
- `inputs/` — Gaussian inputs (`*_A.gjf`, `*_B.gjf`, `*_D.gjf`), AICT inputs (`*_aict.inp`), geometries (`*.xyz`)
  and metadata (`*.json`).
- `meta/` — per-dimer metadata: name, rawcore, mol_idx, sample, slip_class, target_class, n_atoms_per_monomer,
  n_atoms_dimer, d, delta, ovl, pn, la, L, face.
- `aict/` — AICT outputs (`*_AICT.out`).
- `scan79_all.json` — merged per-dimer table: name, core, rawcore, mol_idx, sample, delta, d, ovl, th_meV, te_meV,
  homo_homo_overlap (monomer HOMO–HOMO overlap reported by AICT), kappa2 (bright-state dipole), kappa2_hl
  (HOMO→LUMO transition charge), JC_meV, Jdd_meV (point-dipole coupling of the bright-state dipole), Eint_kJmol.
- `uma_eint.json` — UMA (omol head) interaction energy of the 79 dimers: name, core, delta, Eint_kJmol.
- `scan_meta.json` — metadata of the 79 dimers (name, rawcore, mol_idx, sample, slip_class, target_class, geometry).
- `case_list_12.json` — metadata of the 12-case comparison (3 cores x 4 packing types).
- `select_percore.csv` — the 30-dimer legacy selection table (performance discussion): core, rawcore, mol_idx,
  rank, sample, d, delta, ovl, delta_offset_deg, flat_rms, stratum, side, tag.
- `column_n.json`, `column_zero.json` — ideal slipped-column coupling vs neighbour index:
  `column_n.json` has rows with neighbour_index, zero_crossing_delta_deg, max_abs_J_in_window_meV,
  max_abs_J_in_window_over_scan_max, max_abs_J_over_scan_meV, point_dipole_max_abs_J_in_window_meV,
  point_dipole_max_abs_J_over_scan_meV; `column_zero.json` has oscillator_strength and rows with
  neighbour_index, long_axis_slip_A, delta_deg, distance_A.
- Gaussian outputs (fchk) are in the release assets; see LARGE_FILES.md.

## data/07_mbpbi/

- `align_s49.pkl` — 15-molecule cluster alignment (E, P, symmetry and per-molecule data).
- `pxrd_mbpbi.json` — simulated PXRD patterns (experiment and PDI/0275), keys `exp`, `s49`, `s37`, `s6`, `s34`
  with `x` (2θ, °), `y` (intensity), density and cell data.
- `sim_mbpbi_15cluster.csv` — cluster matching per candidate: exp_cif, mol_idx, sample, rmsd15, n_within_2A,
  per_molecule_median_deviation_A, per_molecule_max_deviation_A, mirror_sign, error.
- `compack.py` — 15-molecule cluster comparison code (now under `code/07_mbpbi/compack.py`).
- `cifs_pdi0275_top10/` — the 10 Top-10 predicted CIFs of PDI/0275 (mb-PBI).

## External / large files

See `LARGE_FILES.md`.
