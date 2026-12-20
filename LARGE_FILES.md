# Large files (GitHub Release v1.0-data)

The files below exceed the practical size of a git repository and are attached to the GitHub Release
**v1.0-data** of this repository:

https://github.com/chenwenzhu111/1/releases/tag/v1.0-data

| asset | size | content |
|---|---|---|
| `top10_cifs.zip` | 195 MB | 27000 Top-10 candidate CIFs (2700 molecules × 10 ranks), organised as `<core>/<mol_idx>/rank_XXXX_sample_XXXXXX.cif`; core names as in the manuscript (β-NDI written `bNDI`) |
| `06_scan79_fchk.tar.gz` | 529 MB | Gaussian formatted checkpoint files of the 79 scan dimers: `<name>_A.fchk`, `<name>_B.fchk` (monomer fragments in the dimer geometry); directory `06_scan79_fchk/` |
| `05_tddft_monomers_fchk.tar.gz` | 578 MB | Gaussian fchk of the 27 TD-DFT monomers (3 substituents × 9 cores: S8 = DTFMP, S10 = TPh, S6 = TMeOPh) and 5 redo monomers with NStates=20 (`redo_<core>_S6/S10.fchk`); directory `05_tddft_monomers_fchk/` |
| `06_scan79_slipscan_fchk.tar.gz` | 98 MB | Gaussian fchk + log of the three monomers used for the rigid slip scan (`bPDI_008745_A`, `TDI_008135_A`, `TDI2_000939_A`) and the 12-case monomer fchk (`PDI/C6DI/C5DI_{magic,small,large,herring}_{A,B}.fchk`); directory `06_scan79_slipscan_fchk/` |

Direct download links:

- https://github.com/chenwenzhu111/1/releases/download/v1.0-data/top10_cifs.zip
- https://github.com/chenwenzhu111/1/releases/download/v1.0-data/06_scan79_fchk.tar.gz
- https://github.com/chenwenzhu111/1/releases/download/v1.0-data/05_tddft_monomers_fchk.tar.gz
- https://github.com/chenwenzhu111/1/releases/download/v1.0-data/06_scan79_slipscan_fchk.tar.gz

Notes:
- The Gaussian `.log` files of the 79 scan dimers (`*_D.log`) were not retained in this archive. The dimer energies and
  orbitals needed for the transfer integrals are reproduced from the fchk files and the AICT outputs (`data/06_scan79/aict/`).
- AICT source code is by Y. Yi and is not redistributed here.
- Clari and UMA model weights are not redistributed here.
- The UMA interaction energies of the 79 dimers were computed with the `umol`/`omol` task head of `uma-s-1p2`
  (see `code/06_scan79/uma_eint.py`); the script reads the model from `UMA_WEIGHTS` (default `uma_weights/`).
- The legacy 30-dimer TD-DFT set of the earlier performance discussion (`select_percore.csv`, 30 molecules) is
  archived only as a table; its fchk/log files are not redistributed. `code/06_scan79/longrange.py` and
  `code/06_scan79/analyze_perf.py` need them via `PERF_FCHK`.
