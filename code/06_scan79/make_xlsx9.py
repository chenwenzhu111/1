# -*- coding: utf-8 -*-
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
"""Deliverable spreadsheet: 79 dimers, AICT transfer integrals, bright-dipole kappa^2, J_C."""
import json, os
import openpyxl
from openpyxl.styles import Font, Alignment, PatternFill, Border, Side
from openpyxl.utils import get_column_letter

R = json.load(open(RP.data_path('06_scan79', 'scan79_all.json'), encoding='utf-8'))
MOL = {'PDI': 'PDI/0275', 'C-6-DI': 'C-6-DI/0086', 'C-5-DI': 'C-5-DI/0006', 'DCDI': 'DCDI/0282',
       'ADI': 'ADI/0214', 'β-NDI': 'β-NDI/0263', 'NDI': 'NDI/0118', 'TETDI': 'TETDI/0028', 'TDI': 'TDI/0244'}
ORD = list(MOL)
rows = []
for r in sorted(R, key=lambda r: (ORD.index(r['core']), r['delta'])):
    meta = json.load(open(RP.data_path('06_scan79', 'meta', '%s.json' % r['name']), encoding='utf-8'))
    rank = int(r['name'].split('_r')[1])
    rows.append([MOL[r['core']], r['core'], '%d/%d' % (rank, meta['sample']), round(r['delta'], 1), round(r['d'], 2),
                 round(r['ovl'], 2), round(r['th_meV'], 1), round(r['te_meV'], 1), round(r['kappa2'], 4), round(r['kappa2_hl'], 4),
                 round(r['JC_meV'], 0), round(r['th_meV'] * r['te_meV'] / 1000, 1), 'inside' if 48 <= r['delta'] <= 61 else 'outside'])

wb = openpyxl.Workbook()
ws = wb.active; ws.title = '79 dimers'
head = ['molecule', 'core', 'UMA rank/sample', 'δ/(°)', 'd/Å', 'ovl', 't_h/meV (AICT)', 't_e/meV (AICT)',
        'κ² (bright-state dipole)', 'κ² (HOMO→LUMO)', 'J_C/meV', 't_e·t_h/eV', 'window']
ws.append(head)
for r in rows:
    ws.append(r)
thin = Side(style='thin', color='BFBFBF')
for c in ws[1]:
    c.font = Font(bold=True, size=10); c.alignment = Alignment(horizontal='center', vertical='center', wrap_text=True)
    c.fill = PatternFill('solid', fgColor='EDF3F0')
for row in ws.iter_rows(min_row=2):
    for c in row:
        c.font = Font(size=9.5); c.border = Border(bottom=thin)
        c.alignment = Alignment(horizontal='center' if c.column > 1 else 'left')
for j, w in enumerate([12, 8, 12, 8, 7, 7, 13, 13, 12, 14, 9, 11, 6], 1):
    ws.column_dimensions[get_column_letter(j)].width = w
ws.freeze_panes = 'A2'
ws.auto_filter.ref = 'A1:M%d' % (len(rows) + 1)

ws2 = wb.create_sheet('Methods and notes')
notes = [
    'Dataset: one molecule per core (nine cores); in each molecule, the 50 predicted CIFs were binned by slip angle δ in 2.5° steps and the lowest-UMA-rank nearest π-contact dimer in each bin was taken, giving 79 dimers (PDI/0275 9, C-6-DI/0086 11, C-5-DI/0006 9, DCDI/0282 10, ADI/0214 8, β-NDI/0263 6, NDI/0118 7, TETDI/0028 6, TDI/0244 13).',
    'Structure: dimers were constructed directly from the predicted CIF coordinates without optimisation; substituents were truncated to N–CH3; each dimer was also computed as two monomer fragments at the same geometry.',
    'Electronic structure: Gaussian 16 A.03, B3LYP/6-31G(d,p) single points (pop=full scf=(tight,maxcycle=300) int=ultrafine iop(3/33=1,3/32=2), nosymm).',
    'Transfer integrals: AICT (written by Y. Yi), t=(F_ab−½(ε_a+ε_b)S_ab)/(1−S_ab²); recomputed from fchk overlap matrices, with ≤0.01 meV deviation for all 79 cases. t_h and t_e are signed effective transfer integrals.',
    'κ² (bright-state dipole): computed from the TD-DFT bright-state transition dipole as κ²=(cosθ−3cosαcosβ)². For each core, the mean bright-state dipole direction of three substituted monomers in the molecular frame (0.4°–5.6° from the N–N axis) was mapped to crystal geometry through each monomer N–N axis and core plane; relative orientation is fixed by crystal geometry.',
    'κ² (HOMO→LUMO): computed from the monomer HOMO→LUMO transition dipole obtained from Mulliken transition densities; used only as a method check. For cores whose S1 is not HOMO→LUMO (e.g. ADI) this value does not represent the emitting state. The main text uses the bright-state dipole κ².',
    'J_C: Coulomb sum over HOMO→LUMO transition charges, J_C=Σq_iq_j/R_ij; t_e·t_h is a proxy for short-range charge-transfer coupling (proportional to J_CT).',
    'Window: δ=48°–61° is the magic-angle packing window of the main text; inside/outside is determined by δ.',
]
for i, n in enumerate(notes, 1):
    ws2.cell(row=i, column=1, value=n).alignment = Alignment(wrap_text=True, vertical='top')
ws2.column_dimensions['A'].width = 120
for i in range(1, len(notes) + 1):
    ws2.row_dimensions[i].height = 42

wb.save(os.path.join(RP.out_dir('06_scan79'), 'scan79_dimers_AICT.xlsx'))
print('saved', len(rows), 'rows')
