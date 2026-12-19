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
                 round(r['ovl'], 2), round(r['th'], 1), round(r['te'], 1), round(r['k2'], 4), round(r['k2c'], 4),
                 round(r['JC'], 0), round(r['th'] * r['te'] / 1000, 1), '内' if 48 <= r['delta'] <= 61 else '外'])

wb = openpyxl.Workbook()
ws = wb.active; ws.title = '79个二聚体'
head = ['分子', '母核', 'UMA位次/样本', 'δ/(°)', 'd/Å', 'ovl', 't_h/meV(AICT)', 't_e/meV(AICT)',
        'κ²(亮态偶极)', 'κ²(HOMO→LUMO)', 'J_C/meV', 't_e·t_h/eV', '窗口']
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

ws2 = wb.create_sheet('方法与说明')
notes = [
    '数据范围：九个母核各取一个分子，每个分子的50个预测CIF中按滑移角δ每2.5°分档、取UMA位次最靠前的最近π接触二聚体，共79个（PDI/0275 9个、C-6-DI/0086 11个、C-5-DI/0006 9个、DCDI/0282 10个、ADI/0214 8个、β-NDI/0263 6个、NDI/0118 7个、TETDI/0028 6个、TDI/0244 13个）。',
    '结构：二聚体由预测CIF原子坐标直接构造，不作优化；取代基截断为N–CH3；每个二聚体另以相同几何计算两个单体片段。',
    '电子结构：Gaussian 16 A.03，B3LYP/6-31G(d,p) 单点（pop=full scf=(tight,maxcycle=300) int=ultrafine iop(3/33=1,3/32=2)，nosymm）。',
    '转移积分：AICT（Y. Yi 编写）按正交化投影 t=(F_ab−½(ε_a+ε_b)S_ab)/(1−S_ab²)；以自写程序从fchk构造重叠矩阵复算，79个案例偏差≤0.01 meV。t_h、t_e 为带符号的有效转移积分。',
    'κ²(亮态偶极)：由TD-DFT亮态跃迁偶极按 κ²=(cosθ−3cosαcosβ)² 计算。每个母核取3个取代基分子亮态偶极在分子坐标系中的平均方向（与N–N轴夹角0.4°—5.6°），按二聚体中各单体的N–N轴与母核平面映射到晶体几何；两个单体的相对取向由晶体几何决定。',
    'κ²(HOMO→LUMO)：由单体HOMO→LUMO跃迁密度（Mulliken分割）得到的跃迁偶极计算，仅用于方法对照；对S1不是HOMO→LUMO的母核（如ADI）该值不代表发光态。正文采用亮态偶极的κ²。',
    'J_C：在HOMO→LUMO跃迁电荷上作库仑求和 J_C=Σq_iq_j/R_ij；t_e·t_h 为短程电荷转移耦合的代理量（与J_CT成正比）。',
    '窗口：δ=48°—61°为正文的魔角堆积窗口；“内/外”按δ判定。',
]
for i, n in enumerate(notes, 1):
    ws2.cell(row=i, column=1, value=n).alignment = Alignment(wrap_text=True, vertical='top')
ws2.column_dimensions['A'].width = 120
for i in range(1, len(notes) + 1):
    ws2.row_dimensions[i].height = 42

wb.save(os.path.join(RP.out_dir('06_scan79'), '性能扫描-79个二聚体AICT数据.xlsx'))
print('saved', len(rows), 'rows')
