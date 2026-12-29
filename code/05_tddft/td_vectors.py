# -*- coding: utf-8 -*-
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
"""SI S5: per-core check of the N-N axis against the TD-DFT bright-state transition dipole (27 optimized library monomers).
Outputs output/05_tddft/fig_td.png and output/05_tddft/td_vectors_27.json (per-molecule numbers)."""
import sys, os, glob, json, numpy as np, matplotlib
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', '03_screening'))
sys.path.insert(0, os.path.join(HERE, '..', 'common'))
import repo_paths as RP
FCHK_DIR = RP.tddft_fchk_dir()
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
import tdm
import analyze_magic_universal as A

plt.rcParams['font.sans-serif'] = ['Microsoft YaHei']; plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['mathtext.fontset'] = 'stix'
SYM = {1: 'H', 6: 'C', 7: 'N', 8: 'O', 9: 'F', 16: 'S', 17: 'Cl', 35: 'Br', 53: 'I'}
CORE = {'5DI': 'DCDI', 'ADI': 'ADI', 'NDI': 'β-NDI', 'NDI2': 'NDI', 'TDI': 'C-6-DI', 'TDI2': 'C-5-DI',
        'bNDI': 'TETDI', 'bPDI': 'PDI', 'cTDI': 'TDI'}
SUB = {'S8': 'DTFMP', 'S10': 'TPh', 'S6': 'TMeOPh'}   # substituent labels S1-S24 (code/common/substituent_ids.py)
ORDER = ['C-6-DI', 'C-5-DI', 'PDI', 'TDI', 'DCDI', 'ADI', 'β-NDI', 'NDI', 'TETDI']
COL = {'DTFMP': '#2B6CA3', 'TPh': '#D9822B', 'TMeOPh': '#7B4FA0'}
INK = '#1F2937'; GREY = '#9AA3AE'; TEAL = '#2E9C78'
FMIN = 0.1

res = {}
for f in sorted(glob.glob(os.path.join(FCHK_DIR, '*.fchk'))):
    raw, sub = os.path.basename(f)[:-5].rsplit('_', 1)
    if raw not in CORE or sub not in SUB: continue          # redo_* files are handled below
    d = tdm.read_fchk(f)
    Z = d['Atomic numbers']; X = d['Current cartesian coordinates'].reshape(-1, 3) * 0.529177
    ev = d['ETran state values'].reshape(-1, 16)[:5]
    out = tdm.analyze(f, 5)
    k = int(np.argmax([o['f'] for o in out]))                   # state with the largest oscillator strength
    mu = ev[k, 1:4]
    sym = [SYM[z] for z in Z]
    Dm = np.linalg.norm(X[:, None] - X[None], axis=-1)
    R = np.array([tdm.COV.get(z, 0.8) for z in Z])
    Bm = (Dm < 1.25 * (R[:, None] + R[None])) & (Dm > 0.1)
    mol = {'sym': sym, 'gid': {i: i for i in range(len(sym))}, 'nb': [list(np.where(Bm[i])[0]) for i in range(len(sym))]}
    ci, imN = A.core_atoms(mol)
    assert len(imN) == 2, (f, imN)
    P = X[ci]; c = P.mean(0)
    nvec = np.linalg.svd(P - c)[2][2]
    nn = X[imN[1]] - X[imN[0]]; nn /= np.linalg.norm(nn)
    ul = nn - (nn @ nvec) * nvec; ul /= np.linalg.norm(ul)       # N-N axis projected on the core plane
    us = np.cross(nvec, ul)
    m = mu / np.linalg.norm(mu)
    ang3 = np.degrees(np.arccos(min(1.0, abs(m @ nn))))          # unsigned angle to the N-N axis (3D), as in the table
    inplane = np.hypot(m @ ul, m @ us)
    sgn = 1 if (m @ ul) >= 0 else -1
    signed = np.degrees(np.arctan2(sgn * (m @ us), sgn * (m @ ul)))   # in-plane signed angle from the N-N axis, (-90, 90]
    res[f'{CORE[raw]}|{SUB[sub]}'] = dict(core=CORE[raw], sub=SUB[sub], state=int(out[k]['state']), energy_eV=float(out[k]['E_eV']),
        oscillator_strength=float(out[k]['f']), angle_deg=float(ang3), signed_angle_deg=float(signed),
        inplane_fraction=float(inplane), NN_distance_A=float(np.linalg.norm(X[imN[1]] - X[imN[0]])),
        core_projection_xy=((P - c) @ np.vstack([ul, us]).T).tolist(), symbols=[sym[i] for i in ci],
        N_positions_xy=[((X[i] - c) @ np.vstack([ul, us]).T).tolist() for i in imN])
    assert abs(ang3 - next(mm for mm in json.load(open(RP.data_path('05_tddft_monomers', 'monomer_td_27.json'), encoding='utf-8')) if mm['core'] == CORE[raw] and mm['sub'] == SUB[sub])['angle_deg']) < 0.15

REDO = {'ADI|TMeOPh': os.path.join(FCHK_DIR, 'redo_ADI_S6.fchk'), 'C-5-DI|TMeOPh': os.path.join(FCHK_DIR, 'redo_TDI2_S6.fchk'),
        'β-NDI|TMeOPh': os.path.join(FCHK_DIR, 'redo_NDI_S6.fchk'), 'NDI|TPh': os.path.join(FCHK_DIR, 'redo_NDI2_S10.fchk'),
        'NDI|TMeOPh': os.path.join(FCHK_DIR, 'redo_NDI2_S6.fchk')}
for key, f in REDO.items():
    d = tdm.read_fchk(f)
    Z = d['Atomic numbers']; X = d['Current cartesian coordinates'].reshape(-1, 3) * 0.529177
    ev = d['ETran state values'].reshape(-1, 16)[:20]
    out = tdm.analyze(f, 20)
    k = next(i for i, o in enumerate(out) if o['f'] >= 0.1)   # lowest bright state
    mu = ev[k, 1:4]
    sym = [SYM[z] for z in Z]
    Dm = np.linalg.norm(X[:, None] - X[None], axis=-1)
    R = np.array([tdm.COV.get(z, 0.8) for z in Z])
    Bm = (Dm < 1.25 * (R[:, None] + R[None])) & (Dm > 0.1)
    mol = {'sym': sym, 'gid': {i: i for i in range(len(sym))}, 'nb': [list(np.where(Bm[i])[0]) for i in range(len(sym))]}
    ci, imN = A.core_atoms(mol)
    P = X[ci]; c = P.mean(0)
    nvec = np.linalg.svd(P - c)[2][2]
    nn = X[imN[1]] - X[imN[0]]; nn /= np.linalg.norm(nn)
    ul = nn - (nn @ nvec) * nvec; ul /= np.linalg.norm(ul)
    us = np.cross(nvec, ul)
    m = mu / np.linalg.norm(mu)
    ang3 = np.degrees(np.arccos(min(1.0, abs(m @ nn))))
    inplane = np.hypot(m @ ul, m @ us)
    sgn = 1 if (m @ ul) >= 0 else -1
    signed = np.degrees(np.arctan2(sgn * (m @ us), sgn * (m @ ul)))
    res[key] = dict(core=key.split('|')[0], sub=key.split('|')[1], state=int(out[k]['state']), energy_eV=float(out[k]['E_eV']),
        oscillator_strength=float(out[k]['f']), angle_deg=float(ang3), signed_angle_deg=float(signed),
        inplane_fraction=float(inplane), NN_distance_A=float(np.linalg.norm(X[imN[1]] - X[imN[0]])),
        core_projection_xy=((P - c) @ np.vstack([ul, us]).T).tolist(), symbols=[sym[i] for i in ci],
        N_positions_xy=[((X[i] - c) @ np.vstack([ul, us]).T).tolist() for i in imN])
    print('redo %-12s S%d f=%.3f ang=%.1f' % (key, out[k]['state'], out[k]['f'], ang3))
json.dump(res, open(os.path.join(RP.out_dir('05_tddft'), 'td_vectors_27.json'), 'w', encoding='utf-8'), ensure_ascii=False)
for c in ORDER:
    for s in ('DTFMP', 'TPh', 'TMeOPh'):
        r = res[f'{c}|{s}']
        print('%-7s %-7s S%d f=%.3f ang=%5.1f signed=%+6.1f in-plane=%.3f %s' % (c, s, r['state'], r['oscillator_strength'], r['angle_deg'], r['signed_angle_deg'], r['inplane_fraction'], '' if r['oscillator_strength'] >= FMIN else '(dark)'))

# ------------------------------- figure -------------------------------
fig, axs = plt.subplots(3, 3, figsize=(7.2, 5.6), dpi=600, gridspec_kw={'wspace': 0.06, 'hspace': 0.22})
COVR = tdm.COV
XM = max(max(np.array(res[f'{c}|DTFMP']['core_projection_xy'])[:, 0].max() for c in ORDER) * 1.12, 6.0)
YM = max(max(abs(np.array(res[f'{c}|DTFMP']['core_projection_xy'])[:, 1]).max() for c in ORDER) * 1.12, 3.0)
for ax, c in zip(axs.ravel(), ORDER):
    ref = res[f'{c}|DTFMP']
    P = np.array(ref['core_projection_xy']); S = ref['symbols']
    for i in range(len(S)):
        for j in range(i + 1, len(S)):
            if 0.4 < np.linalg.norm(P[i] - P[j]) < 1.25 * (COVR[{'C': 6, 'N': 7, 'O': 8, 'H': 1, 'F': 9, 'S': 16}[S[i]]] + COVR[{'C': 6, 'N': 7, 'O': 8, 'H': 1, 'F': 9, 'S': 16}[S[j]]]):
                if 'H' in (S[i], S[j]):
                    continue
                ax.plot([P[i, 0], P[j, 0]], [P[i, 1], P[j, 1]], color='#B7BEC8', lw=1.1, solid_capstyle='round', zorder=1)
    for i in range(len(S)):
        if S[i] in ('N', 'O', 'S', 'F'):
            ax.scatter(P[i, 0], P[i, 1], s=14, c={'N': '#3B6FB6', 'O': '#D64545', 'S': '#C9A227', 'F': '#4CAF7A'}[S[i]], zorder=2, lw=0)
    hx = XM
    ax.plot([-hx * 0.97, hx * 0.97], [0, 0], color=TEAL, lw=0.8, ls=(0, (4, 2)), zorder=3)             # N-N axis (horizontal after alignment)
    L = P[:, 0].max() * 0.98
    n_ok = 0
    for s in ('DTFMP', 'TPh', 'TMeOPh'):
        r = res[f'{c}|{s}']; th = np.radians(r['angle_deg'])          # angle measured in the plane spanned by the N-N axis and the TDM
        bright = r['oscillator_strength'] >= FMIN
        n_ok += bright
        if not bright:
            continue
        dx, dy = L * np.cos(th), L * np.sin(th)
        ax.add_patch(FancyArrowPatch((-dx, -dy), (dx, dy), arrowstyle='-|>', mutation_scale=7, lw=1.35, color=COL[s],
                                     zorder=5, shrinkA=0, shrinkB=0))
    ax.set_aspect('equal'); ax.axis('off')
    ax.set_xlim(-XM, XM); ax.set_ylim(-YM, YM + 1.6)
    ax.text(0.0, 1.0, c, transform=ax.transAxes, fontsize=8, fontweight='bold', va='top', ha='left', color=INK)
    lines = []
    for s in ('DTFMP', 'TPh', 'TMeOPh'):
        r = res[f'{c}|{s}']
        lines.append((s, '%.1f° (S%d)' % (r['angle_deg'], r['state']) if r['oscillator_strength'] >= FMIN else '暗态', COL[s]))
    y0 = -0.03
    for i, (s, t, col) in enumerate(lines):
        ax.text(0.04 + 0.33 * i, y0, '%s\n%s' % (s, t), transform=ax.transAxes, fontsize=5.8, color=col, ha='left', va='top', linespacing=1.15)

# legend row
fig.text(0.5, 0.955, '', ha='center')
h = [plt.Line2D([0], [0], color=TEAL, lw=0.9, ls=(0, (4, 2)), label='N—N连线（水平，作参照）')]
for s in ('DTFMP', 'TPh', 'TMeOPh'):
    h.append(plt.Line2D([0], [0], color=COL[s], lw=1.5, label='%s：亮态跃迁偶极' % s))
h.append(plt.Line2D([0], [0], color='none', label='小字：亮态激发能序号'))
fig.legend(handles=h, loc='upper center', ncol=3, fontsize=6.3, frameon=False, bbox_to_anchor=(0.5, 0.995), columnspacing=1.4, handlelength=2.2)
plt.savefig(os.path.join(RP.out_dir('05_tddft'), 'fig_td.png'), bbox_inches='tight', facecolor='white', pad_inches=0.05)
print('saved')
