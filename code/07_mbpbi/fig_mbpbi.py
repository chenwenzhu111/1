# -*- coding: utf-8 -*-
"""Fig 7 (v19): mb-PBI experiment (COD 8000265) vs CLARI prediction (UMA rank 2, sample 49).

Changes against the v9 version:
  (a) only ONE representative molecule per projected site is drawn, so the orange prediction
      is a single clean overlay on the blue experiment instead of a 4-fold ghost stack;
  (c)/(d) the dimer side view is drawn with the exact planar projection (all core atoms on
      their fitted plane), so the two horizontal lines are straight, and the core hull is
      drawn from the same projection.
  'CLARI' -> 'Clari'.
"""
import sys, os, pickle, json, numpy as np, matplotlib
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', '03_screening'))
sys.path.insert(0, os.path.join(HERE, '..', 'common'))
import repo_paths as RP
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle
import analyze_magic_universal as A
from render_lib import bonds_of
plt.rcParams['font.sans-serif'] = ['Microsoft YaHei']; plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['mathtext.fontset'] = 'stix'
INK = '#1F2937'; CE = '#3B5B92'; CP = '#E07B39'; GREEN = '#2E9C78'; GREY = '#9AA3AD'
A.OVL_MIN = 0.50
EXP = RP.data_path('04_experimental', 'cifs', 'mb-PBI_COD8000265.cif')
PRED = RP.data_path('07_mbpbi', 'cifs_pdi0275_top10', 'rank_0001_sample_000049.cif')

al = pickle.load(open(RP.data_path('07_mbpbi', 'align_s49.pkl'), 'rb'))
px = json.load(open(RP.data_path('07_mbpbi', 'pxrd_mbpbi.json')))

fig = plt.figure(figsize=(7.2, 4.6), dpi=600)
ax_a = fig.add_axes([0.00, 0.47, 0.50, 0.44])
ax_b = fig.add_axes([0.585, 0.53, 0.405, 0.37])
ax_c = [fig.add_axes([0.00, 0.02, 0.27, 0.30]), fig.add_axes([0.27, 0.02, 0.23, 0.30])]
ax_d = [fig.add_axes([0.52, 0.02, 0.25, 0.30]), fig.add_axes([0.77, 0.02, 0.23, 0.30])]

# ---------- (a) 15-molecule cluster overlay, one molecule per site ----------
E = al['E']; P = al['P']; sym = list(al['sym'])
allE = np.vstack(E); c0 = allE.mean(0)
# view along the stacking direction of the central experimental column (= the drawing normal)
U, S, Vt = np.linalg.svd(E[0] - E[0].mean(0))
nrm = Vt[2]; lng = Vt[0]
stack = None
for X in E[1:]:
    v = X.mean(0) - E[0].mean(0)
    if np.linalg.norm(v) < 5.0: stack = v / np.linalg.norm(v); break
view = stack if stack is not None else nrm
e1 = lng - (lng @ view) * view; e1 /= np.linalg.norm(e1); e2 = np.cross(view, e1)
Rv = np.vstack([e1, e2, view])


def pick_sites(S_, tol=0.5):
    """keep one molecule per projected site; returns the indices to draw"""
    c = np.array([((X - c0) @ Rv.T).mean(0)[:2] for X in S_])
    keep, sites = [], []
    for i, x in enumerate(c):
        hit = False
        for s in sites:
            if np.linalg.norm(np.array(s) - x) < tol:
                hit = True; break
        if not hit:
            sites.append(x); keep.append(i)
    return keep


# the 15 experimental and 15 predicted molecules are paired index by index, so the site selection
# must be made once and applied to both sets; otherwise a predicted molecule would be paired with a
# different experimental one and the overlay would look displaced
keep = pick_sites(E)
keepE = keepP = keep


def draw_set(ax, mols, idx, col, lw, z, alpha=1.0):
    for k in idx:
        X = mols[k]
        Q = (X - c0) @ Rv.T
        for i, j, _ in bonds_of(X, sym):
            ax.plot([Q[i, 0], Q[j, 0]], [Q[i, 1], Q[j, 1]], color=col, lw=lw, alpha=alpha,
                    solid_capstyle='round', zorder=z)


draw_set(ax_a, E, keepE, CE, 1.6, 1, 0.85)
draw_set(ax_a, P, keepP, CP, 0.75, 2, 0.95)
Q = (allE - c0) @ Rv.T
ax_a.set_xlim(Q[:, 0].min() - 0.5, Q[:, 0].max() + 0.5); ax_a.set_ylim(Q[:, 1].min() - 0.5, Q[:, 1].max() + 0.5)
ax_a.set_aspect('equal'); ax_a.axis('off')
ax_a.plot([], [], color=CE, lw=2.0, label='实验 mb-PBI（COD 8000265）')
ax_a.plot([], [], color=CP, lw=1.2, label='Clari 预测（UMA 位次 2）')
ax_a.legend(loc='upper left', bbox_to_anchor=(0.0, -0.01), frameon=False, fontsize=6.6, handlelength=1.6, ncol=1)
ax_a.text(0.99, -0.02, '15/15 分子匹配\n' + r'$\mathrm{RMSD}_{15}$ = %.2f Å' % al['rmsd15'], transform=ax_a.transAxes,
          ha='right', va='top', fontsize=7.0, color=INK)

# ---------- (b) simulated PXRD ----------
def prof(x, y, grid, w=0.12):
    out = np.zeros_like(grid)
    for xi, yi in zip(x, y): out += yi * np.exp(-0.5 * ((grid - xi) / w) ** 2)
    return out / out.max()
g = np.linspace(3, 35, 3200)
pe = prof(px['exp']['x'], px['exp']['y'], g); pp = prof(px['s49']['x'], px['s49']['y'], g)
ax_b.plot(g, pe + 1.12, color=CE, lw=0.9)
ax_b.plot(g, pp, color=CP, lw=0.9)
ax_b.text(34.5, 1.12 + 0.55, '实验', color=CE, fontsize=7, ha='right')
ax_b.text(34.5, 0.55, '预测', color=CP, fontsize=7, ha='right')
ax_b.set_xlim(3, 35); ax_b.set_ylim(-0.05, 2.25); ax_b.set_yticks([])
ax_b.set_xlabel(r'$2\theta$ / (°)（Cu K$\alpha$，模拟）', fontsize=7.2, labelpad=1)
ax_b.set_ylabel('相对强度', fontsize=7.2, labelpad=2)
ax_b.tick_params(labelsize=6.6, width=0.6, length=2.4)
for s in ['top', 'right', 'left']: ax_b.spines[s].set_visible(False)
ax_b.spines['bottom'].set_linewidth(0.6)

# ---------- (c)/(d) magic-angle dimer: side view (exact plane projection) + hull projection ----------
def prim_contact(path):
    """the original figure (v9-v18) used the qualifying contact closest to 54.7 deg; reproduce it
    explicitly, because analyze() now returns the largest-ovl contact instead."""
    r = A.analyze(path, want_detail=True); d = r['detail']; M = d['M']; info = d['info']
    cand = []
    for i in range(len(info)):
        for j in range(len(info)):
            for s in [np.array([x, y, z]) for x in (-1, 0, 1) for y in (-1, 0, 1) for z in (-1, 0, 1)]:
                if i == j and not s.any():
                    continue
                dc = (info[j]['c'] + s @ M) - info[i]['c']
                if np.linalg.norm(dc) > 18:
                    continue
                mm = A.pair_metrics(info[i], info[j], dc)
                if not (mm['pn'] < A.PAR_TOL and mm['la'] < A.LA_TOL):
                    continue
                if not (mm['flat_rms'] <= A.FLAT_RMS_TOL and mm['flat_max'] <= A.FLAT_MAX_TOL):
                    continue
                if not (A.D_RANGE[0] <= mm['perp'] <= A.D_RANGE[1]):
                    continue
                ovl, aA, aB = A.overlap_ratio(info[i], info[j], s, M)
                if ovl < 0.50 or not (A.DELTA_RANGE[0] <= mm['delta'] <= A.DELTA_RANGE[1]):
                    continue
                mm.update(dict(i=i, j=j, s=s, ovl=ovl))
                cand.append(mm)
    p = min(cand, key=lambda c: abs(c['delta'] - 54.7))
    return r, d, M, info, p


def dimer_panels(path, axs, col, title):
    r, d, M, info, p = prim_contact(path)
    IA = info[p['i']]
    mA, mB = d['mols'][p['i']], d['mols'][p['j']]
    ciA, _ = A.core_atoms(mA); ciB, _ = A.core_atoms(mB)
    sh = p['s'] @ M
    PA = mA['xyz'][ciA]; SA = [mA['sym'][i] for i in ciA]
    PB = mB['xyz'][ciB] + sh; SB = [mB['sym'][i] for i in ciB]
    cA, cB = PA.mean(0), PB.mean(0)
    ul, n = IA['long'], IA['n']
    if (cB - cA) @ ul < 0: ul = -ul
    if (cB - cA) @ n > 0: n = -n
    us = np.cross(n, ul)
    # exact projection onto the core plane: the normal component is dropped, so every core atom
    # of one molecule sits on a single horizontal line (no wobble from the 0.02-0.03 A puckering)
    ax = axs[0]
    for PP, SS, cc, z in [(PB, SB, '#9097A0', 1), (PA, SA, col, 2)]:
        Q = np.column_stack([(PP - cA) @ ul, (PP - cA) @ n])
        # one straight segment per molecule: drawing every bond individually leaves visible
        # bumps where the round caps overlap, so the flat core is drawn as a single line
        y0 = float(np.median(Q[:, 1]))
        ax.plot([Q[:, 0].min(), Q[:, 0].max()], [y0, y0], color=cc, lw=1.6, solid_capstyle='round',
                zorder=z)
        iO = np.flatnonzero(np.array(SS) == 'O')
        if len(iO):
            for e in (iO[np.argmin(Q[iO, 0])], iO[np.argmax(Q[iO, 0])]):
                ax.add_patch(Circle((Q[e, 0], y0), 0.2, fc='#C8423A', ec='none', zorder=z + 0.5))
    qb = np.array([(cB - cA) @ ul, (cB - cA) @ n])
    ax.annotate('', xy=qb, xytext=(0, 0), arrowprops=dict(arrowstyle='-|>', color=GREEN, lw=1.1, shrinkA=0, shrinkB=0), zorder=5)
    ax.plot([0, 6.5], [0, 0], ls=(0, (2, 1.5)), color=INK, lw=0.6, zorder=4)
    t = np.linspace(0, np.arctan2(qb[1], qb[0]), 30)
    ax.plot(1.3 * np.cos(t), 1.3 * np.sin(t), color=GREEN, lw=0.8, zorder=5)
    ax.text(1.75, -0.75, r'$\delta$', color=GREEN, fontsize=8, va='center')
    ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-7.4, 9.4); ax.set_ylim(-4.2, 3.2)
    ax.text(0.0, 1.0, title, transform=ax.transAxes, fontsize=7.2, color=col, fontweight='bold', va='bottom')
    ax.text(0.0, 0.88, r'$d$=%.2f Å  $\delta$=%.1f°  $X$=%.2f Å  $Y$=%.2f Å' % (p['perp'], p['delta'], p['X'], p['Y']),
            transform=ax.transAxes, fontsize=6.2, color=INK, va='top')
    ax = axs[1]
    pA = np.column_stack([(PA - cA) @ ul, (PA - cA) @ us]); pB = np.column_stack([(PB - cA) @ ul, (PB - cA) @ us])
    hA, hB = np.array(A.hull2d(pA)), np.array(A.hull2d(pB))
    inter = np.array(A.clip_poly([tuple(x) for x in hB], [tuple(x) for x in hA]))
    ax.add_patch(Polygon(hA, closed=True, fc=col, alpha=0.10, ec=col, lw=1.0))
    ax.add_patch(Polygon(hB, closed=True, fc='#9097A0', alpha=0.10, ec='#9097A0', lw=1.0, ls=(0, (3, 1.5))))
    ax.add_patch(Polygon(inter, closed=True, fc=GREEN, alpha=0.33, ec=GREEN, lw=0.5))
    ax.scatter(pA[:, 0], pA[:, 1], s=3.5, c=col, lw=0, zorder=3); ax.scatter(pB[:, 0], pB[:, 1], s=3.5, c='#7D848C', lw=0, zorder=3)
    allp = np.vstack([pA, pB]); ax.set_aspect('equal'); ax.axis('off')
    ax.set_xlim(allp[:, 0].min() - 0.5, allp[:, 0].max() + 0.5); ax.set_ylim(allp[:, 1].min() - 2.2, allp[:, 1].max() + 0.4)
    ax.text(0.5, 0.02, 'ovl = %.3f' % p['ovl'], transform=ax.transAxes, ha='center', fontsize=7.0, color=GREEN, fontweight='bold')
    return p


re_ = dimer_panels(EXP, ax_c, CE, '实验魔角二聚体')
rp_ = dimer_panels(PRED, ax_d, CP, '预测魔角二聚体')
for x, y, lab in [(0.0, 0.935, 'a'), (0.53, 0.935, 'b'), (0.0, 0.33, 'c'), (0.52, 0.33, 'd')]:
    fig.text(x, y, lab, fontsize=10, fontweight='bold', va='bottom')
fig.text(0.025, 0.938, '15分子簇叠合（重原子，沿堆积方向观察；3个投影位置各画1个分子）', fontsize=7.3, va='bottom', color=INK)
fig.text(0.555, 0.938, '模拟粉末衍射', fontsize=7.3, va='bottom', color=INK)
plt.savefig(os.path.join(RP.out_dir('07_mbpbi'), 'fig_mbpbi.png'), bbox_inches='tight', facecolor='white', pad_inches=0.04)
print('ok', re_['perp'], re_['delta'], rp_['perp'], rp_['delta'], '| sites', len(keepE), len(keepP))
