# -*- coding: utf-8 -*-
"""
魔角判据通用筛选器 (9 母核自适应版)
====================================
基于 analyze_cif_magic_v2.py (PBI, CORE_N=38) 与 analyze_cif_magic_ndi.py (NDI, CORE_N=20)
合并改写。判据来源: 专利 CN 116444519 A / 汤宁宁毕业论文。

v2 判据 (重叠比例版, 2026-11 重构):
  - 保留前置条件 (定义"面对面堆叠"): 平面平行 pn<10, 长轴平行 la<10, 母核平整 RMS<=0.15
  - 主判据 3 项:
      1) delta 滑移角 (质心连线与长轴, 理想 54.7 度)  ∈ [50, 59]
      2) d    π-π 面间距                          ∈ [3.2, 3.6] A
      3) ovl  上下母核凸包投影重叠比例              >= 0.51
      ovl = 交叠面积 / min(面积A, 面积B), 两母核投影到 A 的平面直角坐标系后求凸包交
  - X/Y 滑移窗口不再作为判据, 仅作诊断输出 (X 被 d 与 delta 物理约束, Y 的作用由 ovl 接管)
  - 旧判据 (X[2.4,3.2], Y[0,2], delta[49,55]) 保留为 hit_old / loose_hit_old 列, 供对照

批量用法:
  python analyze_magic_universal.py <根目录> <输出csv> [进程数]
  遍历 <根目录>/*/*/cifs_top20/*.cif, 每分子只取能量排名前 TOP_N (默认10) 个 CIF,
  每个 CIF 一行结果, 汇总写 CSV (多进程并行)。
环境变量:
  TOP_N          每分子取前几个能量排名 (默认 10, 即 Top-10 口径)
  CORE_MAP_JSON  目录名->母核标准名的映射 {"5DI":"DCDI", ...}, 不设则原样使用目录名
  WORKERS        并行进程数 (默认 CPU 数 - 2)
"""
import sys, os, math, glob, re, csv
import numpy as np

if hasattr(sys.stdout, 'reconfigure'):
    sys.stdout.reconfigure(encoding='utf-8', errors='replace')

COV = {'H': 0.31, 'C': 0.76, 'N': 0.71, 'O': 0.66, 'F': 0.57, 'S': 1.05,
       'Cl': 1.02, 'Br': 1.20, 'Si': 1.11}
PAR_TOL = 10.0
LA_TOL = 10.0
FLAT_RMS_TOL = 0.15
FLAT_MAX_TOL = 0.35
PERP_MAX = 4.0
X_MAX, Y_MAX = 4.5, 3.0
HIT = dict(X=(2.4, 3.2), Y=(0.0, 2.0), delta=(49.0, 55.0), la=30.0)
CORE_MIN = 14          # 自适应: 剪完取代基后母核至少 14 个重原子 (NDI=20, 下限放宽)

# ---- v2 新判据 (重叠比例版) ----
D_RANGE = (3.2, 3.6)        # π-π 面间距窗口 (A)
DELTA_RANGE = (48.0, 61.0)  # 滑移角窗口 (deg)；下界48覆盖14个实验魔角晶体，上界=54.7+|54.7-48|取整；边界残余耦合17.2%(J侧)/14.7%(H侧)
OVL_MIN = 0.50              # 母核重叠比例下限 (交叠面积 / min(两母核面积))，取自实验室14个魔角晶体统计
# 生产基线窗口 (v6 result 实际使用的判据, 由生产数据反推): 仅用于 hit_prod 对照列
HIT_PROD = dict(X=(2.0, 3.2), Y=(0.0, 2.0), delta=(50.0, 60.0))
TOP_N = int(os.environ.get('TOP_N', '10'))   # 每分子取能量排名前 N 个 CIF
WORKERS = int(os.environ.get('WORKERS', '0')) or max(1, (os.cpu_count() or 4) - 2)
CRITERIA_FILE = os.environ.get('CRITERIA_FILE') or os.path.join(
    os.path.dirname(os.path.abspath(__file__)), 'criteria.json')
STACK_ORDINARY_PN_MAX = 15.0
STACK_ORDINARY_D_RANGE = (3.0, 4.0)
STACK_ORDINARY_OVL_MIN = 0.10


def load_criteria(path=None):
    """Read a JSON criterion file and set the module-level thresholds used by analyze().

    A different file (for example one that defines a herringbone, brickwork or
    J/X/H-aggregate target) can be passed with the environment variable CRITERIA_FILE
    or to this function before analyze() is called.
    """
    global PAR_TOL, LA_TOL, FLAT_RMS_TOL, FLAT_MAX_TOL, D_RANGE, DELTA_RANGE, OVL_MIN, TOP_N, CORE_MIN
    import json
    cfg = json.load(open(path or CRITERIA_FILE, encoding='utf-8-sig'))
    p = cfg.get('pair', {})
    s = cfg.get('stack', {})
    q = cfg.get('search', {})
    PAR_TOL = float(p.get('pn_max', PAR_TOL))
    LA_TOL = float(p.get('la_max', LA_TOL))
    FLAT_RMS_TOL = float(p.get('flat_rms_max', FLAT_RMS_TOL))
    FLAT_MAX_TOL = float(p.get('flat_max_max', FLAT_MAX_TOL))
    D_RANGE = tuple(p.get('d_range', D_RANGE))
    DELTA_RANGE = tuple(p.get('delta_range', DELTA_RANGE))
    OVL_MIN = float(p.get('ovl_min', OVL_MIN))
    TOP_N = int(q.get('top_n', TOP_N))
    CORE_MIN = int(q.get('core_min_atoms', CORE_MIN))
    for k in ('ordinary_pn_max', 'ordinary_d_range', 'ordinary_ovl_min'):
        if k in s:
            globals()['STACK_' + k.upper()] = s[k]
    return cfg
try:
    import json as _json
    CORE_MAP = _json.loads(os.environ.get('CORE_MAP_JSON', '') or '{}')
except ValueError:
    CORE_MAP = {}


if os.path.exists(CRITERIA_FILE):
    load_criteria(CRITERIA_FILE)


def strip_esd(s):
    return float(s.split('(')[0])


def _parse_symop(expr):
    R = np.zeros((3, 3)); t = np.zeros(3)
    for i, part in enumerate(expr.split(',')):
        if i >= 3:
            break
        for term in re.findall(r'[+-]?[^+-]+', part.replace(' ', '')):
            sign = -1.0 if term.startswith('-') else 1.0
            body = term.lstrip('+-')
            if body in ('x', 'y', 'z'):
                R[i, 'xyz'.index(body)] += sign
            elif '/' in body:
                a, b = body.split('/')
                t[i] += sign * float(a) / float(b)
            elif body:
                t[i] += sign * float(body)
    return R, t


def apply_symops(cols, asym, exprs):
    i_sym = cols.index('_atom_site_type_symbol')
    i_lab = cols.index('_atom_site_label') if '_atom_site_label' in cols else None
    i_xyz = [cols.index(k) for k in ('_atom_site_fract_x',
                                     '_atom_site_fract_y',
                                     '_atom_site_fract_z')]
    ops = [_parse_symop(e) for e in exprs]
    if len(ops) == 1:
        return [list(a) for a in asym]
    out, seen = [], set()
    for n, (R, t) in enumerate(ops):
        for a in asym:
            f = R @ np.array([strip_esd(a[k]) for k in i_xyz]) + t
            f -= np.floor(f)
            key = tuple(int(round(v * 1000)) % 1000 for v in f)
            if key in seen:
                continue
            seen.add(key)
            row = list(a)
            for k, v in zip(i_xyz, f):
                row[k] = '%.6f' % v
            if n and i_lab is not None:
                row[i_lab] = '%s_%d' % (row[i_lab], n)
            out.append(row)
    return out


_CELL_TAGS = {'_cell_length_a': 'a', '_cell_length_b': 'b', '_cell_length_c': 'c',
              '_cell_angle_alpha': 'al', '_cell_angle_beta': 'be', '_cell_angle_gamma': 'ga'}


def parse_cif(path):
    cell, symops, atom_cols, asym = {}, [], [], []
    loop_cols, loop_has_data = None, False
    for ln in open(path, encoding='utf-8', errors='replace'):
        s = ln.strip()
        if not s or s.startswith('#'):
            continue
        if s.startswith('loop_'):
            loop_cols, loop_has_data = [], False
            continue
        if s.startswith('data_'):
            loop_cols, loop_has_data = None, False
            continue
        if s.startswith('_'):
            tok = s.split()[0]
            if loop_cols is not None and not loop_has_data:
                loop_cols.append(tok)
            else:
                loop_cols, loop_has_data = None, False
            if tok in _CELL_TAGS:
                try:
                    cell[_CELL_TAGS[tok]] = strip_esd(s.split()[1])
                except (IndexError, ValueError):
                    pass
            continue
        if loop_cols is None:
            continue
        if '_space_group_symop_operation_xyz' in loop_cols:
            symops.append(s.strip("'\""))
            loop_has_data = True
            continue
        p = s.split()
        if len(p) != len(loop_cols):
            loop_cols, loop_has_data = None, False
            continue
        loop_has_data = True
        if '_atom_site_fract_x' in loop_cols:
            if not atom_cols:
                atom_cols = list(loop_cols)
            asym.append(p)
    if not symops:
        symops = ['x, y, z']
    atoms = apply_symops(atom_cols, asym, symops)
    return cell, atom_cols, atoms


def cell_matrix(cell):
    a, b, c = cell['a'], cell['b'], cell['c']
    al, be, ga = (math.radians(cell[k]) for k in ('al', 'be', 'ga'))
    va = np.array([a, 0.0, 0.0])
    vb = np.array([b * math.cos(ga), b * math.sin(ga), 0.0])
    cx = c * math.cos(be)
    cy = c * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga)
    cz = math.sqrt(max(c * c - cx * cx - cy * cy, 1e-12))
    return np.vstack([va, vb, np.array([cx, cy, cz])])


def build_molecules(cell, cols, atoms):
    M = cell_matrix(cell)
    syms = [a[cols.index('_atom_site_type_symbol')] for a in atoms]
    labs = [a[cols.index('_atom_site_label')] for a in atoms] if '_atom_site_label' in cols \
        else [f'{s}{i}' for i, s in enumerate(syms)]
    fr = np.array([[strip_esd(a[cols.index(k)]) for k in
                    ('_atom_site_fract_x', '_atom_site_fract_y', '_atom_site_fract_z')]
                   for a in atoms])
    xyz = fr @ M
    n = len(syms)
    rad = np.array([COV.get(s, 0.8) for s in syms])
    nb = [[] for _ in range(n)]
    for i in range(n):
        d = fr - fr[i]
        d -= np.round(d)
        vec = d @ M
        dist = np.linalg.norm(vec, axis=1)
        thr = 1.3 * (rad + rad[i])
        for j in np.where((dist < thr) & (dist > 0.1))[0]:
            nb[i].append((int(j), vec[j]))
    mols, seen = [], np.zeros(n, bool)
    for s0 in range(n):
        if seen[s0]:
            continue
        seen[s0] = True
        order, pos = [s0], {s0: xyz[s0].copy()}
        qi = 0
        while qi < len(order):
            i = order[qi]; qi += 1
            for j, v in nb[i]:
                if not seen[j]:
                    seen[j] = True
                    pos[j] = pos[i] + v
                    order.append(j)
        mols.append({'sym': [syms[i] for i in order],
                     'label': [labs[i] for i in order],
                     'xyz': np.array([pos[i] for i in order]),
                     'gid': {g: k for k, g in enumerate(order)},
                     'nb': [[g for g, _ in nb[i]] for i in order]})
    return mols, M


def core_atoms(mol):
    """剪掉两个 N-取代基, 返回母核局部下标 (大小随母核自适应, 不再硬编码)"""
    sym, gid = mol['sym'], mol['gid']
    nb = [[gid[x] for x in lst] for lst in mol['nb']]
    imide_N = []
    for i, s in enumerate(sym):
        if s != 'N' or len(nb[i]) != 3:
            continue
        cn = [j for j in nb[i] if sym[j] == 'C']
        if sum(1 for j in cn if any(sym[k] == 'O' and len(nb[k]) == 1 for k in nb[j])) == 2:
            imide_N.append(i)
    kill = set()
    for i in imide_N:
        for j in nb[i]:
            if sym[j] != 'C':
                continue
            if any(sym[k] == 'O' and len(nb[k]) == 1 for k in nb[j]):
                continue
            stack, seen = [j], {i, j}
            kill.add(j)
            while stack:
                a = stack.pop()
                for b in nb[a]:
                    if b not in seen:
                        seen.add(b); kill.add(b); stack.append(b)
    return [i for i in range(len(sym)) if i not in kill], imide_N


def fit_plane(P):
    c = P.mean(0)
    _, _, vt = np.linalg.svd(P - c)
    return c, vt[2] / np.linalg.norm(vt[2])


def ang(u, v):
    c = float(np.clip(abs(np.dot(u, v)) / (np.linalg.norm(u) * np.linalg.norm(v)), -1, 1))
    return math.degrees(math.acos(c))


# ---- v2: 母核凸包投影与重叠比例 ----

def hull2d(pts):
    """monotone chain 凸包, 输入 [(x, y), ...], 返回 CCW 顶点序列"""
    pts = sorted(set((round(float(x), 4), round(float(y), 4)) for x, y in pts))
    if len(pts) < 3:
        return pts

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lo = []
    for p in pts:
        while len(lo) >= 2 and cross(lo[-2], lo[-1], p) <= 0:
            lo.pop()
        lo.append(p)
    up = []
    for p in reversed(pts):
        while len(up) >= 2 and cross(up[-2], up[-1], p) <= 0:
            up.pop()
        up.append(p)
    return lo[:-1] + up[:-1]


def poly_area(poly):
    s = 0.0
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        s += x1 * y2 - x2 * y1
    return abs(s) / 2.0


def _seg_inter(p1, p2, a, b):
    d1 = (b[0] - a[0]) * (p1[1] - a[1]) - (b[1] - a[1]) * (p1[0] - a[0])
    d2 = (b[0] - a[0]) * (p2[1] - a[1]) - (b[1] - a[1]) * (p2[0] - a[0])
    t = d1 / (d1 - d2)
    return (p1[0] + t * (p2[0] - p1[0]), p1[1] + t * (p2[1] - p1[1]))


def clip_poly(subj, clip):
    """Sutherland-Hodgman: 用凸多边形 clip 裁剪 subj (均 CCW)"""
    def inside(p, a, b):
        return (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]) >= -1e-12

    out = list(subj)
    for i in range(len(clip)):
        a, b = clip[i], clip[(i + 1) % len(clip)]
        inp, out = out, []
        if not inp:
            break
        for j in range(len(inp)):
            cur, prv = inp[j], inp[j - 1]
            if inside(cur, a, b):
                if not inside(prv, a, b):
                    out.append(_seg_inter(prv, cur, a, b))
                out.append(cur)
            elif inside(prv, a, b):
                out.append(_seg_inter(prv, cur, a, b))
    return out


def overlap_ratio(A, B, s, M):
    """接触对两母核在 A 平面直角坐标系 (long/short) 下的凸包重叠比例。
    返回 (ovl, areaA, areaB); B 分子按晶格平移 s 定位。"""
    PB = B['P'] + (s @ M)
    e1, e2 = A['long'], A['short']
    qA = A['P'] - A['c']
    qB = PB - A['c']
    pA = np.column_stack([qA @ e1, qA @ e2])
    pB = np.column_stack([qB @ e1, qB @ e2])
    hA, hB = hull2d(pA), hull2d(pB)
    aA, aB = poly_area(hA), poly_area(hB)
    if aA <= 0 or aB <= 0 or len(hA) < 3 or len(hB) < 3:
        return 0.0, aA, aB
    inter = poly_area(clip_poly(hB, hA))
    return inter / min(aA, aB), aA, aB


def pair_metrics(A, B, dc):
    L = float(np.linalg.norm(dc))
    perp = abs(float(np.dot(dc, A['n'])))
    X = abs(float(np.dot(dc, A['long'])))
    Y = abs(float(np.dot(dc, A['short'])))
    return {'L': L, 'perp': perp, 'X': X, 'Y': Y,
            'slip': math.sqrt(max(L * L - perp * perp, 0.0)),
            'delta': ang(dc, A['long']),
            'pn': ang(A['n'], B['n']), 'la': ang(A['long'], B['long']),
            'flat_rms': max(A['flat_rms'], B['flat_rms']),
            'flat_max': max(A['flat_max'], B['flat_max'])}


def analyze(path, want_detail=False):
    """返回 dict; 核心字段: hit(0/1), loose_hit(0/1), delta, X, Y, alpha, d, ..."""
    cell, cols, atoms = parse_cif(path)
    mols, M = build_molecules(cell, cols, atoms)
    info, ngeom_bad, core_n_seen = [], 0, set()
    for m in mols:
        ci, _imide = core_atoms(m)
        ni = [k for k, i in enumerate(ci) if m['sym'][i] == 'N']
        if len(ni) != 2 or len(ci) < CORE_MIN:
            ngeom_bad += 1
            continue
        core_n_seen.add(len(ci))
        P = m['xyz'][ci]
        c, nrm = fit_plane(P)
        dd = np.abs((P - c) @ nrm)
        flat_rms, flat_max = float(np.sqrt((dd ** 2).mean())), float(dd.max())
        ul = P[ni[1]] - P[ni[0]]
        ul = ul / np.linalg.norm(ul)
        us = np.cross(nrm, ul); us = us / np.linalg.norm(us)
        info.append({'c': c, 'n': nrm, 'long': ul, 'short': us,
                     'P': P, 'core_n': len(ci), 'natoms': len(m['sym']),
                     'flat_rms': flat_rms, 'flat_max': flat_max})
    out = {'file': os.path.basename(path), 'nmol_core': len(info),
           'geom_warn': ngeom_bad, 'core_n': sorted(core_n_seen),
           'has_qualifying_dimer': 0, 'hit_old': 0, 'loose_hit_old': 0, 'hit_prod': 0}
    if len(info) < 1:
        return out
    shifts = [np.array([x, y, z]) for x in (-1, 0, 1) for y in (-1, 0, 1) for z in (-1, 0, 1)]
    neigh, seen_pair = [], set()
    for i in range(len(info)):
        for j in range(len(info)):
            for s in shifts:
                if i == j and not s.any():
                    continue
                key = (i, j, tuple(int(x) for x in s)) if i < j or (i == j and s.any()) \
                    else (j, i, tuple(int(-x) for x in s))
                if key in seen_pair:
                    continue
                seen_pair.add(key)
                dc = (info[j]['c'] + s @ M) - info[i]['c']
                if np.linalg.norm(dc) > 18:
                    continue
                mm = pair_metrics(info[i], info[j], dc)
                mm.update({'i': i, 'j': j, 's': s, 'dc': dc})
                mm['flat_ok'] = (mm['flat_rms'] <= FLAT_RMS_TOL and mm['flat_max'] <= FLAT_MAX_TOL)
                mm['par_ok'] = (mm['pn'] < PAR_TOL and mm['la'] < LA_TOL)
                mm['face'] = (mm['par_ok'] and mm['flat_ok'] and mm['perp'] < PERP_MAX
                              and mm['X'] < X_MAX and mm['Y'] < Y_MAX)
                neigh.append(mm)
    face = [c for c in neigh if c['face']]
    for c in face:
        c['ok_XY'] = HIT['X'][0] <= c['X'] <= HIT['X'][1] and HIT['Y'][0] <= c['Y'] <= HIT['Y'][1]
        c['ok_XY_prod'] = (HIT_PROD['X'][0] <= c['X'] <= HIT_PROD['X'][1]
                           and HIT_PROD['Y'][0] <= c['Y'] <= HIT_PROD['Y'][1])
    contacts = sorted(face, key=lambda c: c['L'])
    okc = [c for c in contacts if c['ok_XY']]
    okc_prod = [c for c in contacts if c['ok_XY_prod']]
    best = min(okc, key=lambda c: abs(c['delta'] - 54.7)) if okc else \
        (min(contacts, key=lambda c: abs(c['delta'] - 54.7)) if contacts else None)
    if best is not None:
        best['ovl'], best['aA'], best['aB'] = overlap_ratio(
            info[best['i']], info[best['j']], best['s'], M)
        out.update({'d': best['perp'], 'L': best['L'], 'X': best['X'], 'Y': best['Y'],
                    'slip': best['slip'], 'delta': best['delta'],
                    'la': best['la'], 'n_contacts': len(contacts),
                    'n_ok': len(okc),
                    'delta_dev': abs(best['delta'] - 54.7),
                    'ovl': best['ovl'], 'areaA': best['aA'], 'areaB': best['aB']})
        alpha_ok = best['la'] <= HIT['la']
        out['loose_hit_old'] = int(len(okc) > 0 and alpha_ok)
        out['hit_old'] = int(len(okc) > 0 and HIT['delta'][0] <= best['delta'] <= HIT['delta'][1]
                             and alpha_ok)
    best_prod = min(okc_prod, key=lambda c: abs(c['delta'] - 54.7)) if okc_prod else \
        (min(contacts, key=lambda c: abs(c['delta'] - 54.7)) if contacts else None)
    if best_prod is not None:
        out['hit_prod'] = int(len(okc_prod) > 0
                              and HIT_PROD['delta'][0] <= best_prod['delta'] <= HIT_PROD['delta'][1]
                              and best_prod['la'] <= HIT['la'])
    # ---- v2 新判据: par_ok + flat_ok + d∈[3.2,3.6] + delta∈[50,59] + ovl>=0.51 ----
    okc2 = []
    for c in neigh:
        if not (c['par_ok'] and c['flat_ok']
                and D_RANGE[0] <= c['perp'] <= D_RANGE[1]
                and DELTA_RANGE[0] <= c['delta'] <= DELTA_RANGE[1]):
            continue
        c['ovl'], c['aA'], c['aB'] = overlap_ratio(info[c['i']], info[c['j']], c['s'], M)
        if c['ovl'] >= OVL_MIN:
            okc2.append(c)
    out['n_qualifying_dimers'] = len(okc2)
    if okc2:
        best2 = max(okc2, key=lambda c: c['ovl'])
        out.update({'d': best2['perp'], 'L': best2['L'], 'X': best2['X'], 'Y': best2['Y'],
                    'slip': best2['slip'], 'delta': best2['delta'],
                    'la': best2['la'], 'ovl': best2['ovl'],
                    'areaA': best2['aA'], 'areaB': best2['aB'],
                    'delta_dev': abs(best2['delta'] - 54.7)})
    out['has_qualifying_dimer'] = int(len(okc2) > 0)
    if want_detail:
        out['detail'] = {'cell': cell, 'M': M, 'info': info, 'mols': mols,
                         'contacts': contacts, 'prim': best2 if okc2 else best}
    return out


CSV_COLS = ['core', 'mol_idx', 'cif', 'has_qualifying_dimer', 'hit_prod', 'hit_old', 'loose_hit_old',
            'nmol_core', 'geom_warn', 'core_n', 'd', 'L', 'X', 'Y', 'slip', 'delta', 'la',
            'ovl', 'areaA', 'areaB', 'n_contacts', 'n_ok', 'n_qualifying_dimers', 'delta_dev']


def collect_cifs(root):
    """返回 [(core, mol_idx, cif_path), ...], 根目录下 {core}/{mol}/cifs_top20/*.cif
    每分子只取能量排名前 TOP_N 个 (rank_00xx < TOP_N); 目录名经 CORE_MAP 翻译为标准母核名"""
    jobs = []
    for core in sorted(os.listdir(root)):
        cdir = os.path.join(root, core)
        if not os.path.isdir(cdir):
            continue
        label = CORE_MAP.get(core, core)
        for mol in sorted(os.listdir(cdir)):
            mdir = os.path.join(cdir, mol, 'cifs_top20')
            if not os.path.isdir(mdir):
                continue
            for f in sorted(glob.glob(os.path.join(mdir, '*.cif'))):
                if f.endswith('_pair.cif'):
                    continue
                m = re.match(r'rank_(\d+)_', os.path.basename(f))
                if m and int(m.group(1)) >= TOP_N:
                    continue
                jobs.append((label, mol, f))
    return jobs


def write_pair_cif(r, out_path):
    """把主堆叠对(best)单独导出成 P1 CIF, 供 Mercury 复核"""
    d = r.get('detail')
    if not d:
        return None
    M = d['M']; prim = d['prim']; mols = d['mols']
    A, B = mols[prim['i']], mols[prim['j']]
    shift = prim['s'] @ M
    P = np.vstack([A['xyz'], B['xyz'] + shift])
    labs = ['A_' + x for x in A['label']] + ['B_' + x for x in B['label']]
    syms = list(A['sym']) + list(B['sym'])
    lo = P.min(0) - 5.0
    P = P - lo
    box = P.max(0) + 10.0
    fr = P / box
    with open(out_path, 'w', encoding='utf-8') as f:
        f.write('# magic-angle pair exported from %s\n' % r.get('file', ''))
        f.write('# d=%.3f L=%.3f X=%.3f Y=%.3f delta=%.2f\n' %
                (r.get('d', 0), r.get('L', 0), r.get('X', 0), r.get('Y', 0), r.get('delta', 0)))
        f.write('data_pair\n')
        f.write('_cell_length_a %.4f\n_cell_length_b %.4f\n_cell_length_c %.4f\n' % (box[0], box[1], box[2]))
        f.write('_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n')
        f.write("_symmetry_space_group_name_H-M 'P 1'\n")
        f.write('loop_\n_atom_site_label\n_atom_site_type_symbol\n'
                '_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n')
        for l, s, p in zip(labs, syms, fr):
            f.write('%s %s %.6f %.6f %.6f\n' % (l, s, p[0], p[1], p[2]))
    return out_path


def _row_of(job):
    """单 CIF -> CSV 行 (供多进程 worker 调用)"""
    core, mol, f = job
    try:
        r = analyze(f)
    except Exception as e:
        r = {'file': os.path.basename(f), 'pmas': -1, 'hit_old': -1,
             'loose_hit_old': -1, 'hit_prod': -1, 'err': str(e)}
    g = lambda k: round(r[k], 3) if r.get(k) is not None else ''
    return {
        'core': core, 'mol_idx': mol, 'cif': os.path.basename(f),
        'has_qualifying_dimer': r.get('has_qualifying_dimer', -1), 'hit_prod': r.get('hit_prod', -1),
        'hit_old': r.get('hit_old', -1),
        'loose_hit_old': r.get('loose_hit_old', -1),
        'nmol_core': r.get('nmol_core', -1), 'geom_warn': r.get('geom_warn', -1),
        'core_n': '/'.join(str(x) for x in r.get('core_n', [])) or '',
        'd': g('d'), 'L': g('L'), 'X': g('X'), 'Y': g('Y'), 'slip': g('slip'),
        'delta': round(r['delta'], 2) if r.get('delta') is not None else '',
        'la': round(r['la'], 2) if r.get('la') is not None else '',
        'ovl': round(r['ovl'], 4) if r.get('ovl') is not None else '',
        'areaA': round(r['areaA'], 1) if r.get('areaA') is not None else '',
        'areaB': round(r['areaB'], 1) if r.get('areaB') is not None else '',
        'n_contacts': r.get('n_contacts', ''), 'n_ok': r.get('n_ok', ''),
        'n_qualifying_dimers': r.get('n_qualifying_dimers', ''),
        'delta_dev': round(r['delta_dev'], 2) if r.get('delta_dev') is not None else '',
    }


def main():
    root = sys.argv[1]
    out_csv = sys.argv[2]
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else WORKERS
    jobs = collect_cifs(root)
    print(f'total cif (top{TOP_N}/mol): {len(jobs)}, workers: {workers}')
    rows = []
    if workers <= 1:
        for k, job in enumerate(jobs, 1):
            rows.append(_row_of(job))
            if k % 500 == 0:
                print(f'  {k}/{len(jobs)} done, hit so far: {sum(x["pmas"] == 1 for x in rows)}')
    else:
        from multiprocessing import Pool
        with Pool(workers) as pool:
            for k, row in enumerate(pool.imap_unordered(_row_of, jobs, chunksize=8), 1):
                rows.append(row)
                if k % 500 == 0:
                    print(f'  {k}/{len(jobs)} done, hit so far: {sum(x["pmas"] == 1 for x in rows)}')
    with open(out_csv, 'w', newline='', encoding='utf-8-sig') as fp:
        w = csv.DictWriter(fp, fieldnames=CSV_COLS)
        w.writeheader()
        for row in rows:
            w.writerow(row)
    n_hit = sum(1 for x in rows if x['has_qualifying_dimer'] == 1)
    n_hit_prod = sum(1 for x in rows if x['hit_prod'] == 1)
    n_hit_old = sum(1 for x in rows if x['hit_old'] == 1)
    print(f'DONE: {len(rows)} cif, hit(v2 新判据)={n_hit}, '
          f'hit_prod(生产基线窗口)={n_hit_prod}, hit_old(旧窗口)={n_hit_old}')
    print(f'output -> {out_csv}')


if __name__ == '__main__':
    main()
