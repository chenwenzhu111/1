# -*- coding: utf-8 -*-
"""Can a magic-angle dimer be extended to an infinite magic-angle column?

Every molecule has two faces. A column enters a molecule through one face and leaves through the other.
State graph: node (molecule i, entry face e); a face-to-face contact i -> j+s that leaves i through face f_i and
enters j through face f_j gives the directed edge (i, -f_i) -> (j, f_j) (and the reverse edge). Because every step
moves the column forward along the (parallel) normals, every directed cycle has a non-zero lattice translation, so a
contact belongs to an infinite column exactly when it lies on a directed cycle.

  strict graph : contacts that pass the production v12 criteria (par/flat, d 3.2-3.6, delta 48-61, ovl >= 0.50)
  loose graph  : strict contacts plus any pi contact (pn < 15, d_perp 3.0-4.0, ovl >= 0.10)

Contact classes: T (translation, i == j), NT (different molecules, on a strict cycle),
mixed (only on a loose cycle: the stack continues but some link is not magic), finite (no cycle at all).
Neighbours are searched with lattice shifts -3..3 around the nearest image (the production run used -1..1)."""
import sys, os, csv, math, json, itertools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_magic_universal as A

A.load_criteria()
ROOT = RP.cif_root()
SH = 3
RCUT = 16.0
PI_D = tuple(A.STACK_ORDINARY_D_RANGE)
PI_PN = float(A.STACK_ORDINARY_PN_MAX)
PI_OVL = float(A.STACK_ORDINARY_OVL_MIN)
GRID = np.array(list(itertools.product(range(-SH, SH + 1), repeat=3)))


def cif_path(r):
    return RP.cif_path(r['rawcore'], r['mol_idx'], r['sample'], r.get('rank'))


def molinfo(path):
    """same core definition as analyze_magic_universal.analyze"""
    cell, cols, atoms = A.parse_cif(path)
    mols, M = A.build_molecules(cell, cols, atoms)
    info, bad = [], 0
    for k, m in enumerate(mols):
        ci, _ = A.core_atoms(m)
        ni = [q for q, i in enumerate(ci) if m['sym'][i] == 'N']
        if len(ni) != 2 or len(ci) < A.CORE_MIN:
            bad += 1
            continue
        P = m['xyz'][ci]
        c, nrm = A.fit_plane(P)
        dd = np.abs((P - c) @ nrm)
        ul = P[ni[1]] - P[ni[0]]; ul = ul / np.linalg.norm(ul)
        us = np.cross(nrm, ul); us = us / np.linalg.norm(us)
        info.append({'c': c, 'n': nrm, 'long': ul, 'short': us, 'P': P, 'core_n': len(ci), 'natoms': len(m['sym']),
                     'flat_rms': float(np.sqrt((dd ** 2).mean())), 'flat_max': float(dd.max()), 'mol': k,
                     'Nlab': [m['label'][ci[q]] for q in ni]})
    return cell, M, mols, info, bad


def judge(Ai, Bj, dc, s, M):
    """metrics + magic (production rule) + pi (loose) flags for one contact, A = Ai at origin, B = Bj + s"""
    mm = A.pair_metrics(Ai, Bj, dc)
    par_ok = mm['pn'] < A.PAR_TOL and mm['la'] < A.LA_TOL
    flat_ok = mm['flat_rms'] <= A.FLAT_RMS_TOL and mm['flat_max'] <= A.FLAT_MAX_TOL
    geo = (par_ok and flat_ok and A.D_RANGE[0] <= mm['perp'] <= A.D_RANGE[1]
           and A.DELTA_RANGE[0] <= mm['delta'] <= A.DELTA_RANGE[1])
    mm['ovl'] = None
    if mm['pn'] < PI_PN and PI_D[0] <= mm['perp'] <= PI_D[1]:
        mm['ovl'] = A.overlap_ratio(Ai, Bj, s, M)[0]
    mm['magic'] = bool(geo and mm['ovl'] is not None and mm['ovl'] >= A.OVL_MIN)
    mm['pi'] = bool(mm['ovl'] is not None and mm['ovl'] >= PI_OVL)
    return mm


def orig_nok2(info, M):
    """exact replica of the production enumeration (shifts -1..1, |dc| <= 18, translational contacts counted twice)"""
    shifts = [np.array([x, y, z]) for x in (-1, 0, 1) for y in (-1, 0, 1) for z in (-1, 0, 1)]
    seen, n, uniq = set(), 0, set()
    for i in range(len(info)):
        for j in range(len(info)):
            for s in shifts:
                if i == j and not s.any():
                    continue
                key = (i, j, tuple(int(x) for x in s)) if i < j or (i == j and s.any()) \
                    else (j, i, tuple(int(-x) for x in s))
                if key in seen:
                    continue
                seen.add(key)
                dc = (info[j]['c'] + s @ M) - info[i]['c']
                if np.linalg.norm(dc) > 18:
                    continue
                if judge(info[i], info[j], dc, s, M)['magic']:
                    n += 1
                    uniq.add(canon(i, j, s))
    return n, uniq


def canon(i, j, s):
    s = tuple(int(x) for x in s)
    if i > j:
        return (j, i, tuple(-x for x in s))
    if i == j and s < tuple(-x for x in s):
        return (i, i, tuple(-x for x in s))
    return (i, j, s)


def contacts(info, M):
    """all unique contacts within RCUT; returns list of dict(i, j, s, dc, metrics)"""
    Mi = np.linalg.inv(M)
    F = np.array([x['c'] for x in info]) @ Mi
    out, seen = [], set()
    for i in range(len(info)):
        for j in range(i, len(info)):
            s0 = np.round(F[i] - F[j]).astype(int)
            S = GRID + s0
            dcs = info[j]['c'] + S @ M - info[i]['c']
            dist = np.linalg.norm(dcs, axis=1)
            for k in np.where(dist < RCUT)[0]:
                s = S[k]
                if i == j and not s.any():
                    continue
                key = canon(i, j, s)
                if key in seen:
                    continue
                seen.add(key)
                ii, jj, ss = key
                ss = np.array(ss)
                dc = info[jj]['c'] + ss @ M - info[ii]['c']
                mm = judge(info[ii], info[jj], dc, ss, M)
                mm.update(i=ii, j=jj, s=ss, dc=dc, key=key)
                out.append(mm)
    return out


def state(i, e):
    return 2 * i + (1 if e > 0 else 0)


def build_graph(info, edges):
    """directed face-state graph; each contact gives two directed edges"""
    G = {}
    for k, c in enumerate(edges):
        i, j, dc = c['i'], c['j'], c['dc']
        fi = 1 if dc @ info[i]['n'] > 0 else -1
        fj = 1 if (-dc) @ info[j]['n'] > 0 else -1
        c['fi'], c['fj'] = fi, fj
        G.setdefault(state(i, -fi), []).append((state(j, fj), k, +1))
        G.setdefault(state(j, -fj), []).append((state(i, fi), k, -1))
    return G


def cycles_through(G, edges, k, limit=40):
    """simple directed cycles that use contact k in the forward direction; returns list of (net shift, nmol)"""
    c = edges[k]
    u = state(c['i'], -c['fi']); v = state(c['j'], c['fj'])
    res = []

    def dfs(node, visited, shift, depth):
        if len(res) >= limit:
            return
        if node == u:
            res.append((shift.copy(), depth))
            return
        for (w, kk, d) in G.get(node, []):
            if w in visited and w != u:
                continue
            e = edges[kk]
            dfs(w, visited | {w}, shift + d * e['s'], depth + 1)

    dfs(v, {v}, c['s'].astype(int).copy(), 1)
    return res


def analyse(path):
    cell, M, mols, info, bad = molinfo(path)
    out = {'nmol': len(mols), 'nmol_core': len(info), 'bad': bad}
    if len(info) < 1:
        return out, None
    n2, uniq_orig = orig_nok2(info, M)
    C = contacts(info, M)
    magic = [c for c in C if c['magic']]
    loose = [c for c in C if c['magic'] or c['pi']]
    out.update(n_qualifying_dimers_replica=n2, n_qualifying_contacts_baseline=len(uniq_orig),
               n_qualifying_contacts_full=len(magic),
               n_qualifying_contacts_missed=len(set(c['key'] for c in magic) - uniq_orig))
    Gs = build_graph(info, magic)
    Gl = build_graph(info, loose)
    kl = {c['key']: k for k, c in enumerate(loose)}
    cls = []
    for k, c in enumerate(magic):
        cyc = cycles_through(Gs, magic, k)
        if c['i'] == c['j']:
            kind = 'self_loop'
        elif cyc:
            kind = 'multi_molecule_cycle'
        else:
            kind = 'ordinary_contact_cycle' if cycles_through(Gl, loose, kl[c['key']], limit=1) else 'finite'
        dcol, per = None, None
        if cyc:
            best = None
            for sh, nm in cyc:
                T = sh @ M
                if not np.any(sh):
                    raise RuntimeError('zero-translation cycle in %s' % path)
                dd = A.ang(T, info[c['i']]['long'])
                if best is None or abs(dd - 54.7) < abs(best[0] - 54.7):
                    best = (dd, nm)
            dcol, per = best
        cls.append(dict(stack_class=kind, delta=c['delta'], d=c['perp'], ovl=c['ovl'], i=c['i'], j=c['j'],
                        s=[int(x) for x in c['s']], column_slip_angle=dcol, stack_period=per,
                        column_slip_in_window=(dcol is not None and A.DELTA_RANGE[0] <= dcol <= A.DELTA_RANGE[1])))
    out['contacts'] = cls
    kinds = set(x['stack_class'] for x in cls)
    out['stack_class'] = ('self_loop' if 'self_loop' in kinds else 'multi_molecule_cycle' if 'multi_molecule_cycle' in kinds
                  else 'ordinary_contact_cycle' if 'ordinary_contact_cycle' in kinds else 'finite' if 'finite' in kinds else 'none')
    out['all_magic_cycle'] = int(out['stack_class'] in ('self_loop', 'multi_molecule_cycle'))
    out['all_magic_cycle_in_window'] = int(any(x['stack_class'] in ('self_loop', 'multi_molecule_cycle') and x['column_slip_in_window'] for x in cls))
    return out, (cell, M, mols, info, C)


def job(r):
    try:
        o, _ = analyse(cif_path(r))
    except Exception as e:
        o = {'err': repr(e)[:120]}
    o.update(core=r['core'], rawcore=r['rawcore'], mol_idx=r['mol_idx'], rank=int(r['rank']), sample=int(r['sample']),
             pmas=int(o.get('stack_class') in ('self_loop', 'multi_molecule_cycle', 'ordinary_contact_cycle')),
             n_qualifying_dimers=int(r['n_qualifying_dimers'] or 0))
    return o


if __name__ == '__main__':
    from multiprocessing import Pool
    import time
    rows = list(csv.DictReader(open(RP.data_path('03_screening', 'magic_screen_top10.csv'), encoding='utf-8-sig')))
    if len(sys.argv) > 1:
        rows = rows[:int(sys.argv[1])]
    t0 = time.time()
    with Pool(16) as p:
        res = p.map(job, rows, chunksize=10)
    json.dump(res, open(os.path.join(RP.out_dir('03_screening'), 'extend_all.json'), 'w', encoding='utf-8'))
    print('done %d CIFs in %.0f s, errors %d' % (len(res), time.time() - t0, sum(1 for r in res if 'err' in r)))
