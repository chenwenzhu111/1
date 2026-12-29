# Coulomb coupling to the n-th neighbour in an ideal slipped column (transition charges of the TD-DFT bright state),
# compared with the point-dipole value; d = 3.40 A, Y = 0.90 A, X scanned along the N-N axis.
import sys, os, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_perf
analyze_perf.R = RP.slipscan_fchk_dir()
from scan_jc import tcharges, frame, HART, B2A

out = {}
for core, tag in [('PDI', 'bPDI_008745'), ('C-6-DI', 'TDI_008135'), ('C-5-DI', 'TDI2_000939')]:
    Z, X, q, mu, mk, wHL = tcharges(tag); c, ul, us, n = frame(Z, X)
    d, Y = 3.40, 0.90
    xs = np.arange(0, 12.001, 0.02)
    dl = np.degrees(np.arctan2(np.hypot(d, Y), xs))
    J = np.zeros((6, len(xs))); P = np.zeros((6, len(xs)))
    for k, x in enumerate(xs):
        for m in range(1, 7):
            sh = m * (x * ul + Y * us + d * n) / B2A
            r = np.linalg.norm(X[:, None] - (X + sh)[None], axis=-1)
            J[m - 1, k] = float(q @ (1 / r) @ q) * HART * 1000
            Rn = np.linalg.norm(sh); Rh = sh / Rn
            P[m - 1, k] = float(mu @ mu - 3 * (mu @ Rh) ** 2) / Rn ** 3 * HART * 1000
    w = (dl >= 48) & (dl <= 61)
    res = []
    for m in range(6):
        ref = np.abs(J[m]).max()               # largest |J_n| over the slip scan (cofacial side)
        zero = [dl[k] for k in range(1, len(xs)) if J[m, k - 1] * J[m, k] < 0]
        res.append(dict(neighbour_index=m + 1, zero_crossing_delta_deg=zero[0] if zero else None,
                        max_abs_J_in_window_meV=float(np.abs(J[m][w]).max()),
                        max_abs_J_in_window_over_scan_max=float(np.abs(J[m][w]).max() / ref),
                        max_abs_J_over_scan_meV=float(ref),
                        point_dipole_max_abs_J_in_window_meV=float(np.abs(P[m][w]).max()),
                        point_dipole_max_abs_J_over_scan_meV=float(np.abs(P[m]).max())))
    # Forster-type long-range sum over n>=2 (both sides), relative to its value for the same column with delta = 90 deg
    lr = 2 * (J[1:] ** 2).sum(0)
    i90 = 0
    out[core] = dict(tag=tag, rows=res,
                     long_range_win_over_cofacial_max=float(lr[w].max() / lr[i90]),
                     nearest_neighbor_min_abs_J_in_window_meV=float(np.abs(J[0][w]).min()),
                     nearest_neighbor_max_abs_J_in_window_meV=float(np.abs(J[0][w]).max()))
    print(core, tag)
    for r in res:
        print('  n=%d zero=%s  |J|max in window %.2f meV (%.1f%% of scan max %.1f) | point dipole in window %.2f / %.1f' % (
            r['neighbour_index'], '%.1f' % r['zero_crossing_delta_deg'] if r['zero_crossing_delta_deg'] else '-', r['max_abs_J_in_window_meV'], 100 * r['max_abs_J_in_window_over_scan_max'], r['max_abs_J_over_scan_meV'], r['point_dipole_max_abs_J_in_window_meV'], r['point_dipole_max_abs_J_over_scan_meV']))
    print('  sum_{n>=2} J^2 in window / cofacial: max %.3f ; nearest-neighbour |J1| in window %.0f-%.0f meV' % (
        out[core]['long_range_win_over_cofacial_max'], out[core]['nearest_neighbor_min_abs_J_in_window_meV'], out[core]['nearest_neighbor_max_abs_J_in_window_meV']))
json.dump(out, open(os.path.join(RP.out_dir('06_scan79'), 'column_n.json'), 'w'), indent=1)
