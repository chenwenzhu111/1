# Zero crossing of the transition-charge Coulomb coupling to the n-th neighbour in an ideal slipped column
# (d = 3.40 A, Y = 0.90 A, X scanned along the N-N axis); bright-state TD-DFT transition charges.
import sys, os, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_perf
analyze_perf.R = RP.slipscan_fchk_dir()
from scan_jc import tcharges, frame, HART, B2A

out = {}
d, Y = 3.40, 0.90
for core, tag in [('PDI', 'bPDI_008745'), ('C-6-DI', 'TDI_008135'), ('C-5-DI', 'TDI2_000939')]:
    Z, X, q, mu, mk, wHL = tcharges(tag); c, ul, us, nv = frame(Z, X)
    res = []
    for n in range(1, 13):
        prev = None; zero = None
        for x in np.arange(0.0, 12.0001, 0.005):
            sh = n * (x * ul + Y * us + d * nv) / B2A
            r = np.linalg.norm(X[:, None] - (X + sh)[None], axis=-1)
            J = float(q @ (1 / r) @ q)
            if prev is not None and prev * J < 0:
                zero = x; break
            prev = J
        ang = float(np.degrees(np.arctan2(np.hypot(d, Y), zero)))
        R = n * float(np.sqrt(zero ** 2 + Y ** 2 + d ** 2))
        res.append(dict(neighbour_index=n, long_axis_slip_A=float(zero), delta_deg=ang, distance_A=R))
    out[core] = dict(tag=tag, oscillator_strength=float(mk['f']), rows=res)
    print(core, ' '.join('n=%d %.1f° (R=%.1f Å)' % (r['neighbour_index'], r['delta_deg'], r['distance_A']) for r in res))
json.dump(out, open(os.path.join(RP.out_dir('06_scan79'), 'column_zero.json'), 'w'), indent=1)
