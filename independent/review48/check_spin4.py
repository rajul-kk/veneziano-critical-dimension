"""Check gravmin.py spin4: compare minimizing W[:, 3, 2] (Tr12Tr34 only) vs the TRUE SU(4) colour-singlet spin-4 residue!"""
import sys
import numpy as np
from scipy.optimize import linprog
sys.path.insert(0, "D:/Work/science/veneziano-critical-dimension/multiparticle")
import gravmin

for P in (2, 3):
    levels = 12
    space, (G, D) = gravmin.finite_spin(P), gravmin.family(P)
    rows, chan = [], gravmin.channels(4)
    # Find singlet channel eigenvalues
    sng_eig = [e for e, p in chan if abs(e[3]) > 1][0]
    for m in range(1, levels + 1):
        W = gravmin.waves(P, m, False, space)
        if m == 1:
            d3_only = W[:, 3, 2] / W[1, 3, 2]
            true_sng_raw = np.einsum("vs,s->v", W[:, :, 2], sng_eig)
            true_sng = true_sng_raw / true_sng_raw[1]
            print(f"P={P}: max |d3_only - true_sng| = {np.max(np.abs(d3_only - true_sng)):.6f}")
        if m == 2:
            spin2 = W[:, 2, 2] / W[0, 2, 2]
        for eig, parity in chan:
            for r in np.einsum("vsl,s->lv", W, eig)[0 if parity > 0 else 1 :: 2]:
                if abs(r).max() > 1e-12:
                    rows.append(-r / abs(r).max())
    nv = 3 + space.shape[1]
    bounds = [(-1e4, None), (0, None), (0, 1e4)] + [(-1e4, 1e4)] * (nv - 3)
    for name, cost in [("gravmin W[:,3,2]", d3_only), ("TRUE SU(4) singlet", true_sng)]:
        r = linprog(cost, A_ub=np.array(rows), b_ub=np.zeros(len(rows)), A_eq=[spin2], b_eq=[1], bounds=bounds, method="highs")
        # Also evaluate the OTHER functional at this optimum!
        other = true_sng if name.startswith("gravmin") else d3_only
        print(f"  P={P} min({name:18s}) = {r.fun:.6f} (other = {other @ r.x:.6f}, g2={r.x[0]:.4f}, K={r.x[1]:.4f})")
