"""Check certificates A, B, C (and heterotic string) with the CORRECTED sqrt(2) factor in the adjoint channel!"""
import json, sys
import numpy as np
import mpmath as mp
from scipy.special import roots_legendre
sys.path.insert(0, "D:/Work/science/veneziano-critical-dimension/multiparticle")
import gravsdp

def check_cert_corrected(path, levels, mult_adj_offdiag=np.sqrt(2)):
    data = json.load(open(path))
    B = gravsdp.basis(data["P"])
    # parse exact rationals or floats
    from fractions import Fraction
    x = np.array([float(Fraction(v)) if "/" in v else float(v) for v in data["x"]])
    print(f"\n=== {path} (K={data['K']}, X={data['X']}, adj_offdiag_mult={mult_adj_offdiag:.6f}) ===")
    for m in levels:
        # Rebuild adjoint and singlet blocks explicitly with exact J, channel labels
        c, w = roots_legendre(2 * m + 16)
        t = m * (c - 1) / 2
        s, u = np.full_like(t, float(m)), -m - t
        g = np.prod([((t + k) / k) ** 2 for k in range(1, m)], axis=0) * t * u / m

        def Fval(amp, *arg):
            res = np.zeros_like(t)
            for coeff, (_, a, q) in zip(x, B):
                if a == amp and coeff != 0:
                    res += coeff * q(*arg)
            return res

        G = -g * Fval("G", s, t, u)
        D = lambda *a: -g * Fval("D", *a)
        gggg = [G/(s*t), G/(s*u), G/(t*u), D(s,t,u), D(t,s,u), D(u,s,t)]
        fwd = g * (-s * u) * Fval("H", t, s, u)
        bwd = g * t * Fval("H2", t, s, u)
        gg_gh = g * np.sqrt(s * t * u) * Fval("B", s, t, u)

        # Adjoint A colour eigenvalues for SU(4): [4, -4, 0, 0, 1, -1]
        adj_eigs = [4, -4, 0, 0, 1, -1]
        gg_adj = sum(e * f for e, f in zip(adj_eigs, gggg)) / 2.0

        min_eig = 1e9
        worst_J = None
        worst_M = None
        for J in range(1, 2*m + 2, 2):
            wave = lambda arr, a, b: (2*J + 1)/2 * np.sum(w * arr * gravsdp.wigner(J, a, b, c))
            a00 = wave(gg_adj, 0, 0)
            e = wave(fwd, 1, 1)
            o = wave(bwd, 1, -1)
            a11 = e + o
            a01 = mult_adj_offdiag * np.sqrt(4) * wave(gg_gh, 1, 0)
            if max(abs(a00), abs(a11), abs(a01)) < 1e-11:
                continue
            M = np.array([[a00, a01], [a01, a11]])
            if a00 > 0 and a11 > 0:
                Ms = np.array([[1.0, a01/np.sqrt(a00*a11)], [a01/np.sqrt(a00*a11), 1.0]])
                ev = np.linalg.eigvalsh(Ms)[0]
            else:
                ev = -999.0
            if ev < min_eig:
                min_eig = ev
                worst_J = J
                worst_M = M
        print(f"  m={m:2d}: worst ADJ scaled eig = {min_eig:+.6f} at J={worst_J}, M={np.round(worst_M, 6).tolist()}")

# Check heterotic first!
B1 = gravsdp.basis(1)
xh = gravsdp.heterotic(B1)
# Save temp heterotic json inside review48
json.dump({"P": 1, "K": 1.0, "X": 1.0, "x": [str(v) for v in xh]}, open("D:/Work/science/veneziano-critical-dimension/independent/review48/het_tmp.json", "w"))
check_cert_corrected("D:/Work/science/veneziano-critical-dimension/independent/review48/het_tmp.json", [1, 2, 3, 4, 5], np.sqrt(2))

for fn in ("gravsdp_A.json", "gravsdp_B.json", "gravsdp_C.json"):
    p = "D:/Work/science/veneziano-critical-dimension/multiparticle/" + fn
    check_cert_corrected(p, [1, 2, 3, 4, 5, 6, 8, 10], 1.0)
    check_cert_corrected(p, [1, 2, 3, 4, 5, 6, 8, 10], np.sqrt(2))
