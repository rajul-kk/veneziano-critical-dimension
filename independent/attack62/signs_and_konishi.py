"""Exchange signs per family, opposite-helicity swap sign, and the 2->3 singlet element with N=4 values: python signs_and_konishi.py"""
import sys
sys.argv = ['x', '5']
import numpy as np, ym_pairs as y
from math import pi, sqrt
for E in (4, 5):
    M, ins, _ = y.block(E, (1, 1), (1, 1))
    one = np.concatenate([np.full((a * a - 1) * (b * b - 1), y.c1(a) + y.c1(b)) for a, b in ins]); M0 = M - np.diag(one)
    off = np.cumsum([0] + [(a * a - 1) * (b * b - 1) for a, b in ins]); X = np.zeros_like(M0)
    for q, (a, b) in enumerate(ins):
        p = ins.index((b, a)); na, nb = a * a - 1, b * b - 1
        for i in range(na):
            for j in range(nb): X[off[p] + j * na + i, off[q] + i * nb + j] = 1
    w, v = np.linalg.eigh(M0)
    for e in sorted(set(np.round(w, 6))):
        s = v[:, abs(w - e) < 1e-5]; ex = np.linalg.eigvalsh(s.conj().T @ X @ s)
        print(f"E={E} ++ family with eigenvalue {e:.4f}: exchange sign", sorted(set(np.round(ex, 6).tolist())))
# tr F^2 -> tr F^3, k=2 gluons, SU(2): <3|S_3|2> = -i pi <3|W1|2> (gamma_2 - gamma_3), g^2 = 2 pi^2 g'^2
w1 = 3 * sqrt(3) / 4
pair = lambda TT, val: -(2 * pi ** 2) / (4 * pi ** 2) * TT * val
print("tree (c(2) = -1 kept):", -1j * pi * w1 * (pair(-2, 0 - 2) - 3 * pair(-1, 2 - 2)))
print("N=4 (one-body terms cancelled): gamma(tr F^2) =", pair(-2, 0), " gamma(tr F^3)/g^2 =", 3 * pair(-1, 2) / (2 * pi ** 2), " Konishi 3N/(4 pi^2) =", 3 * 2 / (4 * pi ** 2), " element/g'^3 =", -1j * pi * w1 * (pair(-2, 0) - 3 * pair(-1, 2)))
