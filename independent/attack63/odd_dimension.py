"""Second-order mismatch of the boundary shape for any real D: python -X utf8 odd_dimension.py D [D ...]

T(o1,o2,e3) = int cos^(2-D) o1 o2 e3 dt with o_L = cos^(D-1) C_{L-1}^{(D/2)}(sin t) (vanishes at both ends), e_L the other
parity solution. Parity in t kills ooo and oee, so h+ - A*h- at second order is governed by T(o,o,e) alone.
"""
import itertools
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import eval_gegenbauer, poch


def T(L, D):
    """(value, integral of the absolute value) on 0 < t < pi/2; the integrand is even in t."""
    def rhs(t, y):
        c, s = np.cos(t), np.sin(t)
        f = c ** D * eval_gegenbauer(L[0] - 1, D / 2, s) * eval_gegenbauer(L[1] - 1, D / 2, s) * y[0]
        return [y[1], -(D - 2) * np.tan(t) * y[1] - L[2] * (L[2] + D - 2) * y[0], f, abs(f)]
    y0 = [1., 0., 0., 0.] if L[2] % 2 == 0 else [0., 1., 0., 0.]
    return solve_ivp(rhs, (0, np.pi / 2 - 1e-3), y0, rtol=1e-11, atol=1e-14, method='DOP853').y[2:, -1]


for D in map(float, sys.argv[1:]):
    worst, count, edge = 0, 0, []
    for L in itertools.product(range(2, 6), repeat=3):
        if sum(L) % 2 or L[0] > L[1]:
            continue
        v, n = T(L, D)
        if 2 * max(L) < sum(L):
            worst, count = max(worst, abs(v / n)), count + 1
        else:
            edge.append((L, round(v / n, 3)))
    r = lambda k: poch(-D / 2, k) / poch(2 + D / 2, k)          # telescoping certificate for L = 2,2,2
    G = lambda k: -2 / D * k * (k + 1 + D / 2) * r(k)
    assert all(abs(G(k + 1) - G(k) - (1 + 2 * k) * r(k)) < 1e-12 for k in range(12))
    print(f"D={D}: {count} level triples with strict triangle inequality, max |T|/int|.| = {worst:.0e}; otherwise {edge[:3]}")
