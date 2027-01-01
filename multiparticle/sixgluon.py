"""Checks behind Proposition 61: the published six-gluon equations, their two solutions, and which gauge groups the second one allows. Usage: sixgluon.py [levels]"""
import sys
from fractions import Fraction as F

import mpmath as mp
import numpy as np
from scipy.special import eval_gegenbauer, roots_gegenbauer

from forced import colour, residues, su


def equations(ST, DT, y1, y2, y4):
    """The three colour projections of sum s_ij A(3,i,j,P) A(P,6,k,l) = 0 (arXiv:2612.39162) at p_3 = p_6, s_3i = y_i, over the size of their terms."""
    y5 = -y1 - y2 - y4
    s = y1 + y2
    rows = [
        [-s * ST(-s, y2) * ST(-y4 - y5, y5), -(y2 + y4) * ST(y2, y4) * ST(y5, y1), -(y4 + y5) * ST(y4, -y4 - y5) * ST(y1, -s)],
        [-s * DT(y1, y2) * ST(-y4 - y5, y5), -(y1 + y4) * DT(y1, y4) * ST(y2, y5), -(y1 + y5) * DT(y1, y5) * ST(y2, -y2 - y4)],
        [s * DT(s, y4) * DT(y2, y1), -s * DT(y1, y2) * DT(s, y4), -(y1 + y4) * DT(y1, y4) * DT(y2, y5), -(y1 + y5) * DT(y1, y5) * DT(y2, y4)],
    ]
    return [abs(sum(r)) / max(map(abs, r)) for r in rows]


def virasoro(s, t, scale=1):
    """G of the closed string with levels at multiples of scale."""
    x = [s / scale, t / scale, -(s + t) / scale]
    return mp.fprod(mp.gamma(1 - a) / mp.gamma(1 + a) for a in x)


def product(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def mean(p, D):
    """Spin-0 part of a polynomial in z = cos(theta), D dimensions."""
    total, moment = F(0), F(1)
    for k in range(0, len(p), 2):
        total += p[k] * moment
        moment *= F(k + 1, D - 1 + k)
    return total


def singlet(n, D):
    """r_n: the spin-0 singlet at level n of the second solution needs 1 + 2q/n >= dim(g) r_n."""
    w = [F(1)]
    for k in range(1, n):
        w = product(product(w, [F(k) - F(n, 2), F(n, 2)]), [F(k) - F(n, 2), F(n, 2)])
    return mean(product(w, [F(1), F(0), F(-1)]), D) / mean(w, D) / 4


GROUPS = {"SU(3)": (8, 3), "SO(5)": (10, 3), "G2": (14, 4), "SU(4)": (15, 4), "SO(7)": (21, 5), "Sp(6)": (21, 4), "SU(5)": (24, 5), "SO(8)": (28, 6), "SO(9)": (36, 7),
          "SU(6)": (35, 6), "SO(10)": (45, 8), "Sp(8)": (36, 5), "F4": (52, 9), "E6": (78, 12), "E7": (133, 18), "E8": (248, 30)}


def second(m, t):
    """As forced.residues, with double traces 1/s instead of 1/(s(s+1))."""
    r = residues(m, t)
    u = -m - t
    return r[:3] + [r[3] * (m + 1), r[4] * (t + 1), r[5] * (u + 1)]


def worst(C, m, single, double, D):
    """Smallest eigenvalue over spins of the colour matrix of the second solution at level m."""
    al = (D - 3) / 2
    x, w = roots_gegenbauer(2 * m + 4, al)
    r, low = second(m, m * (x - 1) / 2), []
    for l in range(2 * m + 1):
        p = eval_gegenbauer(l, al, x)
        c = [k * (w * p * y).sum() / (w * p * p).sum() for k, y in zip([single] * 3 + [double] * 3, r)]
        low.append(np.linalg.eigvalsh(sum(a * b for a, b in zip(c, C)))[0] / max(1e-12, *map(abs, c)))
    return min(low)


if __name__ == "__main__":
    levels = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    pt = (mp.mpf("0.137"), mp.mpf("0.291"), mp.mpf("-0.173"))
    mix = lambda s, t: (virasoro(s, t) + virasoro(s, t, mp.sqrt(2))) / 2
    cases = {"heterotic": (virasoro, lambda s: 1 / (1 + s)), "second": (virasoro, lambda s: 1), "mixture": (mix, lambda s: 1 / (1 + s)), "other factor": (virasoro, lambda s: 1 / (1 + s * s))}
    for name, (G, f) in cases.items():
        e = [float(x) for x in equations(lambda s, t: -G(s, t) / (s * t), lambda s, t: -G(s, t) * f(s) / s, *pt)]
        print(f"{name:13s} residuals", ["%.0e" % x for x in e])
        assert (max(e) < 1e-10) == (name in ("heterotic", "second"))
    for D in (4, 10):
        r = [singlet(n, D) for n in range(1, levels + 1)]
        print("D =", D, "r_n:", [round(float(x), 3) for x in r[:6]], "...", round(float(r[-1]), 3))
        for name, (d, h) in GROUPS.items():
            need = [(d * x - 1) * n / 2 for n, x in enumerate(r, 1)]
            bad = next((n for n, x in enumerate(need, 1) if x > F(h, 2)), None)
            print(f"  {name:6s} needs q >= {float(max(need)):.3f} (level {need.index(max(need)) + 1}), allows q <= {h / 2}", f"EXCLUDED at level {bad}" if bad else "open", flush=True)
    for name, T, inside in (("SU(3)", su(3), {4: True, 10: True}), ("SU(4)", su(4), {4: True, 10: False})):
        C = colour(T)
        for D in (4, 10):
            K = 2.0
            low = min(worst(C, m, 1, K, D) for m in range(1, 5))
            print(f"{name} D = {D} K m_1/g^2 = {K:.2f}: least eigenvalue, levels 1-4, explicit colour matrices {low:.1e}", flush=True)
            assert (low > -1e-9) == inside[D]
