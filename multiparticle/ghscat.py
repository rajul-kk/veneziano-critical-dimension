"""Heterotic gluon-graviton residues in 4D: unitarity of the coupled (gg, gh) adjoint channel, and the sum rule for K. Usage: ghscat.py [LEVELS]"""
import sys

import numpy as np
from scipy.special import eval_jacobi, roots_legendre

N = 4


def regge(m, t):
    """Square of (t+1)...(t+m-1)/(m-1)!."""
    return np.prod([((t + k) / k) ** 2 for k in range(1, m)], axis=0) if m > 1 else 1.0 + 0 * t


def waves(m):
    """Coefficients of the residues at s = m in d^J_00 (gg gg), d^J_01 (gg gh) and d^J_11 (gh gh), J = 1, 3, ..., up to one common constant each."""
    x, w = roots_legendre(2 * m + 6)
    t = m * (x - 1) / 2
    u = -m - t
    p = regge(m, t)
    y = lambda z: 1 / (z * (z + 1))
    gg = N * p * (t - u) / m**2 - p * t * u / m * (y(t) - y(u))
    gh = p * np.sqrt(t * u / m**3)
    hh = p * -u / m
    out = []
    for J in range(1, 2 * m, 2):
        d = [
            eval_jacobi(J, 0, 0, x),
            np.sqrt((J + 1) / J) * np.sqrt(1 - x * x) / 2 * eval_jacobi(J - 1, 1, 1, x),
            (1 + x) / 2 * eval_jacobi(J - 1, 0, 2, x),
        ]
        out.append([(2 * J + 1) / 2 * (w * f * e).sum() for f, e in zip((gg, gh, hh), d)])
    return np.array(out)


if __name__ == "__main__":
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    data = [waves(m) for m in range(1, L + 1)]
    top = [a[-1, 0] * a[-1, 2] / a[-1, 1] ** 2 for a in data]
    print("leading spin, gg*hh/gh^2 (must not depend on the level):", np.round(top, 10))
    print("least (gg*hh/gh^2)/top over other spins (must be >= 1):", min(np.min(a[:-1, 0] * a[:-1, 2] / a[:-1, 1] ** 2) for a in data[1:]) / top[0])
    print("least diagonal entry:", min(a[:, [0, 2]].min() for a in data))
    for t in (-0.6, -1.3):
        m = np.arange(1, 200001)
        r = np.exp(2 * np.cumsum(np.concatenate([[0], np.log(np.abs((t + m[:-1]) / m[:-1]))]))) / m**2
        print(f"t = {t}: -t sum (2m + t) r_m = {-t * ((2 * m + t) * r).sum():.6f} (must be 1)")
