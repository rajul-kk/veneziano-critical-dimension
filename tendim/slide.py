"""Checks for SLIDE.md: sum over images on a k-torus against K0/Vol, units K0 = 1. Usage: python -B -X utf8 slide.py (seconds)"""
import itertools
import numpy as np
from math import gamma, pi


def p2c(k, P, y, L=1.):
    """P^2 times the sum over images of exp(-s P^2) times the heat kernel, by theta functions (all k sides L)."""
    s = np.geomspace(1e-4, 60 / P ** 2, 4000)
    n = np.arange(-60, 61)
    direct = np.exp(-(y + n * L) ** 2 / (4 * s[:, None])).sum(1) / np.sqrt(4 * pi * s)
    dual = (np.exp(-s[:, None] * (2 * pi * n / L) ** 2) * np.cos(2 * pi * n * y / L)).sum(1) / L
    heat = np.where(s < L * L / 4, direct, dual) ** k
    return P ** 2 * np.trapezoid(heat * np.exp(-s * P * P) * s, np.log(s))


for k in (1, 5, 6):
    print('k = %d: P^2 c * Vol / K0 at P L = 1, .1, .01:' % k, ['%.5f' % p2c(k, P, .5) for P in (1, .1, .01)])
one = gamma(2) / (4 * pi ** 3)                           # G_6(l; 0) l^4
print('one tower, k = 6: P^2 c -> 0, c(0) l^4 = %.6f' % one)

v = lambda k: pi ** (k / 2) / gamma(k / 2 + 1)
print('4D: K0/(v6 (2 pi)^6) = %.8f, 3/(8 pi^4) = %.8f' % (4 * pi ** 5 / (v(6) * (2 * pi) ** 6), 3 / (8 * pi ** 4)))
for name, B in (('cubic', np.eye(6)),
                ('D6', np.array([[1, 1, 0, 0, 0, 0], [1, -1, 0, 0, 0, 0], [0, 1, -1, 0, 0, 0], [0, 0, 1, -1, 0, 0], [0, 0, 0, 1, -1, 0], [0, 0, 0, 0, 1, -1.]]))):
    rng = np.random.default_rng(1)
    c = np.array(list(itertools.product((-2, -1, 0, 1, 2), repeat=6))) @ B
    c = c[(c ** 2).sum(1) <= 12]
    r = max(np.sqrt(((c - y) ** 2).sum(1).min()) for y in np.vstack([np.full(6, .5), np.eye(6)[0], rng.random((300, 6))]))
    print('%-6s torus: Vol / (v6 lmax^6) = %.4f <= 1' % (name, abs(np.linalg.det(B)) / (v(6) * r ** 6)))
