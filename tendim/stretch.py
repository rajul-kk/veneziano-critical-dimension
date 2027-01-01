"""Checks for STRETCH.md. Usage: python -B -X utf8 stretch.py (seconds)"""
import numpy as np
from scipy.integrate import quad

# 1. one tower with mass offset m: loop over w against exp(-2 pi m P)/P, alpha' = 1
for P, m in ((.2, .5), (.7, .3)):
    val = np.pi / 2 * quad(lambda v: 2 * np.sqrt(8) * np.pi * np.exp(-np.pi * P * P * v * v / 2 - 2 * np.pi * m * m / v ** 2), 0, np.inf)[0]
    print('loop %.8f, 2 pi^2 exp(-2 pi m P)/P = %.8f' % (val, 2 * np.pi ** 2 * np.exp(-2 * np.pi * m * P) / P))

# 2. D3 branes: K0 = 4 pi^5 g^4 with g^2 = 4 pi gs against kappa10^2 = (2 pi)^7 gs^2/2
print('4D: K0 = %.6f, kappa10^2 = %.6f' % (4 * np.pi ** 5 * (4 * np.pi) ** 2, (2 * np.pi) ** 7 / 2))

# 3. open side against closed side, and the bounds of Theorem GG; L = 2 C2/kappa^2 = 1
n = np.arange(1, 4001)


def test(name, ell, mult, mu, r):
    P = np.array([.3, 1., 4.])
    opened = 1 + (mult * np.exp(-np.outer(P, ell))).sum(1)
    closed = 2 * (1 / P + (r * P[:, None] / (P[:, None] ** 2 + mu ** 2)).sum(1))
    l1 = ell[mult > 0].min()
    M = mu[r > 1e-12]
    up = max(1 + r[mu <= m].sum() - m / np.pi - 1 / l1 for m in M[:300])
    lo = min(1 + r[mu < m].sum() - m / np.pi + 1 / l1 for m in M[:300])
    print('%-18s open/closed %s; l1 = %.3f <= 1; mu1 = %.3f <= %.3f; excess above %.3f <= 0, below %.3f >= 0' % (
        name, np.round(opened / closed, 4), l1, M.min(), np.pi * (1 + 1 / l1), up, lo))


test('circle', n * 1., 0 * n + 2, 2 * np.pi * n, 0 * n + 2)
for y in (.1, .3, .5):
    ell = np.concatenate([2. * n, 2. * n - 2 + 2 * y, 2. * n - 2 * y])
    mult = np.concatenate([0 * n + 2, 0 * n + 1, 0 * n + 1])
    test('interval y=%.1f' % y, ell, mult, np.pi * n, 2 * np.cos(np.pi * n * y) ** 2)
