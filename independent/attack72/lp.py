"""Certified two-sided bounds on the F^4 coefficient / string for integer levels and decay rate pi tau. Usage: python -B -X utf8 lp.py [tau ...]

Dual: t (-phi^2/2) = h0 + sum h_m cos(m phi) near |phi| <= pi eps with |h_m| <= (1-t)/m^2 gives X >= t z2 + h0, any sign of t (upper side: |h_m| <= (t-1)/m^2, X <= t z2 + h0). Primal: explicit Q."""
import sys
import numpy as np
from scipy.optimize import linprog

Z = np.pi ** 2 / 6


def primal(eps, sign, M=500, nodes=25, box=50):
    """Explicit Q = sum c cos(phi a); returns X/Z with the constraint tail beyond M bounded by sum|c|/M."""
    m, ph = np.arange(1, M + 1), np.linspace(0, eps * np.pi, nodes)
    C, I = np.cos(np.outer(m, ph)) / m[:, None], np.eye(M)          # variables scaled: r_m = |Q(m)|/m
    A = np.block([[C, -I], [-C, -I], [ph[None] ** 2 / 2, (1. / m)[None]]])
    r = linprog(np.r_[-sign * ph ** 2 / 2, 0 * m], A, np.r_[np.zeros(2 * M), Z], [np.r_[np.ones(nodes), 0 * m]], [1],
                [(-box, box)] * nodes + [(0, None)] * M, method='highs')
    if r.status:
        return np.nan, r.message, 0
    c = r.x[:nodes]
    n = np.arange(1, 200001)
    q = sum(x * np.cos(p * n) for x, p in zip(c, ph) if abs(x) > 1e-13)
    X = Z - (c * ph ** 2).sum() / 2
    gap = (np.abs(q) / n ** 2).sum() + np.abs(c).sum() / 2e5 - X     # <= 0 needed
    return X / Z, 'max|c| %.1f' % np.abs(c).max(), gap / Z


def dual(eps, sign, K=100, M=1000, lead=0.):
    """h'' = -t up to pi e, e = eps + lead, then a step density of box width pi/K plus a mass at pi; every m is covered."""
    p, e = np.pi, eps + lead
    n = max(1, round(K * (1 - e)))
    x = p * np.r_[0, np.linspace(e, 1, n + 1)]                       # edges of the steps; the first step has height -t
    f = lambda u: -(p - u) ** 3 / 3
    h0 = np.r_[(f(x[1:]) - f(x[:-1])) / (2 * p), 0]
    mean = np.r_[np.diff(x), 1]

    def coef(m):
        s = np.sin(np.outer(m, x)) / m[:, None]
        return 2 / p * np.c_[s[:, :1] - s[:, 1:2], s[:, 2:] - s[:, 1:-1], np.cos(p * m)]   # first column is -t
    U = coef(np.arange(1, M + 1))
    h0[0], mean[0] = -h0[0], -mean[0]                                # variables: t, heights, mass
    st = np.zeros(len(h0)); st[0] = sign
    r = linprog(-sign * (h0 + Z * st * sign), np.r_[U + st, -U + st], sign * np.ones(2 * M), mean[None], [0],
                [(None, None)] * len(h0), method='highs')
    if r.status:
        return np.nan, r.message
    y = r.x
    y[-1] -= mean @ y                                               # restore the zero mean exactly
    m = np.arange(1, 100001)
    B = max(np.abs(coef(q) @ y).max() for q in np.array_split(m, 200))
    d = np.r_[-y[0], y[1:-1], 0]
    B = max(B, 2 / p * (abs(y[-1]) + np.abs(np.diff(d)).sum() / m[-1]))   # all larger m
    s = 1 / (B + y[0]) if sign > 0 else 1 / (y[0] - B)              # rescale so that the inequality holds for every m
    return s * (y[0] * Z + h0 @ y) / Z, 't %.3f' % (s * y[0])


if __name__ == '__main__':
    for tau in map(float, sys.argv[1:] or (.95, .9, .8, .7, .5)):
        eps = 1 - tau
        for sign, name in ((1, 'least'), (-1, 'largest')):
            a, d = primal(eps, sign), [dual(eps, sign, K) for K in (100, 200)]
            print('tau %.3f %-7s primal %.5f (%s, violation %.1e)  dual K=100 %.5f (%s) K=200 %.5f (%s)' % (tau, name, a[0], a[1], a[2], *d[0], *d[1]), flush=True)
