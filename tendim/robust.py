"""How far the results survive when the string rules hold only approximately (ROBUST.md). Usage: python -X utf8 robust.py"""
import numpy as np
from scipy.optimize import linprog
from scipy.special import betaln

ZETA = np.pi ** 2 / 6
R = 1 / (2 * np.pi ** 2)                       # pole strength kappa_min^2 in the units of EXCHANGE.md, from Im A/S^2 -> pi R/4 = 1/(8 pi)
S = np.array([3.5, 9.5, 12.5, 16, 20, 30])
ALL = np.array([.0434, .04342, .04313, .04293, .04268, .04222])
SIX = np.array([1, .991, .957, .847, .662, .428])   # strict lower shares of the pairs fixed by six gluons


def smallest(eps, M=600, nodes=25):
    """Least F^4 coefficient over zeta(2) for integer levels and delay 1 - eps: min sum rho_m/m, rho_m >= |Q(m)|/m, Q of type pi eps."""
    m, ph = np.arange(1, M + 1), np.linspace(0, eps * np.pi, nodes)
    C, I = np.cos(np.outer(m, ph)), np.eye(M)
    A = np.block([[C, -I], [-C, -I], [ph[None] ** 2 / 2, (1. / m ** 2)[None]]])
    r = linprog(np.r_[-ph ** 2 / 2, 0 * m], A, np.r_[np.zeros(2 * M), ZETA], [np.r_[np.ones(nodes), 0 * m]], [1],
                [(-50, 50)] * nodes + [(0, None)] * M)
    return 1 + r.fun / ZETA


def strength(share):
    """(2/pi) int dS Im A/S^3 from S = 3.5 up to each S, in units alpha' kappa_min^2."""
    f = ALL * share
    return np.r_[0, np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(np.log(S)))] * 2 / np.pi / R


def floor(M, X=np.polynomial.legendre.leggauss(400)):
    """c(0) in units alpha' kappa_min^2 from the cut with two massless multiplets, four-gluon function M(a, c) at a, c > 0, alpha' = 1."""
    y, dy = np.linspace(np.log(1e-3), np.log(1e4), 1500, retstep=True)
    out = 0
    for s in np.exp(y):
        top = np.log(s + 1) + 30
        t = s / 2 * np.exp(-top * (X[0] + 1) / 2)
        out += np.pi / 6 * s ** 5 / 128 * (X[1] * top * 2 * t / s * (4 * t * (s - t) / s ** 2) ** 3 * M(t, s - t) ** 2).sum()
    return 2 / np.pi / R * out * dy


if __name__ == '__main__':
    for eps in (.05, .1, .2, .3, .5):
        print('delay %.2f: F^4 coefficient / string >= %.3f (integer levels), %.3f (any levels)' % (1 - eps, smallest(eps), (1 - eps) ** 2))
    print('S         ', S)
    print('all pairs ', strength(1).round(2))
    print('six gluons', strength(SIX).round(2))
    k = floor(lambda a, c: np.maximum(1 / (a * c) - 1, 0))
    print('two gluons: c(0) >= %.3f (exact: 1.378) / sqrt(F^4 coefficient); at the string value %.2f; string trees give %.2f' % (
        k, k / ZETA ** .5, floor(lambda a, c: np.exp(betaln(a, c)) / (a + c))))
