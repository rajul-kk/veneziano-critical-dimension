"""Checks for SIGMA.md: forward loop of the supersymmetric gluon tower. Usage: python -B -X utf8 sigma.py (alpha' = 1)."""
import importlib.util
from fractions import Fraction as Q
from math import pi

import numpy as np
from scipy.special import jv
from scipy.stats import qmc

J = 12


def lnchi(y, L, sg):
    """ln of the propagator on the open strip without its zero-mode constant; sg = +1 opposite edges, -1 same edge."""
    s = y * (L - y) / (2 * L) + np.log(1 + sg * np.exp(-y)) + np.log(1 + sg * np.exp(y - L))
    for j in range(1, J):
        s = s + np.log1p(sg * np.exp(-j * L - y)) + np.log1p(sg * np.exp(-(j + 1) * L + y))
    return s


def XY(L, x2, x3, x4):
    d = lambda a, b, sg: lnchi(np.abs(a - b) * L, L, sg)
    a, b = d(0, x3, 1) + d(x2, x4, 1), d(0, x4, 1) + d(x2, x3, 1)
    return a - b, d(0, x2, -1) + d(x3, x4, -1) - a


def points(m=19, seed=1):
    u = qmc.Sobol(4, seed=seed).random_base2(m).clip(1e-9, 1 - 1e-9)
    return u


def laplace_vs_levels():
    """int_{X>0} X e^{-tau X} over the moduli = (1/pi) int D(t)/t^2/(t + tau)^2 dt, D from the open-string levels."""
    spec = importlib.util.spec_from_file_location('disc', '../independent/attack66/disc.py')
    disc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(disc)
    VS = disc.pieces('vs')
    g, w = np.polynomial.legendre.leggauss(16)
    T = 12.5
    t, w = T * (g + 1) / 2, T * w / 2
    D = np.array([disc.disc(S, VS)[0] / S ** 2 for S in t])
    u = points()
    x, L0 = u[:, 1:].T, 3.                              # below L0 use the leading closed form, dL / L^2 = dl / (2 pi^2)
    X, _ = XY(L0 / u[:, 0], *x)
    c = lambda a: np.cos(2 * pi * a)
    r = u[:, 0] * np.exp(-2 * pi ** 2 / L0)
    Xc = 2 * r * (c(x[2]) + c(x[0] - x[1]) - c(x[1]) - c(x[0] - x[2]))
    for tau in (1., 2., 4.):
        h = lambda z: z.clip(0) * np.exp(-tau * z.clip(0))
        mod = h(X).mean() / L0 + (h(Xc) / u[:, 0]).mean() / (2 * pi ** 2)
        lev = ((w * D / (t + tau) ** 2).sum() + 1 / (4 * pi) / (T + tau)) / pi
        print('tau %.0f  moduli %.6f  levels + tail %.6f' % (tau, mod, lev))
        assert abs(mod / lev - 1) < .02


def closed_end():
    """Near X = 0: X = 2 r f(angles), Y = -(1/2) ln(1/r) + O(1), measure dl d^3x / (2 pi^2), l = 2 pi^2 / L."""
    rng = np.random.default_rng(0)
    x = rng.random((3, 2000))
    for l in (6., 9., 12.):
        X, Y = XY(np.full(2000, 2 * pi ** 2 / l), *x)
        c = lambda a: np.cos(2 * pi * a)
        f = c(x[2]) + c(x[0] - x[1]) - c(x[1]) - c(x[0] - x[2])
        s = np.log(4 * np.abs(np.sin(pi * x[0]) * np.sin(pi * (x[1] - x[2]))))
        ex, ey = np.abs(X * np.exp(l) / 2 - f).max(), np.abs(Y + l / 2 - s).max()
        print('l %4.1f  max error of X/(2r): %.1e   of Y + l/2 - ln 4 sin sin: %.1e' % (l, ex, ey))
    assert ex < 1e-2 and ey < 1e-2


def flow():
    """Order 1,3,2,4 with gaps a,b,c,d: scaling a,c up and b,d down raises X by at least half of (ac+bd)/L if ac+bd >= 4L."""
    rng = np.random.default_rng(1)
    L = 10 ** rng.uniform(1.2, 2.3, 200000)
    g = rng.dirichlet(np.full(4, .6), L.size).T * L
    s = (g[0] * g[2] + g[1] * g[3]) / L
    g, L, s = g[:, s >= 4], L[s >= 4], s[s >= 4]

    def X(e):
        h = g * np.array([1 + e, 1 - e, 1 + e, 1 - e])[:, None]
        a, b, c, d = h / h.sum(0)
        return XY(h.sum(0), a + b, a, a + b + c)[0]
    rate = (X(1e-4) - X(-1e-4)) / 2e-4 / s
    print('flow: %d points, smallest rate / ((ac+bd)/L) = %.3f' % (L.size, rate.min()))
    assert rate.min() > .5


def smearing():
    """The averaging profile times (1 + eps P^2) keeps a positive transform in six dimensions for |eps| <= 1/2 (lambda = 1)."""
    g, w = np.polynomial.legendre.leggauss(400)
    P, w = (g + 1) / 2, w / 2
    b = np.linspace(.01, 150, 6000)
    ker = jv(2, np.outer(b, P)) / np.outer(b, P) ** 2 * (P ** 5 * (1 - P) ** 7 * (1 + 7 * P) * w)
    A, B = ker.sum(1), (ker * P ** 2).sum(1)
    print('smearing: min transform * b^9 %.2e, max |P^2 part| / main %.2f' % ((A * b ** 9)[600:].min(), np.abs(B / A).max()))
    assert A.min() > 0 and np.abs(B / A).max() < 2


def constants():
    """Coefficients of g^4/(pi^7 alpha'^2): v + s tower with colour trace 1, against anomaly and disk."""
    lower = 2 * Q(1, 2 ** 11) * 2                      # two towers, trace 1 in units of 1/2
    disk = Q(1, 4)                                     # g^2 pi^2 alpha'^2 / 4
    anomaly = Q(1, 2 ** 11)                            # g^6 / (2^11 pi^5 kappa^2)
    print('kappa^2 alpha\'^2 pi^7 / g^4: loop', lower, ' anomaly/disk', anomaly / disk)
    assert lower == anomaly / disk == Q(1, 2 ** 9)


if __name__ == '__main__':
    constants()
    smearing()
    flow()
    closed_end()
    laplace_vs_levels()
