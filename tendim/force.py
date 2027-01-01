"""Checks for FORCE.md: exchange rule for arbitrary legs, the averaged sum rule, and the massless pole of the one-loop four-gluon amplitude. Usage: python -X utf8 force.py"""
import numpy as np
from math import gamma, pi, sqrt
from scipy.special import eval_gegenbauer, gammaln
from mpmath import mp, mpf, beta, cos, sin, nstr

rng = np.random.default_rng(8)


def massive_legs():
    """Gluon 1 inserted in (X, 2, X') with the three slots given by Euler integrals; both relations, for generic masses."""
    mp.dps = 30
    worst = 0
    for _ in range(20):
        sx, s2 = (mpf(x) for x in rng.uniform(-.9, .9, 2))     # sigma_X, sigma_2; sigma_X' is minus their sum
        p, r = (int(x) for x in rng.integers(0, 3, 2))         # integer shifts from the vertex operators of X and 2
        A0 = beta(sx + p + 1, s2 + r + 1)                      # X 1 2 X'
        A1 = beta(-sx - s2 - p - r - 1, s2 + r + 1) * (-1) ** int(r)
        A2 = beta(sx + p + 1, -sx - s2 - p - r - 1) * (-1) ** int(p)
        for f in (cos, sin):                                   # slots at 0, sigma_2 and -sigma_X
            worst = max(worst, abs(f(mpf(0)) * A0 + f(mp.pi * s2) * A1 + f(-mp.pi * sx) * A2))
    return nstr(worst, 2)


def theta(n, z, q):
    """Jacobi theta functions, z in units of pi, nome q, enough terms for q < 0.1."""
    k = np.arange(8)
    if n < 3:
        c = 2 * q ** ((k + .5) ** 2)
        return sum(c[j] * ((-1) ** j * np.sin((2 * j + 1) * pi * z) if n == 1 else np.cos((2 * j + 1) * pi * z)) for j in k)
    return 1 + sum(2 * (-1) ** (j * (n == 4)) * q ** (j * j) * np.cos(2 * j * pi * z) for j in k[1:])


def massless(nu, a, a13, q=1e-3, N=48):
    """Order q^0 of the spin-structure nu integrand times the momentum factor, averaged over positions; tachyon part removed with q -> -q."""
    x = (np.arange(N) + .5) / N
    x12, x34, rho = np.meshgrid(x, x, x, indexing='ij')
    pos = {(1, 3): rho + x12 - x34, (1, 4): rho + x12, (2, 3): rho - x34, (2, 4): rho}
    aa = {(1, 3): a13, (2, 4): a13, (1, 4): -a - a13, (2, 3): -a - a13}
    t1p = 2 * pi * q ** .25 * (1 - 3 * q ** 2 + 5 * q ** 6)
    swap = {2: 3, 3: 2, 4: 1}                                  # shift by half a period
    zero = theta(nu, 0., q)

    def S(p):
        if p in pos:
            sign = 1 if nu == 4 else -1j
            return sign * theta(swap[nu], pos[p], q) * t1p / (zero * theta(4, pos[p], q))
        z = x12 if p == (1, 2) else x34
        return theta(nu, z, q) * t1p / (zero * theta(1, z, q))
    P = lambda z: pi ** 2 / np.sin(pi * z) ** 2 - 8 * pi ** 2 * sum(n * q ** (2 * n) / (1 - q ** (2 * n)) * np.cos(2 * pi * n * z) for n in range(1, 6))
    s12, s34 = S((1, 2)), S((3, 4))
    B = (P(x12) * P(x34) - a * s34 ** 2 * P(x12) - a * s12 ** 2 * P(x34)
         + s12 * s34 * (a * a * s12 * s34 - a13 ** 2 * S((1, 3)) * S((2, 4)) + (a + a13) ** 2 * S((1, 4)) * S((2, 3))))
    kn = np.abs(theta(1, x12, q) * theta(1, x34, q) / (4 * q ** .5)) ** a
    for p, e in aa.items():
        kn = kn * theta(4, pos[p], q) ** e
    eta12 = q * np.prod([(1 - q ** (2 * n)) ** 12 for n in range(1, 6)])
    return (zero ** 4 / eta12 * B * kn).mean() / pi ** 4


def pole():
    """Massless coefficient per spin structure against the closed formula, at a = 4 where the position integrals converge."""
    a, a13 = 4., .7
    I = lambda y: gamma((y + 1) / 2) / (sqrt(pi) * gamma(y / 2 + 1))    # average of sin^y
    lead = ((1 - a) * I(a - 2)) ** 2
    formula = 8 * (lead + 2 * a * (1 - a) * I(a - 2) * I(a) + (a13 ** 2 + (a + a13) ** 2) * I(a) ** 2)
    q = 1e-3
    print('   nu = 3 and 4, order 1/q:', *(np.round(massless(n, a, a13).real * q, 5) for n in (3, 4)), ' formula', round(lead, 5))
    three, four = massless(3, a, a13).real, massless(4, a, a13).real
    print('   nu = 3 minus nu = 4, order q^0, halved:', round((three - four) / 2, 4), ' formula', round(formula, 4))
    two = lambda y: massless(2, y, a13).real
    cc = 16 * ((I(a - 2) * (1 - a) + a * I(a)) ** 2)
    print('   nu = 2:', round(two(a), 4), ' formula', round(cc, 4), '(vanishes at a = 0)')
    f = lambda y: 8 * (((1 - y) * I(y - 2)) ** 2 + 2 * y * (1 - y) * I(y - 2) * I(y) + (a13 ** 2 + (y + a13) ** 2) * I(y) ** 2)
    print('   continued to a = 0: per structure', round(f(1e-7), 5), ' 16 a13^2 =', round(16 * a13 ** 2, 5))


def smearing():
    """Smallest averaged weight of an SO(7) partial wave, times its natural decay (1+b)^9, over energies t > lam^2; must be positive."""
    x, w = np.polynomial.legendre.leggauss(300)
    r, w = (x + 1) / 2, w / 2
    low = np.inf
    for lam in (.03, .3, 1., 3.):
        for ratio in (1.01, 1.5, 2, 3, 5, 10, 30, 100, 1e3, 1e4, 1e5):
            t, P2 = ratio * lam ** 2, (lam * r) ** 2
            l = np.unique(np.linspace(0, 20 * sqrt(ratio) + 5, 120).astype(int))[:, None]
            z = (t - P2 / 2) ** 2
            kernel = (1 - P2 / 2 / t) * (t * t + 1) * (t * t + 2) / ((z + 1) * (z + 2))
            wave = eval_gegenbauer(l, 2.5, 1 - 2 * P2 / t) / np.exp(gammaln(l + 5) - gammaln(l + 1) - gammaln(5))
            weight = (w * r ** 5 * (1 - r) ** 7 * (1 + 7 * r) * kernel * wave).sum(1)
            low = min(low, (weight * (1 + 2 * (l[:, 0] + 2.5) / sqrt(ratio)) ** 9).min())
    return low


def strength():
    """kappa^2 alpha'^2 / g^4 from the loop, against the D-brane relation of the literature."""
    loop = 1 / ((4 * pi) ** 5 * 2 * pi) * 2 / pi
    known = 1 / (2 * (2 * pi) ** 7) / 4                        # g_D^2 = g^2 / 2 in the convention tr T T = 1/2
    return loop, known


if __name__ == '__main__':
    print('1. exchange relations with massive legs, largest error', massive_legs())
    print('2. massless pole between the two edges')
    pole()
    print('3. averaged sum rule, smallest scaled weight of a partial wave: %.2e (positive)' % smearing())
    print('4. kappa^2 alpha\'^2/g^4 with one fermion tower: loop %.6e, D-branes %.6e' % strength())
