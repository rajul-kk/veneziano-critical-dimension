"""Checks for report.md on Theorem I: constant, tower share, counterexample to the averaging step, its repair. Usage: python -B -X utf8 check.py"""
import numpy as np
from math import pi, exp, e, log
from mpmath import mp, mpf, jtheta, mpc
from scipy.special import ive
from scipy.integrate import quad


def constant():
    """kappa^2 alpha'^2/g^4 from the loop and from Polchinski's brane formulas (13.3.22-25), with g_s = alpha' = 1."""
    loop = 1 / (4 * pi) ** 5 / (2 * pi) * (2 / pi)             # box measure * dT T^-2 = dw/(2 pi alpha') * int dw e^{-pi w P^2/2}
    kap2, gd2 = (2 * pi) ** 7 / 2, (2 * pi) ** 7
    bound = 1 / (2 ** 11 * pi ** 7)
    two = kap2 / (2 * gd2) ** 2                                # tr TT = 1/2 against tr TT = 1: g^2 = 2 g_D^2
    print('  loop, n = 2 / bound      %.6f' % (loop / bound))
    print('  type II D9 / bound       %.6f' % (two / bound))
    print('  type 0 (T -> T/sqrt2)    %.6f' % (two / 2 / bound))
    print('  type I SO(32) / bound    %.6f' % (1 / (4 * (2 * pi) ** 7) / bound))


def share(q=1e-4, N=8):
    """Coefficient of a13^2 at P^2 = 0, order q^0, per spin structure; complex theta arguments, no shifted functions."""
    mp.dps = 25
    q = mpf(q)
    half = mp.log(q) / (2 * mp.pi * 1j)                        # tau/2 in units where theta has period 1
    t1p = mp.pi * jtheta(1, 0, q, 1)
    eta12 = q * mp.fprod((1 - q ** (2 * n)) ** 12 for n in range(1, 6))
    out = []
    for nu in (3, 4, 2):
        zero = jtheta(nu, 0, q)
        S = lambda w: jtheta(nu, mp.pi * w, q) * t1p / (zero * jtheta(1, mp.pi * w, q))
        tot = 0
        for x in np.array([.13, .37, .71]):
            for y in np.array([.21, .58]):
                for r in (np.arange(N) + .5) / N:
                    x12, x34, rho = mpf(x), mpf(y), mpf(r) + half
                    tot -= S(x12) * S(x34) * (S(rho + x12 - x34) * S(rho) - S(rho + x12) * S(rho - x34))
        out.append(complex(tot * zero ** 4 / eta12 / mp.pi ** 4 / (6 * N)))
    print('  nu = 3, 4, 2:', *('%.4f' % z.real for z in out), ' expected 16 -16 0 (tower v = half of nu 3)')


# Counterexample, alpha' = 1, L = ln t. Tower: r t^2 E(L), E(x) = exp(-x P^2/2). Other states: t^2 g(L, P).
r, k, L0 = 1., 1., 6.


def g(L, P2):
    return k * (3 * L ** 2 - L ** 3 * P2 / 2) * np.exp(-L * P2 / 2) - r * np.exp(-L * P2 / 2) + e * r ** 4 / k ** 3 * L ** -6 * np.exp(-r * P2 / (2 * k * L))


def partial_waves():
    """Exact SO(7) coefficients of g on the sphere: exp(-x P^2/2) has coefficient (pos) F(x t/4), F = e^-K I_{l+5/2}(K) K^-5/2."""
    worst = np.inf
    for L in np.concatenate([np.linspace(L0, 30, 60), [40, 60, 100]]):
        t = exp(L)
        big = np.unique(np.concatenate([np.arange(400), np.floor(np.geomspace(400, 20 * (L * t) ** .5 + 401, 400))])) + 2.5
        lam = lambda K: ive(big, K) * K ** -2.5 if K < 1e6 else (2 * pi) ** -.5 * K ** -3. * np.exp(-(big ** 2 - .25) / (2 * K))
        K = L * t / 4
        nu = big
        # d/dL [L^3 F(Lt/4)] = L^2 (F/2 + K e^-K I' K^-5/2 - K F), with I' = I_{nu+1} + (nu/K) I_nu
        if K < 1e6:
            deriv = L ** 2 * K ** -2.5 * ((.5 + nu - K) * ive(nu, K) + K * ive(nu + 1, K))
        else:
            deriv = L ** 2 * (nu ** 2 - .25) / (2 * K) * lam(K)
        Kp = r * t / (4 * k * L)
        c = k * deriv - r * lam(K) + e * r ** 4 / k ** 3 * L ** -6 * lam(Kp)
        scale = np.abs(k * deriv) + r * lam(K) + 1e-300
        ok = lam(K) > 1e-250
        worst = min(worst, (c / scale)[ok].min())
    print('  smallest relative partial-wave coefficient of the other states: %.3f (must be >= 0)' % worst)


def averages():
    """Pointwise c(P) stays finite, while the averaged energy integral does not; weight P^5 (1-u)^7 (1+7u), u = P/lam."""
    prim = lambda L, P2: (k * L ** 3 + 2 * r / P2) * np.exp(-L * P2 / 2)   # primitive of g without the small last term
    extra = lambda P2, T: quad(lambda L: e * r ** 4 / k ** 3 * L ** -6 * exp(-r * P2 / (2 * k * L)), L0, T)[0]
    print('  P      others alone   tower alone    total c(P)')
    for P in (1., .3, .1, .03, .01):
        P2 = P * P
        o, v = -prim(L0, P2) + extra(P2, np.inf), 2 * r / P2 * exp(-L0 * P2 / 2)
        print('  %-5g %13.4f %13.4f %13.4f' % (P, o, v, o + v))
    x, w = np.polynomial.legendre.leggauss(4000)
    u, w = (x + 1) / 2, w / 2 * ((x + 1) / 2) ** 5 * (1 - (x + 1) / 2) ** 7 * (1 + 7 * (x + 1) / 2)
    w /= w.sum()
    print('  lam    average of c(P)   integral of averaged Im A up to L = 1e4/lam^2   tower part of it')
    for lam in (.3, .1, .03):
        P2, T = (lam * u) ** 2, 1e4 / lam ** 2
        ex = extra(0, np.inf)
        tower = 2 * r / P2 * (np.exp(-L0 * P2 / 2) - np.exp(-T * P2 / 2))
        tot = tower + prim(T, P2) - prim(L0, P2) + ex
        lim = tower - prim(L0, P2) + ex
        print('  %-5g %14.4f %22.4e %38.4e' % (lam, (w * lim).sum(), (w * tot).sum(), (w * tower).sum()))
    print('  growth constant sup_L L^3 E(L) P^6 =', *('%.4f' % max(L ** 3 * exp(-L * P * P / 2) * P ** 6 for L in np.geomspace(1, 1e7, 20000)) for P in (.1, .01)),
          '(P^-6: just fails to be integrable with P^5 dP; the string has P^-2 or less)')


if __name__ == '__main__':
    print('1. constant'); constant()
    print('2. share of the gluon tower'); share()
    print('3. counterexample to steps 2 to 5 with I2 at each fixed P'); partial_waves(); averages()
