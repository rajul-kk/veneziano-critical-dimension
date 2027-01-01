"""Checks for the attack on Theorem NN: heterotic SO(32) one-loop test, dilaton-weight test, selection rule. Usage: python -B -X utf8 check.py (seconds)"""
from itertools import permutations
from math import gamma, pi, sqrt
import numpy as np
import sympy as sp

# 1. Type I with 16 sheets on T^k/Z2, computed in its heterotic SO(32) dual from the one-loop F^4 integral.
# Lattice D16+ = O_16 + S_16: moments of Q_i, Q_j, with polynomial exp(-Laplacian/(8 pi t2)) Q_a Q_b Q_c Q_d.
n = np.arange(-9, 10)


def integrands(t):
    q, t2 = np.exp(2j * pi * t), t.imag
    m = np.zeros((4,) + t.shape, complex)                    # <1>, <Qi^2>, <Qi^4>, <Qi^2 Qj^2>
    for shift, sign in ((0, 1), (0, -1), (.5, 1)):
        x = n + shift
        w = [sum(sign ** abs(int(a)) * v ** p * np.exp(1j * pi * t * v * v) for a, v in zip(n, x)) for p in (0, 2, 4)]
        m += .5 * np.array([w[0] ** 16, w[0] ** 15 * w[1], w[0] ** 15 * w[2], w[0] ** 14 * w[1] ** 2])
    delta = q * np.prod([(1 - q ** l) ** 24 for l in range(1, 40)], axis=0)
    iiii = m[2] - 3 * m[1] / (2 * pi * t2) + 3 * m[0] / (16 * pi ** 2 * t2 ** 2)
    iijj = m[3] - m[1] / (2 * pi * t2) + m[0] / (16 * pi ** 2 * t2 ** 2)
    return iiii / delta, iijj / delta


g, w = np.polynomial.legendre.leggauss(60)
t1 = .5 * g[:, None]
lo = np.sqrt(1 - t1 ** 2)
t2 = lo + (1 - lo) * (g[None, :] + 1) / 2                     # part of the fundamental domain below t2 = 1
meas = .5 * w[:, None] * w[None, :] * (1 - lo) / 2 / t2 ** 2
low = [float((f * meas).sum().real) for f in integrands(t1 + 1j * t2)]
high = [60 - 3 * 60 / (2 * pi) / 2 + 3 * 504 / (16 * pi ** 2) / 3, 4 - 60 / (2 * pi) / 2 + 504 / (16 * pi ** 2) / 3]
Iiiii, Iiijj = low[0] + high[0], low[1] + high[1]
print('heterotic integrals over the fundamental domain: iiii / 16 pi = %.10f, iijj = %.1e' % (Iiiii / (16 * pi), Iiijj))
assert abs(Iiiii / (16 * pi) - 1) < 1e-8 and abs(Iiijj) < 1e-8

e, vol, alpha = 1.3, 7.1, .37                                 # vol: lattice volume factor of the trivial orbit
for d in range(4, 10):
    k = 10 - d
    ch = sqrt(2 / alpha)                                      # W mass = ch |Q_R|, from alpha' m^2 = 2 Q_R^2
    kappa = e / ch                                            # g^2 = 4 kappa^2/alpha', g^2 = 2 e^2
    loop = e ** 4 * (4 * pi) ** (-d / 2) * ch ** (2 - k)      # field theory W loop / Gamma(k/2 - 1)
    norm = loop / (2 * (2 * pi) ** (1 - k / 2))               # normalises the integral: +-Q roots near Q_R = 0
    a = 8 * norm * vol * Iiiii
    Vprime = ch ** k * 2 ** (-k / 2) / (2 * vol)              # T^k/Z2: half of the torus of Wilson lines
    ratio = kappa ** 2 * a * Vprime / ((2 * pi) ** (5 - d) * e ** 6 / 2)
    print('d = %d: heterotic value / formula of part 2 = %.10f' % (d, ratio))
    assert abs(ratio - 1) < 1e-8


# 2. The Ward identity on the tree-type tensor F = delta_(ab delta_cd): fails unless k = 6.
def dl(*x):
    return sp.Rational(int(x[0] == x[1]))


def F(a, b, c, g):
    return (dl(a, b) * dl(c, g) + dl(a, c) * dl(b, g) + dl(a, g) * dl(b, c)) / 3


for k in range(1, 7):
    s = 0
    for a, b, c, g in permutations((0, 0, 1, 1)):             # e = f = i, abcd = iijj
        s += (sp.Rational(2 - k, 4) * F(a, b, c, g) + (4 - k) * dl(0, a) * F(b, c, g, 0) + 3 * dl(a, b) * F(c, g, 0, 0)) / 24
    print('k = %d: residual of the identity on a moduli-independent (tree-type) F^4 term: %s' % (k, s))
    assert s == sp.Rational(6 - k, 4)

# 3. Three-point amplitude of two vector multiplets and a multiplet of top helicity h: total helicity must be an integer.
for name, h in (('vector', 1), ('gravitino', sp.Rational(3, 2)), ('gravity', 2)):
    totals = {2 + h - sp.Rational(deg, 2) for deg in (4, 8)}
    print(name, 'multiplet: total helicity', sorted(totals), 'allowed' if all(x.is_integer for x in totals) else 'forbidden')
