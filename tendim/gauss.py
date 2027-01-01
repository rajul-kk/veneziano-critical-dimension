"""Checks for GAUSS.md: the constant in kappa^2 a V' = (2 pi)^(5-d) e^6/2, two ways, the averaging convention of the Ward identity, and the radii of Theorem OO. Usage: python -B -X utf8 gauss.py (seconds)"""
from itertools import permutations
from math import gamma, pi
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import jv

# one-loop W multiplet in a constant field: 6 + 2 cos 2x - 8 cos x = x^4 + ..., x / sin x = 1 + ...
x = sp.symbols('x')
print('multiplet sum:', sp.series((6 + 2 * sp.cos(2 * x) - 8 * sp.cos(x)) * x / sp.sin(x), x, 0, 6))


def rhs(ef, abcd, q):
    """Coefficients of F in c1 d_ef F_abcd + c2 d_e)(a F_bcd)(f + c3 d_(ab F_cd)ef, symmetrised with weight one."""
    out, d = {}, lambda u, v: sp.Integer(u == v)
    e, f = ef
    for a, b, c, g in permutations(abcd):
        for key, val in (((a, b, c, g), sp.Rational(2 - q, 4) * d(e, f)),
                         ((b, c, g, f), sp.Rational(4 - q, 2) * d(e, a)), ((b, c, g, e), sp.Rational(4 - q, 2) * d(f, a)),
                         ((c, g, e, f), 3 * d(a, b))):
            key = tuple(sorted(key))
            out[key] = out.get(key, 0) + val / 24
    return {k: v for k, v in out.items() if v}


# the trace must give D.D F_tr = (6 - q)(p + 4)/4 F_tr (eq. 3.27 of 1702.01926); test on F_abcd = d_(ab d_cd)
for p, q in ((3, 1), (4, 6), (5, 4)):
    F = lambda k: sp.Rational((k[0] == k[1]) * (k[2] == k[3]) + (k[0] == k[2]) * (k[1] == k[3]) + (k[0] == k[3]) * (k[1] == k[2]), 3)
    lhs = sum(v * F(k) for a in range(p) for c in range(p) for e in range(p) for k, v in rhs((e, e), (a, a, c, c), q).items())
    tr = sum(F((a, a, c, c)) for a in range(p) for c in range(p))
    assert lhs == sp.Rational((6 - q) * (p + 4), 4) * tr
print('trace of the Ward identity: agrees')

# Delta_phi F_iijj = 4 kappa^2 (F_iiii/2 + ...); F_iiii = a/8, F_iijj = W loop; flux of |phi|^(d-8) in k = 10 - d dimensions
e, V, al, gs = 1.3, 2.9, .37, .013
for d in range(4, 10):
    k = 10 - d
    c = rhs((0, 0), (0, 0, 1, 1), k)
    assert c[0, 0, 0, 0] == sp.Rational(1, 2)
    flux = 4 * pi ** (5 - d) * 2. ** -d * e ** 6              # times e^-k, which turns the volume of phi into V'
    if d < 8:                                                # same number from the loop itself
        loop = gamma(4 - d / 2) * (4 * pi) ** (-d / 2) * (k - 2) * 2 * pi ** (k / 2) / gamma(k / 2) * e ** 6
        assert abs(loop / flux - 1) < 1e-12
    ward = flux / (4 * float(c[0, 0, 0, 0]) / 8) / V
    pp, T = d - 1, 1 / (2 * pi * al)                          # D-branes on a torus: tension, charge, Newton's constant
    tau = 1 / ((2 * pi) ** pp * al ** ((pp + 1) / 2) * gs)
    e2, kap = T ** 2 / tau, .5 * (2 * pi) ** 7 * al ** 4 * gs ** 2 / V
    brane = kap * (1 / tau) * V * T ** k / e2 ** 3
    print('d = %d: Ward identity / formula %.12f, D-branes / formula %.12f, coefficient of F_iijj: %s' % (
        d, ward * V / e ** 6 / (.5 * (2 * pi) ** (5 - d)), brane / (.5 * (2 * pi) ** (5 - d)), c.get((0, 0, 1, 1), 0)))

# Theorem OO: R1 and R2 in Planck units on H^k of curvature -1, against their small-eta form
def radial(k, nu, rmax):
    """Radial solution of Laplacian A = nu A on H^k with A(0) = 1."""
    r0 = 1e-6
    return solve_ivp(lambda r, y: [y[1], nu * y[0] - (k - 1) / np.tanh(r) * y[1]], (r0, rmax),
                     [1 + nu * r0 ** 2 / (2 * k), nu * r0 / k], rtol=1e-10, atol=1e-12, dense_output=True).sol


for k in range(1, 7):
    mu, lam, top = 12 - 3 * k, 30 - 5 * k, 1 / (8 * (9 - k))
    assert abs(top * lam - (1 / 4 + mu * top)) < 1e-14        # F = top * a solves both equations
    j = brentq(lambda z: jv(k / 2 - 1, z), 1.5, 1.6 + .75 * k)
    line = []
    for eta in (1e-4, top / 2):
        r1_flat, r2_flat = 2 * j * eta ** .5, (8 * k * eta) ** .5
        first = radial(k, mu - 1 / (4 * eta), 4 * r1_flat)
        grid = np.linspace(1e-6, 4 * r1_flat, 4000)
        n = np.argmax(first(grid)[0] < 0)
        r1 = brentq(lambda r: first(r)[0], grid[n - 1], grid[n])
        A, B = radial(k, mu, 6), radial(k, lam, 6)
        r2 = brentq(lambda r: A(r)[0] / B(r)[0] - 1 + eta / top, 1e-6, 6)
        line.append('%.4f %.4f %.3f' % (r1 / r1_flat, r2 / r2_flat, r1 + r2))
    print('k = %d, threshold 1/%d: R1, R2 against small-eta form and kappa (R1 + R2), at eta = 1e-4: %s; at half the threshold: %s' % (k, round(1 / top), *line))
