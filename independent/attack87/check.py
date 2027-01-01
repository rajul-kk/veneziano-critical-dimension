"""Checks for the attack on Theorem OO: heterotic one-loop F^4 near the large-radius cusp, sharp threshold and radius. Usage: python -B -X utf8 check.py (seconds)"""
from itertools import product
from math import sqrt
import mpmath as mp
import numpy as np

mp.mp.dps = 40
# 1. Heterotic SO(32) on a circle, d = 9, k = 1. Trivial plus degenerate orbits of the one-loop integral; the rest is
# exponentially small in R^2 at large R. Metric dR^2/R^2 + dA^2/(2 R^2) in units theta = kappa phi.

def msum(x, n, odd):
    """Sum over m != 0 of m^-n exp(2 pi i m x), times -i when n is odd."""
    x = mp.mpf(x) % 1
    val = -(2j * mp.pi) ** n * mp.bernpoly(n, x) / mp.factorial(n)
    return mp.re(val * (-1j if odd else 1))


def moment(R, A, legs):
    """Integral with four insertions; each leg is (component along u, vector of Cartan components as a dict)."""
    idx, total = range(4), mp.mpf(0)
    charges = {}
    active = sorted({0, 1} | {c for _, v in legs for c in v})
    n = len(active)
    for r in product((-1, 0, 1), repeat=n):                   # roots +-e_a +- e_b of SO(32), split by active Cartans
        w = sum(map(abs, r))
        mult = {0: 24 + 2 * (16 - n) * (15 - n), 1: 2 * (16 - n), 2: 1}.get(w, 0)
        if mult:
            charges[r] = mult
    # contractions along u cancel in the resummation (checked below)
    dot = lambda a, b: sum(v * b[1].get(c, 0) for c, v in a[1].items())
    pairings = [((), 1)] + [(((a, b),), -1) for a in idx for b in idx if a < b] + [
        (((0, 1), (2, 3)), 1), (((0, 2), (1, 3)), 1), (((0, 3), (1, 2)), 1)]
    for pairs, sign in pairings:
        rest = [a for a in idx if all(a not in p for p in pairs)]
        pre = mp.mpf(sign)
        for a, b in pairs:
            pre *= dot(legs[a], legs[b]) / (4 * mp.pi)
        if not pre:
            continue
        for picks in product((0, 1), repeat=len(rest)):       # 1: the u component, i m R/(sqrt 2 t2)
            p = sum(picks)
            coef = pre
            for a, u in zip(rest, picks):
                if u:
                    coef *= legs[a][0]
            if not coef:
                continue
            n_t = 1 + p + len(pairs)                          # integral of t2^(-1-n_t) exp(-pi R^2 m^2/t2)
            for r, mult in charges.items():
                q = mp.mpf(mult)
                for a, u in zip(rest, picks):
                    if not u:
                        q *= sum(v * r[active.index(c)] for c, v in legs[a][1].items())
                if not q:
                    continue
                phase = sum(r[active.index(c)] * A.get(c, 0) for c in active)
                s = msum(phase, 2 * n_t - p, p % 2)
                sgn = {0: 1, 1: -1, 2: -1, 3: 1, 4: 1}[p]       # i^p, with the i of odd sums absorbed
                total += coef * q * sgn * R * (R / mp.sqrt(2)) ** p * mp.gamma(n_t) * (mp.pi * R * R) ** -n_t * s
    quart = sum(mp.fprod(leg[1].get(c, 0) for leg in legs) for c in active)
    return total + 16 * mp.pi * R * quart                     # trivial orbit


U, J = (mp.mpf(1), {}), (mp.mpf(0), {1: mp.mpf(1)})
second = lambda f, h: (-f(-2 * h) + 16 * f(-h) - 30 * f(0) + 16 * f(h) - f(2 * h)) / (12 * h * h)

# rule for u: at zero winding the contraction -1/(4 pi t2) cancels in the resummation over the momentum n
t, rad, n = .7, 1.6, np.arange(-60, 61)
left = ((n ** 2 / (2 * rad ** 2) - 1 / (4 * np.pi * t)) * np.exp(-np.pi * t * n ** 2 / rad ** 2)).sum()
right = rad / sqrt(t) * (-(n * rad / t) ** 2 / 2 * np.exp(-np.pi * rad ** 2 * n ** 2 / t)).sum()
left4 = ((n ** 4 / (4 * rad ** 4) - 6 * n ** 2 / (2 * rad ** 2) / (4 * np.pi * t) + 3 / (4 * np.pi * t) ** 2)
         * np.exp(-np.pi * t * n ** 2 / rad ** 2)).sum()
right4 = rad / sqrt(t) * ((n * rad / t) ** 4 / 4 * np.exp(-np.pi * rad ** 2 * n ** 2 / t)).sum()
print('rule for u insertions: %.10f %.10f' % (left / right, left4 / right4))
assert abs(left / right - 1) < 1e-9 and abs(left4 / right4 - 1) < 1e-9

# 1a. leaf of the graviphoton direction u: a straight line into the cusp
A = {0: mp.mpf('.31'), 1: mp.mpf('.12')}
uuuu, uujj = (lambda s: moment(3 * mp.exp(s), A, [U] * 4)), (lambda s: moment(3 * mp.exp(s), A, [U, U, J, J]))
r1 = second(uuuu, mp.mpf('1e-5')) / 4 / (mp.mpf(25) / 4 * uuuu(0))
r2 = second(uujj, mp.mpf('1e-5')) / 4 / (uuuu(0) / 2 + mp.mpf(9) / 4 * uujj(0))
print('u leaf: identity for F_uuuu %.10f, for F_uujj %.10f' % (r1, r2))
for R in (3, 30, 300):
    print('   R = %3d: |F_uujj| / 8 F_uuuu = %.4g' % (R, abs(moment(R, A, [U, U, J, J]) / moment(R, A, [U] * 4) / 8)))
# a Wilson line where the slowly decaying part of F_uujj vanishes
root = mp.findroot(lambda y: moment(mp.mpf(10) ** 8, {0: mp.mpf('.31'), 1: y}, [U, U, J, J]) * 10 ** 24, (.2, .3), solver='anderson')
z = lambda R: moment(mp.mpf(R), {0: mp.mpf('.31'), 1: root}, [U, U, J, J]) / moment(mp.mpf(R), {0: mp.mpf('.31'), 1: root}, [U] * 4) / 8
print('   special Wilson line %.6f: ratio %.8f, %.8f at R = 3, 30; 1/64 = %.8f; a > 0: %s' % (
    root, z(3), z(30), 1 / 64, moment(3, {0: mp.mpf('.31'), 1: root}, [U] * 4) > 0))

# 1b. leaf of a sheet direction i: a geodesic (semicircle) in the (A_i, R) half-plane, with the turning tangent
R0, Aj = mp.mpf(6), mp.mpf('.12')


def leaf(s, x0=mp.mpf('.31')):
    """Position and unit tangent at arc length s, starting along A_i at the top of the semicircle."""
    R, x, c, t = R0 / mp.cosh(s), x0 + mp.sqrt(2) * R0 * mp.tanh(s), 1 / mp.cosh(s), mp.tanh(s)
    return R, {0: x, 1: Aj}, c, t


res = []
for sgn in (1, -1):
    def f(s, jj):
        R, W, c, t = leaf(s)
        T = (sgn * t, {0: c})
        return moment(R, W, [T, T, J, J] if jj else [T] * 4)
    s0, h = mp.mpf('.004'), mp.mpf('1e-6')
    iiii, iijj = f(s0, 0), f(s0, 1)
    res.append((second(lambda y: f(s0 + y, 1), h) / 4 / (iiii / 2 + mp.mpf(9) / 4 * iijj),
                second(lambda y: f(s0 + y, 0), h) / 4 / (mp.mpf(25) / 4 * iiii)))
# iiii fixes the relative sign of u and the Cartan legs; iijj is then the test
print('sheet leaf, two orientations of the frame: iijj %.8f %.8f, iiii %.8f %.8f' % (res[0][0], res[1][0], res[0][1], res[1][1]))

# 1c. eta and radius against the bound on the circle of Wilson lines, both charges at one point (A_j = 0)
I = (mp.mpf(0), {0: mp.mpf(1)})
for R in (3, 6, 20, 100):
    vals = [(moment(R, {0: x, 1: 0}, [I, I, J, J]), moment(R, {0: x, 1: 0}, [I] * 4)) for x in np.linspace(0, .5, 41)]
    eta = max(abs(v[0]) for v in vals) / (8 * min(v[1] for v in vals))
    radius, bound = .5 / (sqrt(2) * R), sqrt(4 * eta / (.25 - 9 * eta))
    print('   R = %3d: eta = %.3e, kappa x radius = %.5f, bound of the theorem = %.5f, ratio %.4f' % (R, eta, radius, bound, bound / radius))

# 2. Sharp threshold 1/(8(9 - k)) on the leaf H^k of curvature -kappa^2: F'' + (k-1) coth F' = a/4 + (12 - 3k) F, same for a with 30 - 5k
def growth(k, lam, r_max, n=4000):
    y, dy, h, out = 1., 0., r_max / n, [1.]
    acc = lambda r, y, dy: lam * y / k if r == 0 else lam * y - (k - 1) * dy / np.tanh(r)
    for m in range(n):
        r = m * h
        k1, l1 = dy, acc(r, y, dy)
        k2, l2 = dy + h / 2 * l1, acc(r + h / 2, y + h / 2 * k1, dy + h / 2 * l1)
        k3, l3 = dy + h / 2 * l2, acc(r + h / 2, y + h / 2 * k2, dy + h / 2 * l2)
        k4, l4 = dy + h * l3, acc(r + h, y + h * k3, dy + h * l3)
        y, dy = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4), dy + h / 6 * (l1 + 2 * l2 + 2 * l3 + l4)
        out.append(y)
    return np.array(out)


print('k, sharp threshold, 1/threshold, exact radius / leading radius 4 sqrt(k eta) for eta = 1e-4 and half the threshold')
for k in range(1, 7):
    top = 1 / (8 * (9 - k))
    line = []
    for eta in (1e-4, top / 2):
        r_max = 12 * sqrt(k * eta) + .5
        ratio = growth(k, 12 - 3 * k, r_max) / growth(k, 30 - 5 * k, r_max)
        hit = np.argmax(ratio <= (top - eta) / (top + eta))
        line.append(hit * r_max / 4000 / (4 * sqrt(k * eta)) if hit else float('nan'))
    assert 1 / (4 * top) > 12 - 3 * k + (k - 1) ** 2 / 4   # needed for the case F < 0
    print(k, '1/%d' % round(1 / top), '%.4f %.4f' % tuple(line))
