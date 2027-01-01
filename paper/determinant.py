"""Checks of the determinant of the disk-integral matrix F, its high-energy limit and the growth region, n = 4..9. Usage: python determinant.py"""
from itertools import combinations
from math import factorial as f

import numpy as np
from scipy.integrate import dblquad
from scipy.special import loggamma

rng = np.random.default_rng(7)


def subsets(legs, least):
    return [S for k in range(least, len(legs) + 1) for S in combinations(legs, k)]


def channels(n):
    """(I, multiplicity, sign) of the Gamma functions for the basis (2, rho, n, 1): leg 1 at infinity."""
    rho = tuple(range(3, n))
    m = lambda I: f(len(I) - 2) * f(n - len(I) - 2)
    up = subsets(rho, 2) + [(2,) + S for S in subsets(rho, 1)] + [S + (n,) for S in subsets(rho, 1)]
    return [(I, m(I), 1) for I in up] + [((1,) + S, m((1,) + S), -1) for S in subsets(rho, 1)]


def total(s, I):
    return sum(s[i, j] for i, j in combinations(I, 2))


def logdet(s, n):
    return sum(e * m * loggamma(1 + e * total(s, I)) for I, m, e in channels(n))


def boosted(n, z, seed=3):
    """Invariants in the region of the growth condition: all c, d > 0 and s_ij > 0 for 3 <= i < j <= n."""
    r = np.random.default_rng(seed)
    s, rest, c = np.zeros((n + 1, n + 1), complex), range(3, n + 1), {}
    for i, j in combinations(rest, 2):
        s[i, j] = s[j, i] = r.uniform(0.02, 0.3)
    s[1, 2] = s[2, 1] = total(s, rest)
    b = {j: r.uniform(-1, 1) for j in range(3, n)}
    c = {j: r.uniform(0.5, 1.5) for j in range(3, n)}
    b[n], c[n] = -s[1, 2].real - sum(b.values()), -sum(c.values())
    for j in rest:
        s[2, j] = s[j, 2] = c[j] * z + b[j]
        s[1, j] = s[j, 1] = -sum(s[j, k] for k in range(2, n + 1) if k != j)
    assert abs(s.sum(1)).max() < 1e-8 * abs(z)
    return s, c


def logdet_limit(s, c, n):
    """Logarithm of the claimed determinant of M = lim z^(s_12) F."""
    rho, out = tuple(range(3, n)), 0
    for T in subsets(rho, 1):
        t, outside = len(T), [j for j in range(3, n + 1) if j not in T]
        kappa = -sum(s[i, j] for i in T for j in outside)
        out += f(t - 1) * f(n - 3 - t) * kappa * np.log(sum(c[j] for j in T))
        out += f(t - 1) * f(n - 3 - t) * loggamma(1 + total(s, T + (n,)))
        if t > 1:
            out += f(t - 2) * f(n - t - 2) * loggamma(1 + total(s, T))
    return out


def F5(s):
    """The 2 x 2 matrix F at five points by quadrature, z_1 = inf, z_2 = 1, z_5 = 0."""
    out = np.zeros((2, 2))
    for col, (a, b) in enumerate([(3, 4), (4, 3)]):
        for row in range(2):
            def g(v, u):
                x, y = u, u * v
                p = {3: x, 4: y} if row == 0 else {3: y, 4: x}
                kn = p[3]**s[3, 5] * p[4]**s[4, 5] * (1 - p[3])**s[2, 3] * (1 - p[4])**s[2, 4] * abs(p[3] - p[4])**s[3, 4]
                return u * kn * s[2, a] / (1 - p[a]) * (s[2, b] / (1 - p[b]) + s[a, b] / (p[a] - p[b]))
            out[row, col] = dblquad(g, 0, 1, 0, 1, epsabs=1e-9, epsrel=1e-9)[0]
    return out


def region(n):
    """Real D = 4 momenta (E, x, y, w), metric (-, +, -, +), inside the growth region; returns the smallest margin."""
    g = np.array([-1, 1, -1, 1]); dot = lambda a, b: a @ (g * b)
    p = lambda E, y, w: E * np.array([1, np.sqrt(1 + y * y - w * w), y, w])
    y = 0.02 * np.arange(1, n - 1); eta = 0.01
    q, qt = p(1, y[-1], eta), p(1, y[-1], -eta)
    legs = [p(1, v, 0) for v in y]
    legs[-1] *= -sum(dot(q, k) for k in legs[:-1]) / dot(q, legs[-1])
    P = -sum(legs)
    al = np.sqrt(-dot(P, P) / 8 / dot(q, qt))
    p2 = P / 2 + al * (q + qt); p1 = P - p2
    assert max(abs(dot(v, w)) for v, w in ((P, q), (P, qt), (p1, p1), (p2, p2))) < 1e-14 * max(1, P[0] ** 2)
    return min([2 * dot(a, b) for a, b in combinations(legs, 2)] + [2 * al * dot(v, k) for v in (q, qt) for k in legs[:-1]])


for n in range(4, 10):
    a = rng.uniform(-1, 1, (n + 1, n + 1)); s = np.triu(a, 1); s[0] = 0; s = s + s.T
    # masslessness: fix legs 1, 2, 3 last
    for j in range(4, n + 1):
        s[1, j] = s[j, 1] = -sum(s[j, k] for k in range(2, n + 1) if k != j)
    e = [sum(s[i, k] for k in range(4, n + 1)) for i in (1, 2, 3)]
    for i, j, k in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
        s[i + 1, j + 1] = s[j + 1, i + 1] = (e[k] - e[i] - e[j]) / 2
    assert abs(s[1:].sum(1)).max() < 1e-12
    linear = sum(m * total(s, I) for I, m, _ in channels(n))
    err = []
    for z in (1e5, 1e6, 1e6 * np.exp(1.2j)):
        sb, c = boosted(n, z)
        d = logdet(sb, n) + f(n - 3) * sb[1, 2] * np.log(z) - logdet_limit(sb, c, n)
        err.append(abs(np.exp(d) - 1))
    print(f"n = {n}: linear term of log det F {linear:.1e}; relative error of the limit {err[0]:.1e}, {err[1]:.1e}, {err[2]:.1e}")
    assert abs(linear) < 1e-9 and err[2] < 1e-2 and err[1] < max(0.15 * err[0], 1e-6)  # falls like 1/z

s = np.zeros((6, 6))
for (i, j), v in {(2, 3): 1.3, (2, 4): 1.7, (3, 4): 1.2, (3, 5): 1.4, (4, 5): 1.1}.items():
    s[i, j] = s[j, i] = v
for j in (3, 4):
    s[1, j] = s[j, 1] = -s[j].sum()
x = np.linalg.det(F5(s)); y = np.exp(logdet(s, 5).real)
print(f"n = 5: det F by quadrature {x:.8f}, Gamma functions {y:.8f}")
assert abs(x / y - 1) < 1e-6
margins = [region(n) for n in range(4, 10)]
print("growth region, n = 4..9: smallest of c_j, d_j, s_ij", [f"{m:.1e}" for m in margins])
assert min(margins) > 0
print("pass")
