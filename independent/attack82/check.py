"""Checks for the attack on Theorem JJ. Usage: python -B -X utf8 check.py (under a minute, one core)"""
import itertools
import numpy as np
from scipy.special import eval_gegenbauer

# 1. Real 16x16 gamma matrices of SO(8): chi, gamma^i. Eight real supercharges act on the 8 + 8 massless states.
e, X, Z = np.array([[0, 1], [-1, 0.]]), np.array([[0, 1], [1, 0.]]), np.diag([1., -1])
I = np.eye(2)
k3 = lambda a, b, c: np.kron(a, np.kron(b, c))
s7 = [k3(e, e, e), k3(I, X, e), k3(I, Z, e), k3(X, e, I), k3(Z, e, I), k3(e, I, X), k3(e, I, Z)]      # real antisymmetric
g = [np.kron(e, s) for s in s7] + [np.kron(X, np.eye(8))]
assert all(np.allclose(a @ b + b @ a, 2 * (i == j) * np.eye(16)) for i, a in enumerate(g) for j, b in enumerate(g))
M = np.vstack([np.kron(q, np.eye(16)) - np.kron(np.eye(16), q.T) for q in g])
print('1. maps of the multiplet commuting with all supercharges: dimension', 256 - np.linalg.matrix_rank(M),
      '(so only +1 and -1; -1 flips scalars, gluon and gluino together)')

# 2. Vector minus spinor trace of n rotation generators of SO(8): zero below n = 4.
rng = np.random.default_rng(0)
def pair():
    w = rng.normal(size=(8, 8)); w -= w.T
    S = sum(w[i, j] * g[i] @ g[j] for i in range(8) for j in range(8)) / 4
    return w, S[:8, :8]
for n in range(1, 5):
    p = [pair() for _ in range(n)]
    tr = lambda m: sum(np.trace(np.linalg.multi_dot([m[i] for i in o]) if n > 1 else m[0]) for o in itertools.permutations(range(n)))
    v, s = tr([a for a, _ in p]), tr([b for _, b in p])
    print('2. n = %d: symmetrised trace, vector %.4f, vector - spinor %.1e' % (n, v, v - s))

# 3. Weight P^(d-3)(1-P)^7(1+7P) on normalised Gegenbauers of SO(d-1), t' = E^2 >= 1 (lambda = 1).
x, w = np.polynomial.legendre.leggauss(900)
P, w = (x + 1) / 2, w / 2
for d in range(5, 10):
    a = (d - 3) / 2
    lo = min(((w * P ** (d - 3) * (1 - P) ** 7 * (1 + 7 * P)) @ (eval_gegenbauer(l, a, 1 - 2 * P ** 2 / E ** 2) / eval_gegenbauer(l, a, 1.))) * max(1, l / E) ** (d + 5) for E in (1, 1.02, 1.1, 1.3, 2, 4, 10) for l in range(0, int(25 * E) + 15))
    print('3. d = %d: least average * max(1, l/E)^(d+5) = %.2e' % (d, lo))

# 4. Six scalars, r of them compact (unit circles), y = 1/2 each: c(P)/K0 and P^2 c/K0.
def c(r, P):
    s = np.geomspace(1e-4, 60 / P ** 2, 5000); n = np.arange(-60, 61)
    d1 = np.exp(-(.5 + n) ** 2 / (4 * s[:, None])).sum(1) / np.sqrt(4 * np.pi * s)
    d2 = (np.exp(-s[:, None] * (2 * np.pi * n) ** 2) * np.cos(np.pi * n)).sum(1)
    free = np.exp(-.25 / (4 * s)) / np.sqrt(4 * np.pi * s)
    return np.trapezoid(np.where(s < .25, d1, d2) ** r * free ** (6 - r) * np.exp(-s * P * P) * s, np.log(s))
for r in (3, 4, 5, 6):
    print('4. d = 4, %d compact scalars: c(P) at P = .1, .01, .001:' % r, ['%.4g' % c(r, p) for p in (.1, .01, .001)], ' P^2 c at .001: %.4g' % (1e-6 * c(r, 1e-3)))

# 5. T^k/{+-1}: density of towers at offsets +-y_i - y_j + lambda, per unit volume of the quotient.
for k in (1, 2, 3):
    n = np.array(list(itertools.product(range(-22, 23), repeat=k)))
    yi, yj, R = np.full(k, .21), np.full(k, .34), 20.
    N = sum((((s * yi - yj + n) ** 2).sum(1) < R * R).sum() for s in (1, -1))
    ball = {1: 2 * R, 2: np.pi * R ** 2, 3: 4 * np.pi * R ** 3 / 3}[k]
    print('5. k = %d: towers per volume * Vol(T/Z2) = %.4f (torus formula without the reflected strings: .5)' % (k, N / ball / 2))
