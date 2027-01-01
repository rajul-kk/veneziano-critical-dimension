"""Checks for Theorems PP, RR and SS of RANK.md: nilpotent shifts, integral shifts at a cusp, triples. Usage: python -B -X utf8 partners.py (seconds)"""
from itertools import combinations
import numpy as np


def noncompact(n, k):
    """Non-compact parts (n x k matrices) of a basis of the maximal nilpotent algebra of so(n, k) built on L_a + R_a."""
    unit = np.eye(n + k)
    null = [unit[a] + unit[n + a] for a in range(k)]
    dual = [unit[a] - unit[n + a] for a in range(k)]
    eta = np.diag([1.] * n + [-1.] * k)
    wedge = lambda u, v: (np.outer(u, v) - np.outer(v, u)) @ eta
    gens = [wedge(unit[s], v) for s in range(k, n) for v in null]
    gens += [wedge(null[a], x[b]) for a, b in combinations(range(k), 2) for x in (null, dual)]
    if gens:
        X = np.tensordot(np.random.default_rng(0).normal(size=len(gens)), gens, 1)
        assert np.abs(np.linalg.matrix_power(X, n + k)).max() < 1e-6 * max(1, np.abs(X).max()) ** (n + k)
    return np.array([g[:n, n:].ravel() for g in gens]).reshape(-1, n * k)


for k in range(1, 7):
    for n in range(k, k + 5):
        B = noncompact(n, k)
        assert not len(B) or np.linalg.matrix_rank(B) == len(B)   # an element is fixed by its non-compact part
        P = np.eye(n * k) - (np.linalg.pinv(B) @ B if len(B) else 0)
        M = np.concatenate([P.reshape(n * k, n, k)[:, :, a] for a in range(k)])   # i -> part of i(x)R_a outside
        allowed = np.linalg.svd(M)[2][np.linalg.matrix_rank(M, tol=1e-9):]
        assert len(allowed) == n - k and np.allclose(allowed[:, :k], 0)
print('RR: i(x)R^k is in the maximal nilpotent algebra exactly for i in the n - k directions s, k <= 6, n <= k + 4')

for k in range(1, 7):                                         # L = k hyperbolic planes (e_a, f_a) + root lattice A2
    dim = 2 * k + 2
    G = np.zeros((dim, dim), int)
    G[range(k), range(k, 2 * k)] = G[range(k, 2 * k), range(k)] = 1
    G[-2:, -2:] = [[2, -1], [-1, 2]]
    one = np.eye(dim, dtype=int)
    shifts = [np.outer(one[a], G @ one[-1]) - np.outer(one[-1], G @ one[a]) for a in range(k)]
    for N in shifts:
        twice = 2 * one + 2 * N + N @ N
        assert not (twice % 2).any() and not (N @ N @ N).any()
        assert (twice.T @ G @ twice == 4 * G).all()
    for eps in (.1, .01):
        E = np.zeros((dim, dim))                              # lattice basis in left (first k + 2) and right coordinates
        for a in range(k):
            E[a, a] = E[k + 2 + a, a] = eps
            E[a, k + a], E[k + 2 + a, k + a] = .5 / eps, -.5 / eps
        E[k, -2:], E[k + 1, -2:] = [-.5 ** .5, 2 ** .5], [1.5 ** .5, 0]
        eta = np.diag([1.] * (k + 2) + [-1.] * k)
        assert np.allclose(E.T @ eta @ E, G)
        i = E[:, -1] / 2 ** .5                                # sheet direction, unit vector
        for a, N in enumerate(shifts):
            null = np.eye(dim)[a] + np.eye(dim)[k + 2 + a]
            assert np.allclose(E @ N @ np.linalg.inv(E) / (eps * 2 ** .5), (np.outer(null, i) - np.outer(i, null)) @ eta)
print('SS: exp(N) is integral in the example lattice, and N = (length ~ eps) x i^(a + m_a), k <= 6')

for r in range(3, 17):
    pairs = {c: x for x, c in enumerate(combinations(range(r), 2))}
    rows = np.zeros((r * (r - 1) * (r - 2) // 6, len(pairs)))
    for row, t in zip(rows, combinations(range(r), 3)):
        row[[pairs[p] for p in combinations(t, 2)]] = 1
    assert (np.linalg.matrix_rank(rows.T @ rows) == len(pairs)) == (r >= 5)
print('PP: F_ij + F_il + F_jl = 0 for all triples has only the zero solution for r = 5 to 16')
