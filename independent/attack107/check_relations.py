"""Do the insertion relations (one leg, all labels) have solution space (n-3)!? Field theory (kappa=0) and string. Usage: python check_relations.py"""
from itertools import permutations
from math import factorial

import numpy as np

rng = np.random.default_rng(3)


def inv(n):
    s = np.zeros((n, n))
    a = rng.uniform(-.4, .4, (n, n)); a = np.triu(a, 1); a = a + a.T
    # project to zero row sums with zero diagonal: a_ij - x_i - x_j
    r = a.sum(1); t = r.sum() / (2 * (n - 1)); x = (r - t) / (n - 2)
    s = a - x[:, None] - x[None, :]; np.fill_diagonal(s, 0)
    assert abs(s.sum(1)).max() < 1e-12
    return s


for n in (4, 5, 6, 7):
    s = inv(n)
    idx = {(0,) + q: i for i, q in enumerate(permutations(range(1, n)))}
    can = lambda o: idx[o[o.index(0):] + o[:o.index(0)]]
    for kap in (0, np.pi):
        rows = []
        for i in range(n):
            rest = [j for j in range(n) if j != i]
            for q in permutations(rest[1:]):
                o = (rest[0],) + q
                a, b, S = np.zeros(len(idx)), np.zeros(len(idx)), 0
                for k in range(1, n):
                    S += s[i, o[k - 1]]  # slot after k legs; the slot after all legs has S = 0
                    c = can(o[:k] + (i,) + o[k:])
                    a[c] += np.cos(kap * S); b[c] += np.sin(kap * S) if kap else S
                rows += [a, b]
        G = np.array(rows); ev = np.linalg.eigvalsh(G.T @ G)
        print(n, "kappa", kap, "solutions", int((ev < 1e-10 * ev[-1]).sum()), "claim", factorial(n - 3), ev[factorial(n - 3) - 1:factorial(n - 3) + 1])
