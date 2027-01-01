"""Can one-leg monodromy relations be shown to leave (n-3)! solutions by a large-imaginary-momentum limit?
For s = -i*lam*t the relation of leg i kills orderings with i at the largest (or smallest) partial sum of t.
Counts the surviving cyclic orderings (closed under reflection) and searches t for the minimum. Usage: python search_tropical.py"""
from itertools import permutations
from math import factorial

import numpy as np

rng = np.random.default_rng(0)
for n, trials in ((4, 200), (5, 4000), (6, 4000), (7, 400)):
    P = np.array([(0,) + q for q in permutations(range(1, n))])
    best = (10**9, None)
    for _ in range(trials):
        a = np.triu(rng.normal(size=(n, n)) * np.exp(rng.normal(size=(n, n)) * 2), 1); a = a + a.T
        r = a.sum(1); T = r.sum() / (2 * (n - 1)); x = (r - T) / (n - 2)
        t = a - x[:, None] - x[None]; np.fill_diagonal(t, 0)
        ok = np.ones(len(P), bool)
        for i in range(n):
            leg = P[:, i]
            c = np.cumsum([t[leg, P[:, (i + k) % n]] for k in range(1, n - 1)], axis=0)
            ok &= (c.max(0) > 0) & (c.min(0) < 0)
        if ok.sum() < best[0]:
            best = (int(ok.sum()), t)
    print(n, "fewest survivors", best[0], "needed with reflection", 2 * factorial(n - 3)); print(np.array2string(best[1], precision=1))

# explicit choice for every n: legs 0, 1, 2 = a, b, c; t_kj > 0 for integrated k and all j != c. Survivors must be (a, rho, b, c) and reversals.
for n in (4, 5, 6, 7, 8):
    N = range(3, n); t = np.zeros((n, n))
    for k in N:
        for j in [0, 1] + [l for l in N if l > k]:
            t[k, j] = t[j, k] = rng.uniform(.1, 1)
    for k in N:
        t[k, 2] = t[2, k] = -t[k].sum()
    e = [t[i, 3:].sum() for i in (0, 1, 2)]
    for i, j, k in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
        t[i, j] = t[j, i] = (e[k] - e[i] - e[j]) / 2
    assert abs(t.sum(1)).max() < 1e-12
    P = np.array([(0,) + q for q in permutations(range(1, n))]); ok = np.ones(len(P), bool)
    for i in N:
        pos = (P == i).argmax(1); c = 0; lo = np.full(len(P), 1e9); hi = -lo
        for d in range(1, n - 1):
            c = c + t[i, P[np.arange(len(P)), (pos + d) % n]]; lo = np.minimum(lo, c); hi = np.maximum(hi, c)
        ok &= (hi > 0) & (lo < 0)
    print(n, "explicit t: survivors", ok.sum(), "=", 2 * factorial(n - 3))
