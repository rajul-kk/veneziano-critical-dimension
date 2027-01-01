"""Checks for Theorem YY of NINERANK.md: the ratio 15/8, and a second class in the genus of E8 + <2m>. Usage: python -B -X utf8 ninerank.py (seconds)"""
from fractions import Fraction
from itertools import combinations, product
import numpy as np

roots = [tuple(2 * (a * (i == p) + b * (i == q)) for i in range(8)) for p, q in combinations(range(8), 2) for a, b in product((1, -1), repeat=2)]
roots += [v for v in product((1, -1), repeat=8) if np.prod(v) == 1]
E = np.array(roots)                                         # twice the roots of E8
assert len(E) == 240 and set((E @ E.T // 4)[0]) == {-2, -1, 0, 1, 2}
x = np.array([3, 1, 4, 1, 5, 9, 2, 6])
c = Fraction(int(sum((E @ x) ** 6)), 2 * 64 * int(x @ x) ** 3)   # one of each pair, (q.x)^6 = c (x^2)^3
assert c == 15
print('E8 gives c = %s per unit density, A1 with norm 2 gives 8: shifts in the ratio 15/8' % c)

vectors = np.unique(np.vstack([np.zeros((1, 8), int), E, (E[:, None] + E[None]).reshape(-1, 8)]), axis=0)   # all of norm <= 4, and more
counts = []
for m in range(2, 31):
    y = E[0] if m % 2 else E[0] + E[np.flatnonzero(E @ E[0] == 0)[0]]    # y^2 = 2 or 4
    n = (2 * m + int(y @ y) // 4) // 4
    assert 4 * n == 2 * m + int(y @ y) // 4
    count = 0
    for alpha in (-2, -1, 0, 1, 2):                         # alpha^2 m / 2 <= 2
        # v = alpha e + beta f + z: (v,w) = 0 gives 2 beta = (z,y) - n alpha, and v^2 = z^2 - 2 alpha beta = 2
        twice_beta = vectors @ y // 4 - n * alpha
        norm = (vectors * vectors).sum(1) // 4 - alpha * twice_beta
        count += int(((twice_beta % 2 == 0) & (norm == 2)).sum())
    counts.append(count)
# |z - alpha y / 2|^2 = 2 - alpha^2 m / 2 leaves only z^2 <= 4, where the list is complete
assert counts[:2] == [144, 132] and counts[2:] == [112, 128] * 13 + [112], counts
print('w = 2e + nf + y: w^perp has %d, %d roots for m = 2, 3 and then 112 or 128, never 240' % tuple(counts[:2]))
