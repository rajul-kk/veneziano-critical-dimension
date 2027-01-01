"""Check of Theorem 28: which level masses five-point residue pairing allows. Usage: python spectrum.py"""
import random
from fractions import Fraction as F
from itertools import product
from math import prod

import numpy as np

P = 2147483629  # prime; products of two residues fit in int64


def solutions(masses, by_index):
    """Dimension of the space of dihedral five-point residues that pair, for levels at the given masses.

    R_ah(first, both, second): degree <= a in the chords crossing the level-a chord, <= h in those crossing the level-h chord.
    Collisions used: a + d >= h if by_index, else mu_a + mu_d >= mu_h (c <= 0)."""
    top = len(masses)
    mu = [m.numerator * pow(m.denominator, -1, P) % P for m in masses]
    column = {}
    for a in range(top):
        for h in range(a + 1):
            for e in product(range(a + 1), range(h + 1), range(h + 1)):
                if e[0] + e[1] <= a and e[1] + e[2] <= h:
                    column.setdefault((a, h, min(e, e[::-1]) if a == h else e), len(column))

    def row(a, h, point):
        if a < h:
            a, h, point = h, a, point[::-1]
        out = np.zeros(len(column), dtype=np.int64)
        for e in product(range(a + 1), range(h + 1), range(h + 1)):
            if e[0] + e[1] <= a and e[1] + e[2] <= h:
                k = column[a, h, min(e, e[::-1]) if a == h else e]
                out[k] = (int(out[k]) + prod(pow(x, n, P) for x, n in zip(point, e))) % P
        return out

    rows = []
    for a, h, d in product(range(top), repeat=3):
        if (a + d >= h if by_index else masses[a] + masses[d] >= masses[h]) and a <= d:
            for _ in range((h + 2) * (h + 3) * 2):
                x, y = random.randrange(P), random.randrange(P)
                rows.append((row(a, h, (-mu[d] % P, x, y)) - row(d, h, (-mu[a] % P, y, x))) % P)
    m, rank = np.array(rows), 0
    for j in range(m.shape[1]):
        hit = np.nonzero(m[rank:, j])[0]
        if len(hit):
            m[[rank, rank + hit[0]]] = m[[rank + hit[0], rank]]
            m[rank] = m[rank] * pow(int(m[rank, j]), -1, P) % P
            below = rank + 1 + np.nonzero(m[rank + 1:, j])[0]
            m[below] = (m[below] - m[below, j][:, None] * m[rank] % P) % P
            rank += 1
    return m.shape[1] - rank


def coon(q, top):
    return [sum((q**k for k in range(n)), F(0)) for n in range(top + 1)]


def bcr(q, a, h, first, both, second):
    """Residue of the five-point Baker-Coon-Romans amplitude (arXiv:2311.04130, Eq. 3.5) without its level factor q^(a+h)."""
    poch = lambda n, x: prod((1 - x**j for j in range(1, n + 1)), start=F(1))
    x, y, z = (1 - (q - 1) * v for v in (first, both, second))
    return sum(x**i * y**j * z**k * q**(-i * k)
               / (poch(i, 1 / q) * poch(j, 1 / q) * poch(k, 1 / q) * poch(a - i - j, q) * poch(h - j - k, q))
               for j in range(min(a, h) + 1) for i in range(a - j + 1) for k in range(h - j + 1))


def main():
    random.seed(1)
    # masses, solutions by index, solutions with c <= 0; 1 = only the constant (scalar tower), 2 = one more
    cases = [(coon(F(1), 5), 2, 2), (coon(F(1, 2), 4), 2, 1), (coon(F(3, 4), 4), 2, 1), (coon(F(9, 10), 4), 2, None),
             (coon(F(2), 4), 2, None), ([F(0), F(1), F(3, 2), F(2)], 1, 1), (coon(F(1, 2), 3) + [F(2)], 1, 1),
             ([F(0), F(1), F(9, 5), F(5, 2)], 1, 1), ([F(0), F(1), F(5, 2), F(4)], 1, 2), ([F(0), F(1), F(2), F(3), F(9, 2)], 1, None)]
    for masses, index, sign in cases:
        got = solutions(masses, True), solutions(masses, False)
        print("masses", *masses, "| solutions: index rule", got[0], ", c <= 0 rule", got[1], flush=True)
        assert got[0] == index and sign in (None, got[1])
    for q in (F(2), F(3, 2), F(1, 2)):
        mu = coon(q, 4)
        for a, h, d in product(range(5), repeat=3):
            equal = all(bcr(q, a, h, -mu[d], x, y) == bcr(q, d, h, -mu[a], y, x) for x, y in ((F(2, 7), F(-3, 5)), (F(5, 3), F(1, 9))))
            assert equal == (a + d >= h)
    print("Baker-Coon-Romans residues at q = 2, 3/2, 1/2, levels <= 4: equal exactly when a + d >= h")
    print("pass")


if __name__ == "__main__":
    main()
