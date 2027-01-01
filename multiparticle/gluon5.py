"""Check of Theorem 33: five-gluon residues with maximal supersymmetry. Usage: python gluon5.py"""
import random
from fractions import Fraction as F
from itertools import product

import numpy as np

P = 2147483629  # prime; products of two residues fit in int64
HALF = pow(2, -1, P)


def coefficient(m, n, s23, s24, s34):
    """[x^m y^n] of (1-y)^s23 (1-xy)^s24 (1-x)^s34."""
    def term(p, k):
        r = F(1)
        for i in range(k):
            r = r * (i - p) / (i + 1)
        return r
    return sum(term(s24, j) * term(s23, n - j) * term(s34, m - j) for j in range(min(m, n) + 1))


def invariants(x13, x14, u, v, w):
    """s12, s13, s14, s23, s24, s34 from the chords X13, X14, u = X24, v = X35, w = X25."""
    return x13, x14 - x13 - u, u - x14 - w, u, w - u - v, v


def trace(*x):
    """Twice the parity-even part of <12>[24]<43>[31]."""
    s12, s13, s14, s23, s24, s34 = invariants(*x)
    return s12 * s34 - s14 * s23 + s13 * s24


def string(a, b, u, v, w):
    """Residues (even, odd) of the superstring's five-gluon multiplier at X13 = -a, X14 = -b."""
    _, _, _, s23, s24, s34 = invariants(-a, -b, u, v, w)
    odd = -coefficient(b - 1, a - 1, s23, s24 - 1, s34)
    return -a * s34 * coefficient(b - 1, a, s23, s24, s34 - 1) + F(trace(-a, -b, u, v, w)) / 2 * odd, odd


def spinors():
    """Signs: the multiplier is Me + E Mo with <12>[24]<43>[31] = trace/2 + E; the poles sit at <23> = 0 and <13> = 0."""
    r = lambda: (random.randrange(1, P), random.randrange(1, P))
    for angle, square in ((None, None), ((1, 2), None), (None, (0, 2))):
        l, m = [r() for _ in range(5)], [r() for _ in range(3)]
        for z, pair in ((l, angle), (m, square)):
            if pair:
                z[pair[1]] = tuple(7 * c % P for c in z[pair[0]])
        br = lambda z, i, j: (z[i - 1][0] * z[j - 1][1] - z[i - 1][1] * z[j - 1][0]) % P
        d = pow(br(l, 4, 5), -1, P)
        total = lambda k, t: sum(br(l, i, t) * m[i - 1][k] for i in (1, 2, 3))
        m += [tuple(-total(k, 5) * d % P for k in (0, 1)), tuple(total(k, 4) * d % P for k in (0, 1))]
        s = lambda i, j: br(l, i, j) * br(m, j, i) % P
        t = (s(1, 2) * s(3, 4) - s(1, 4) * s(2, 3) + s(1, 3) * s(2, 4)) * HALF % P
        chain = br(l, 1, 2) * br(m, 2, 4) * br(l, 4, 3) * br(m, 3, 1) % P
        e = (chain - t) % P
        assert (e * e - t * t + s(1, 2) * s(2, 4) * s(3, 4) * s(1, 3)) % P == 0
        assert (s(1, 3) * s(2, 4) * br(l, 1, 2) * br(l, 3, 4) - chain * br(l, 1, 3) * br(l, 2, 4)) % P == 0  # A(13245)/A(12345)
        if angle:
            assert s(2, 3) == 0 and (2 * e - s(1, 3) * s(2, 4) + s(1, 2) * s(3, 4)) % P == 0
        if square:
            assert s(1, 3) == 0 and (e + t) % P == 0


def solutions(top, even=0, odd=-1, pairing=True):
    """Null space mod P of the rules for levels <= top, residue degrees <= level + even and level + odd; also a row builder."""
    shift, column = {"e": even, "o": odd}, {}
    fold = lambda a, b, i, j, k: min((i, j, k), (j, i, k)) if a == b else (i, j, k)

    def monomials(t, a, b):
        a, b = a + shift[t], b + shift[t]
        return [(i, j, k) for k in range(min(a, b) + 1) for i in range(a - k + 1) for j in range(b - k + 1)]

    for t in "eo":
        for a, b in product(range(1, top + 1), repeat=2):
            for n in monomials(t, a, b) if a <= b else ():
                column.setdefault((t, a, b, fold(a, b, *n)), len(column))

    def row(t, a, b, u, v, w):
        if a > b:
            a, b, u, v = b, a, v, u
        out = np.zeros(len(column), dtype=np.int64)
        for i, j, k in monomials(t, a, b):
            c = column[t, a, b, fold(a, b, i, j, k)]
            out[c] = (out[c] + pow(u, i, P) * pow(v, j, P) % P * pow(w, k, P)) % P
        return out

    rows, r = [], lambda: random.randrange(P)
    for a, b in product(range(1, top + 1), repeat=2):
        for _ in range((a + 2) * (b + 2) + 4):  # massless pole at <23> = 0
            v, w = r(), r()
            s12, s13, _, _, s24, s34 = invariants(-a, -b, 0, v, w)
            rows.append((row("e", a, b, 0, v, w) + (s13 * s24 - s12 * s34) * HALF % P * row("o", a, b, 0, v, w)) % P)
    for a, d, h in product(range(1, top + 1), repeat=3) if pairing else ():
        for _ in range((h + 2) * (h + 3) // 2 + 4 if a + d >= h else 0):  # flip 13 -> 24 on X14 = -h, s13 = a + d - h
            v, w = r(), r()
            e, o = [(row(t, a, h, -d, v, w) - row(t, h, d, w, -a, v)) % P for t in "eo"]
            rows += [e, o] if a + d > h else [(e - trace(-a, -h, -d, v, w) * HALF % P * o) % P]
    m, pivots = np.array(rows), []
    for j in range(m.shape[1]):
        n = len(pivots)
        hit = np.nonzero(m[n:, j])[0]
        if len(hit):
            m[[n, n + hit[0]]] = m[[n + hit[0], n]]
            m[n] = m[n] * pow(int(m[n, j]), -1, P) % P
            for i in np.nonzero(m[:, j])[0]:
                if i != n:
                    m[i] = (m[i] - m[i, j] * m[n]) % P
            pivots.append(j)
    basis = []
    for f in sorted(set(range(m.shape[1])) - set(pivots)):
        z = [0] * m.shape[1]
        z[f] = 1
        for n, p in enumerate(pivots):
            z[p] = int(-m[n, f]) % P
        basis.append(z)
    return basis, row


def main():
    random.seed(1)
    spinors()
    print("signs: from the positions of the gluon poles")
    r = lambda: F(random.randint(-40, 40), random.randint(1, 9))
    for a, d, h in product(range(1, 6), repeat=3):
        u, v, w = r(), r(), r()
        assert string(a, h, u, v, w) == string(h, a, v, u, w)
        s12, s13, _, _, s24, s34 = invariants(-a, -h, 0, v, w)
        e, o = string(a, h, 0, v, w)
        assert e + (s13 * s24 - s12 * s34) / 2 * o == 0
        if a + d >= h:
            (e, o), (f, q) = string(a, h, -d, v, w), string(h, d, w, -a, v)
            assert (e, o) == (f, q) if a + d > h else e - f == F(trace(-a, -h, -d, v, w)) / 2 * (o - q)
        for k in range(a + d + 1):  # second rule: s24 = k, s25 = a + d - k
            v = w + d - k
            s12, _, _, _, s24, _ = invariants(-a, -h, -d, v, w)
            (e, o), (f, q) = string(a, h, -d, v, w), string(h, d, w, -a, v)
            if k in (0, a + d):
                assert e - f == (o - q) * F(-h * s12 - s24 * w if k else trace(-a, -h, -d, v, w)) / 2
            else:
                assert (e, o) == (f, q)
    print("superstring obeys every rule, levels <= 5")
    for top in (2, 3, 4):
        (z,), row = solutions(top)
        ratio = set()
        for a, b in product(range(1, top + 1), repeat=2):
            for _ in range(4):
                x = [random.randrange(100) for _ in range(3)]
                for t, s in zip("eo", string(a, b, *x)):
                    s = s.numerator * pow(s.denominator, -1, P) % P
                    mine = sum(int(p) * q for p, q in zip(row(t, a, b, *x), z)) % P
                    assert s or not mine
                    if s:
                        ratio.add(mine * pow(s, -1, P) % P)
        assert len(ratio) == 1
        print("levels <=", top, ": one solution, the superstring", flush=True)
    print("levels <= 3, without pairing:", len(solutions(3, pairing=False)[0]), "; odd degree + 1:", len(solutions(3, 0, 0)[0]),
          "; even degree + 1:", len(solutions(3, 1, -1)[0]))
    print("pass")


if __name__ == "__main__":
    main()
