"""Check of Theorem 30: pairing and the six-point ghost of the Neveu-Schwarz amplitudes with a free mass. Usage: python superstring.py"""
import random
from itertools import product

from sympy import QQ, ring

R, u, v, aa, ab, ba, bb = ring("u v aa ab ba bb", QQ)  # u = a.b, v = a'.b', ab = a.b', ...
CHORDS = [(1, 3), (1, 4), (1, 5), (2, 4), (2, 5), (2, 6), (3, 5), (3, 6), (4, 6)]
ONE = {(0, 0, 0): R(1)}


def mul(a, b, top):
    out = {}
    for e, x in a.items():
        for f, y in b.items():
            g = tuple(i + j for i, j in zip(e, f))
            if all(i <= t for i, t in zip(g, top)):
                out[g] = out.get(g, 0) + x * y
    return out


def power(series, exponent, top):
    """(1 - series)^exponent up to the powers in top; series has no constant term."""
    out, term, coefficient = dict(ONE), ONE, R(1)
    for k in range(1, sum(top) + 1):
        term, coefficient = mul(term, series, top), coefficient * (k - 1 - exponent) / k
        for e, x in term.items():
            out[e] = out.get(e, 0) + coefficient * x
    return out


def residue(z, flipped, a, h, b):
    """Residue at levels (a,h,b) of the chords 13 (or 24 if flipped), 14, 15. z: chord -> value; poles at -1, -2, .. (even), 0, -1, .. (odd).

    Integrand: prod z_ij^(-c_ij) times the Pfaffian of c_ij/z_ij over 2,3,4,5, with z = (0, xyw, yw, w, 1, oo), x -> 1 - x if flipped."""
    c = {(i, i + 2): z[i, i + 2] + z[i + 1, i + 3] - z[i, i + 3] + 1 for i in (2, 3)}
    c[2, 5] = z[2, 5] + z[3, 6] - z[2, 6] - z[3, 5] - 1
    c |= {(i, i + 1): -z[i, i + 2] for i in (2, 3, 4)}
    top = (a if flipped else a - 1, h, b - 1)
    x, y, w = ({e: R(1)} for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1)))
    x2 = {(0, 0, 0): R(1), (1, 0, 0): R(-1)} if flipped else x
    gap = {(3, 4): y, (3, 5): mul(y, w, top), (4, 5): w, (2, 4): mul(x2, y, top), (2, 5): mul(mul(x2, y, top), w, top)}
    total = power(x, z[1, 3], top) if flipped else power(x, -c[2, 3], top)
    for ij, g in gap.items():
        total = mul(total, power(g, -c[ij], top), top)
    inverse = {ij: power(g, R(-1), top) for ij, g in gap.items()} | {(2, 3): ONE if flipped else power(x, R(-1), top)}
    out = R(0)
    for sign, p, q in ((1, (2, 3), (4, 5)), (-1, (2, 4), (3, 5)), (1, (2, 5), (3, 4))):
        term = mul(inverse[p], inverse[q], top)
        if p != (2, 3):
            term = mul(mul(term, y, top), x if flipped else ONE, top)
        out += sign * c[p] * c[q] * mul(total, term, top).get(top, R(0))
    return out


def check_pairing():
    """On Z_13 = -a, Z_24 = -d, Z_14 = -h the two residues agree exactly when c_13 = h + 1 - a - d <= 0."""
    for h, a, d, b in product(range(3), range(1, 4), range(1, 4), (1, 2)):
        z = {k: R(QQ(random.randint(-50, 50), 7)) for k in CHORDS}
        z |= {(1, 3): R(-a), (2, 4): R(-d), (1, 4): R(-h), (1, 5): R(-b)}
        assert (residue(z, False, a, h, b) == residue(z, True, d, h, b)) == (h + 1 - a - d <= 0)
    print("pairing holds at six points exactly for c_13 <= 0 (levels a, d <= 3, h <= 2, b <= 2)")


def gram(m, h):
    """Spin-0 forms (AA, AB) between A = (12)3 and B = 3(21), 12 at the first level, in the basis 1, u, as {dimension: 2x2}. m = m^2."""
    half, energy2, spin1 = QQ(1, 2), m + h, m + QQ(1, 2)
    kp = (-energy2 - spin1 + m) / 2
    kq = -energy2 - kp  # K.P and K.p3; p3 = (.., a), P = p1 + p2 = (.., -a), p1 - p2 = (.., b) in the rest frame of K
    a2 = -m + kq**2 / energy2
    long = {"P": lambda s: R(kp), "p": lambda s: R(kq), "r": lambda s: -energy2 * s / kp}
    space = {"P": ("a", -1), "p": ("a", 1), "r": ("b", 1)}
    cross = {"aa": aa, "ab": ab, "ba": ba, "bb": bb}

    def dot(x, i, y, j):
        s, t = (v if i else u), (v if j else u)
        if i == j and x == y == "r":
            return R(spin1 - 4 * m)
        (e, p), (f, q) = space[x], space[y]
        if i == j:
            spatial = R(a2) if e == f else s
        else:
            spatial = cross[f + e if i else e + f]
        return p * q * spatial - long[x](s) * long[y](t) / energy2

    legs = {1: {"P": half, "r": half}, 2: {"P": half, "r": -half}, 3: {"p": QQ(1)}}

    def averaged(right, flipped):
        momenta = [(legs[k], 0, 1) for k in (1, 2, 3)] + [(legs[k], 1, -1) for k in reversed(right)]
        z = {}
        for i, j in CHORDS:
            inside = momenta[i - 1:j - 1]
            square = sum((s * t * x * y * dot(p, k, q, l) for f, k, s in inside for g, l, t in inside for p, x in f.items() for q, y in g.items()), R(0))
            z[i, j] = square - half + m if (j - i) % 2 == 0 else square + m
        if flipped:  # 13, 14, 46 is the mirror image of 24, 14, 15
            mirror = lambda i: (4 - i) % 6 + 1
            z = {tuple(sorted(map(mirror, k))): x for k, x in z.items()}
        full = residue(z, flipped, 1, h, 1)
        out = {}
        for (iu, iv, *e), x in full.terms():  # rotation average: only the parts of b, b' along a, a' survive
            n = sum(e)
            if n % 2 == 0:
                key = iu + e[2] + e[3], iv + e[1] + e[3], n
                out[key] = out.get(key, 0) + x * a2**(n - e[1] - e[2] - 2 * e[3])
        return lambda D: [[sum(out.get((i, j, n), 0) * w for n, w in ((0, QQ(1)), (2, QQ(1, D - 1)), (4, QQ(3, (D - 1) * (D + 1))))) for j in (0, 1)] for i in (0, 1)]

    return averaged((1, 2, 3), False), averaged((3, 2, 1), True), a2


def check_ghost():
    """(A - B)(1 - a^2 u) has norm -(1+2m)^3 (3+2m)/(4 (5+2m)^2) at level 2, for every D."""
    points = [QQ(k, 7) - QQ(1, 2) for k in range(1, 61)]
    for m in points:
        same, other, a2 = gram(m, 2)
        for D in (3, 4, 10, 26):
            s, o, k = same(D), other(D), (1, -a2)
            assert o[0][1] == o[1][0] and s[0][1] == s[1][0]
            norm = 2 * sum(k[i] * k[j] * (s[i][j] - o[i][j]) for i in (0, 1) for j in (0, 1))
            assert norm == -(1 + 2 * m)**3 * (3 + 2 * m) / (4 * (5 + 2 * m)**2)
    print(f"level-2 norm equals -(1+2m)^3(3+2m)/(4(5+2m)^2) at {len(points)} values of m = m^2 and D = 3, 4, 10, 26")


if __name__ == "__main__":
    random.seed(1)
    check_pairing()
    check_ghost()
    print("pass")
