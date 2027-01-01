"""Finite checks behind the seven-point extension of Proposition 41(d), exact mod p. Usage: python extend7.py [seed]"""
import itertools
import random
import sys

import numpy as np

P = 2147483629
L = range(1, 8)


def rank(M):
    """Rank mod P."""
    M = np.array(M, dtype=np.int64) % P
    r = 0
    for c in range(M.shape[1]):
        nz = np.nonzero(M[r:, c])[0]
        if not len(nz):
            continue
        M[[r, r + nz[0]]] = M[[r + nz[0], r]]
        M[r] = M[r] * pow(int(M[r, c]), -1, P) % P
        rows = np.nonzero(M[:, c])[0]
        rows = rows[rows != r]
        M[rows] = (M[rows] - M[rows, c][:, None] * M[r] % P) % P
        r += 1
        if r == M.shape[0]:
            break
    return r


def shuffles(a, b):
    """All shuffles of two tuples."""
    if not a or not b:
        yield a + b
        return
    for x in shuffles(a[1:], b):
        yield a[:1] + x
    for x in shuffles(a, b[1:]):
        yield b[:1] + x


BASIS = {q: i for i, q in enumerate(itertools.permutations(range(1, 6)))}


def kk(o):
    """The ordering o in the Kleiss-Kuijf basis A(6, ..., 7)."""
    k = o.index(6)
    o = o[k:] + o[:k]
    k = o.index(7)
    v = np.zeros(120, dtype=np.int64)
    for q in shuffles(o[1:k], o[k + 1:][::-1]):
        v[BASIS[q]] += (-1) ** (6 - k)
    return v


BCJ = []
for leg in L:
    rest = [x for x in L if x != leg]
    for q in itertools.permutations(rest[1:]):
        if q[0] < q[-1]:
            b = (rest[0],) + q
            BCJ.append((leg, b, np.array([kk(b[:k + 1] + (leg,) + b[k + 1:]) for k in range(5)])))


def relations(s):
    """Fundamental BCJ relations at the point s, one per row, in the Kleiss-Kuijf basis."""
    out = []
    for leg, b, V in BCJ:
        c = list(itertools.accumulate(s[frozenset((leg, x))] for x in b[:5]))
        out.append(sum(int(ci) % P * v % P for ci, v in zip(c, V)) % P)
    return np.array(out)


def channel(I):
    """The side of a channel that does not contain leg 7."""
    I = frozenset(I)
    return I if 7 not in I else frozenset(L) - I


def solve(rows, rhs):
    """Reduced solution of a linear system mod P in four unknowns: (rank, point on it) or None."""
    A = [[x % P for x in r] + [y % P] for r, y in zip(rows, rhs)]
    piv = []
    for c in range(4):
        k = next((i for i in range(len(piv), len(A)) if A[i][c]), None)
        if k is None:
            continue
        r = len(piv)
        A[r], A[k] = A[k], A[r]
        inv = pow(A[r][c], -1, P)
        A[r] = [x * inv % P for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(x - f * y) % P for x, y in zip(A[i], A[r])]
        piv.append(c)
    if any(row[4] for row in A[len(piv):]):
        return None
    x = [R.randrange(P) for _ in range(4)]
    for r, c in enumerate(piv):
        x[c] = (A[r][4] - sum(A[r][f] * x[f] for f in range(4) if f not in piv)) % P
    return len(piv), x


def point(x, K):
    """Seven-point invariants with s_12 = 0, s_1k = x, over the six-point point K of (P=2, 3, ..., 7)."""
    x = dict(zip(range(3, 8), list(x) + [-sum(x)]))
    s = dict(K)
    s[frozenset((1, 2))] = 0
    for k in x:
        s[frozenset((1, k))] = x[k] % P
        s[frozenset((2, k))] = (K[frozenset((2, k))] - x[k]) % P
    return s


def inv(s, I):
    """s_I, the sum of the two-leg invariants inside I."""
    return sum(s[frozenset(q)] for q in itertools.combinations(I, 2)) % P


def sixpoint():
    """Random six-point invariants of legs 2..7, each leg massless."""
    legs = range(2, 8)
    s = {frozenset(q): R.randrange(P) for q in itertools.combinations(legs, 2)}
    for a in (2, 3, 4):
        s[frozenset((a, 7))] = -sum(s[frozenset((a, b))] for b in legs if b not in (a, 7)) % P
    a, b, c = (sum(s[frozenset((x, y))] for y in legs if y not in (5, 6, 7) and y != x) % P for x in (5, 6, 7))
    half = pow(2, -1, P)
    s[frozenset((5, 6))] = (c - a - b) * half % P
    s[frozenset((5, 7))] = (b - a - c) * half % P
    s[frozenset((6, 7))] = (a - b - c) * half % P
    for x in legs:
        assert sum(s[frozenset((x, y))] for y in legs if y != x) % P == 0
    return s


def pure(zero):
    """Cohen-Dimca-Orlik test: some pair (a,b) and point at infinity m with no vanishing channel containing a,b and not m."""
    sides = [set(I) for I in zero] + [set(L) - I for I in zero]
    return any(not any(a in I and b in I and m not in I for I in sides)
               for a, b in itertools.combinations(L, 2) for m in L if m not in (a, b))


def orbit(zero):
    """Images of a vanishing set under permutations of 3..7 and 1 <-> 2."""
    for q in itertools.permutations(range(3, 8)):
        for h in ((1, 2), (2, 1)):
            m = dict(zip(L, h + q))
            yield frozenset(channel(m[x] for x in I) for I in zero)


if __name__ == "__main__":
    R = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    K = sixpoint()
    assert 120 - rank(relations({frozenset(q): v for q, v in point([R.randrange(P) for _ in range(4)], K).items()})) == 24
    chans = {channel(I) for r in (2, 3) for I in itertools.combinations(L, r)} - {frozenset((1, 2))}
    cross = [I for I in chans if (1 in I) != (2 in I)]
    assert len(cross) == 30 and all(inv(point([R.randrange(P) for _ in range(4)], K), I) for I in chans - set(cross))
    forms = {}
    zero = [0] * 4
    for I in cross:
        c = inv(point(zero, K), I)
        forms[I] = ([(inv(point([int(i == j) for j in range(4)], K), I) - c) % P for i in range(4)], -c)
    flats = {}
    for r in range(1, 5):
        for S in itertools.combinations(cross, r):
            got = solve([forms[I][0] for I in S], [forms[I][1] for I in S])
            if got and got[0] == r:
                x = got[1]
                van = frozenset(I for I in cross if (sum(a * b for a, b in zip(forms[I][0], x)) - forms[I][1]) % P == 0)
                flats.setdefault(van, (4 - r, x))
    print("strata of vanishing crossing channels over a generic six-point point:", len(flats))
    seen, types, jumps = set(), 0, 0
    for van, (dim, x) in flats.items():
        if van in seen:
            continue
        images = set(orbit(van))
        assert images <= set(flats)
        seen |= images
        types += 1
        d = 120 - rank(relations(point(x, K)))
        assert (d == 24) == pure(van | {frozenset((1, 2))})
        if d != 24:
            jumps += 1
            print("  jump: strata", len(images), "dim", dim, "dim V_7 =", d, "channels", sorted(map(sorted, van)))
    print("types under relabelling:", types, "; dim V_7 = 24 and purity criterion met on all but", jumps)
    star = point(zero, K)
    N = relations(star)
    slots = []
    for q in itertools.permutations((3, 4, 5)):
        b = (6,) + q + (2, 7)
        slots += [kk(b[:k + 1] + (1,) + b[k + 1:]) for k in range(5)]
    print("star: dim V_7 =", 120 - rank(N), "; relations plus the 30 insertions span", rank(np.vstack([N, slots])), "of 120")
