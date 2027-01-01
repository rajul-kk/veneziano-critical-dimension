"""Star step of the seven-point extension, exact mod p to first order in the distance to the star. Usage: python star7.py [seed]"""
import itertools
import random
import sys

import numpy as np

from extend7 import P, BASIS, L, rank, relations

R = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
F = frozenset


class Jet:
    """a + b*eps mod P."""

    def __init__(self, a, b=0):
        self.a, self.b = a % P, b % P

    def __add__(self, o):
        return Jet(self.a + o.a, self.b + o.b)

    def __mul__(self, o):
        return Jet(self.a * o.a, self.a * o.b + self.b * o.a)

    def inverse(self):
        i = pow(self.a, -1, P)
        return Jet(i, -self.b * i * i)


def kinematics(legs, zero=()):
    """Random conserved invariants of massless legs, with the pairs in zero set to 0."""
    pairs = [F(q) for q in itertools.combinations(legs, 2)]
    A = [[int(x in q) for q in pairs] for x in legs] + [[int(q == z) for q in pairs] for z in zero]
    s = [R.randrange(P) for _ in pairs]
    piv = []
    for c in range(len(pairs)):
        k = next((i for i in range(len(piv), len(A)) if A[i][c] % P), None)
        if k is None:
            continue
        r = len(piv)
        A[r], A[k] = A[k], A[r]
        i = pow(A[r][c], -1, P)
        A[r] = [x * i % P for x in A[r]]
        for j in range(len(A)):
            if j != r and A[j][c]:
                A[j] = [(x - A[j][c] * y) % P for x, y in zip(A[j], A[r])]
        piv.append(c)
    for r, c in enumerate(piv):
        s[c] = -sum(A[r][f] * s[f] for f in range(len(pairs)) if f not in piv) % P
    return dict(zip(pairs, s))


def trees(legs):
    """Cubic trees rooted at an extra leg, as (words of the nested commutator, internal clusters)."""
    if len(legs) == 1:
        return [({legs: 1}, [])]
    out = []
    for r in range(1, len(legs)):
        for A in itertools.combinations(legs[1:], r):
            B = tuple(x for x in legs if x not in A)
            for (w1, c1), (w2, c2) in itertools.product(trees(B), trees(A)):
                w = {}
                for (u, a), (v, b) in itertools.product(w1.items(), w2.items()):
                    w[u + v] = a * b
                    w[v + u] = -a * b
                out.append((w, c1 + c2 + [X for X in (A, B) if len(X) > 1]))
    return out


TREES = trees((2, 3, 4, 5, 6))
assert len(TREES) == 105


def word(o):
    """The cyclic ordering o rotated so that leg 7 is last, without leg 7."""
    k = o.index(7)
    return o[k + 1:] + o[:k]


def m0_row(o, props):
    """Row o of the six-point bi-adjoint matrix: jets indexed by words."""
    out = {}
    for (w, _), d in zip(TREES, props):
        if word(o) in w:
            for u, a in w.items():
                x = d * Jet(a * w[word(o)])
                out[u] = out[u] + x if u in out else x
    return out


def contribution(j, o, s, u, f):
    """Order eps^0 of the violated relations from the pole s_1j, for the six-point row o with leg j standing for (1j)."""
    x = s[F((1, j))]
    t = {q: s[q] + x * Jet(-u[q]) for q in s}
    K = {F(q): t[F(q)] + (t[F((1, *(set(q) - {j})))] if j in q else Jet(0)) for q in itertools.combinations(range(2, 8), 2)}

    def sI(I):
        return sum((K[F(q)] for q in itertools.combinations(I, 2)), Jet(0))
    props = []
    for _, c in TREES:
        d = Jet(1)
        for I in c:
            d = d * sI(I)
        props.append(d.inverse())
    tot = {}
    for k in range(6):
        p = list(o)
        q = F((p[k], p[(k + 1) % 6]))
        p[k], p[(k + 1) % 6] = p[(k + 1) % 6], p[k]
        for w, v in m0_row(tuple(p), props).items():
            v = v * K[q] * K[q]
            tot[w] = tot[w] + v if w in tot else v
    if f:
        g = sum((v * v * v for v in K.values()), Jet(0))
        tot = {w: v * g for w, v in tot.items()}
    b = np.zeros((2, 120), dtype=np.int64)
    for w, v in tot.items():
        cyc = w + (7,)
        k = cyc.index(j)
        for ins, sg in ((cyc[:k] + (1,) + cyc[k:], 1), (cyc[:k + 1] + (1,) + cyc[k + 1:], -1)):
            i = ins.index(6)
            ins = ins[i:] + ins[:i]
            if ins[-1] == 7:
                b[0, BASIS[ins[1:-1]]] += sg * v.a
                b[1, BASIS[ins[1:-1]]] += sg * v.b
    b %= P
    N0, N1 = relations({q: v.a for q, v in s.items()}), relations({q: v.b for q, v in s.items()})

    def dot(N, v):
        return (N * v % P).sum(axis=1) % P
    assert not dot(N0, b[0]).any()
    return (dot(N0, b[1]) + dot(N1, b[0])) % P * pow(x.b, -1, P) % P


star = kinematics(L, [F((1, j)) for j in range(2, 7)])
v = kinematics(L)
s = {q: Jet(star[q], v[q]) for q in star}
N = relations(star)
base = rank(N)
for f in (False, True):
    for rest in ((2, 3, 4, 5, 6, 7), (4, 2, 7, 3, 6, 5)):
        parts = []
        for j, sg in ((rest[0], 1), (rest[-1], -1)):
            u = kinematics(L)
            i = pow(u[F((1, j))], -1, P)
            parts.append(sg * contribution(j, rest, s, {q: x * i % P for q, x in u.items()}, f) % P)
        extra = [rank(np.hstack([N, r[:, None]])) - base for r in (parts[0], parts[1], (parts[0] - parts[1]) % P, (parts[0] + parts[1]) % P)]
        print("prefactor" if f else "plain    ", "row 1", *rest, "| obstruction: single poles", extra[:2], "difference", extra[2], "sum", extra[3])
