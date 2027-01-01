"""Checks of the all-n Regge construction (Theorem 14): python dressed.py rules|propagator"""
import sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from random import Random


@lru_cache(None)
def dissections(poly):
    """All dissections of a polygon (tuple of labels) into triangles and quadrilaterals, as frozensets of cells."""
    if len(poly) == 2:
        return [frozenset()]
    n, out = len(poly) - 1, []
    for k in (1, 2):
        for mid in combinations(range(1, n), k):
            cut = (0,) + mid + (n,)
            parts = [frozenset()]
            for i, j in zip(cut, cut[1:]):
                parts = [p | q for p in parts for q in dissections(poly[i:j+1])]
            out += [p | {frozenset(poly[i] for i in cut)} for p in parts]
    return out


def terms(poly):
    """(chords, inner sets J, cells, partners) of every graph; a partner of b crosses b and no other chord of the graph."""
    pos = {v: i for i, v in enumerate(poly)}
    n = len(poly)
    side = lambda e: (pos[max(e, key=pos.get)] - pos[min(e, key=pos.get)]) % n in (1, n-1)
    for S in dissections(tuple(poly)):
        nb = {}
        for c in S:
            o = sorted(c, key=pos.get)
            for i in range(len(o)):
                e = frozenset((o[i], o[(i+1) % len(o)]))
                if not side(e):
                    nb.setdefault(e, []).append(c)
        partner = {b: [frozenset((u, v)) for u in cs[0]-b for v in cs[1]-b] for b, cs in nb.items()}
        ok = [b for b, cs in nb.items() if all(len(c) == 3 for c in cs)]
        for k in range(len(ok) + 1):
            for J in combinations(ok, k):
                tri = [c for b in J for c in nb[b]]
                if len(set(tri)) == len(tri):           # no triangle has two massive edges
                    yield nb, set(J), S, partner


def neighbours(b, partner):
    """The four sides of the quadrilateral whose diagonals are b and its partner."""
    (v,), (p,) = [b], partner[b]
    return [frozenset((i, j)) for i in v for j in p]


def amplitude(poly, Y, p, P, E, only=None):
    """Sum of graphs: dressed propagators p, massive exchanges P, quadrilateral contacts E."""
    pos = {v: i for i, v in enumerate(poly)}
    y = lambda e: Y.get(e, F(0))
    tot = F(0)
    for nb, J, S, partner in terms(poly):
        if only and not only(nb, J):
            continue
        val = F(1)
        for b in nb:
            if b in J:
                val *= P(y(b), y(partner[b][0]), sum(y(e) for e in neighbours(b, partner)))
            else:
                val *= p(y(b), [y(e) for e in partner[b]])
        for c in S:
            if len(c) == 4:
                o = sorted(c, key=pos.get)
                val *= E(y(frozenset((o[0], o[2]))), y(frozenset((o[1], o[3]))))
        tot += val
    return tot


def rules():
    """Dihedral symmetry and factorisation at levels 0 and 1 on every chord, exactly, with test functions."""
    N1 = lambda t, s: 2 + 3*t + s                                   # stands for the level-1 kernel N_1(Y_t; y)

    def p(Y, part):                                                 # residue 1 at Y = 0, no other pole
        q = F(1)
        for t in part:
            q *= 1 + t
        return 1/Y + q

    def P(Y, t, s):                                                 # residue N_1 at Y = -1, no other pole
        return N1(t, s)/(1 + Y) + t*s + Y
    E = lambda a, b: 5 + a*b + a + b
    for n in (4, 5, 6, 7):
        R = Random(n)
        poly = list(range(1, n+1))
        chords = [frozenset((i, j)) for i in poly for j in poly if j > i+1 and (i, j) != (1, n)]
        Y = {c: F(R.randint(1, 30), R.randint(1, 7)) for c in chords}
        A = amplitude(poly, Y, p, P, E)
        assert amplitude(poly[1:] + poly[:1], Y, p, P, E) == A == amplitude(poly[::-1], Y, p, P, E)
        for a in chords:
            i, j = sorted(a)
            left, right = poly[i-1:j], poly[j-1:] + poly[:i]
            Z = {**Y, a: F(0)}
            p0 = lambda y0, part: p(y0, part) if y0 != 0 else F(1)  # residue 1 replaces p on a
            got = amplitude(poly, Z, p0, P, E, only=lambda nb, J: a in nb and a not in J)
            assert got == amplitude(left, Z, p, P, E)*amplitude(right, Z, p, P, E)
            # level 1: residue = sum over triangles on both sides of (left trees)(right trees) N_1
            W = {**Y, a: F(-1)}
            P1 = lambda y0, t, s: N1(t, s) if y0 == -1 else P(y0, t, s)
            got = amplitude(poly, W, p, P1, E, only=lambda nb, J: a in J)

            def trees(sub, k):
                """Graphs of sub in which the triangle (sub[0], k, sub[-1]) sits on the massive edge."""
                m = sub.index(k)
                tot = F(0)
                tri = frozenset((sub[0], k, sub[-1]))
                pos = {v: q for q, v in enumerate(sub)}
                for nb, J, S, partner in terms(sub):
                    if tri not in S or any(b < tri for b in J):
                        continue
                    val = F(1)
                    for b in nb:
                        val *= P(W[b], W[partner[b][0]], sum(W.get(e, 0) for e in neighbours(b, partner))) if b in J \
                            else p(W[b], [W[e] for e in partner[b]])
                    for c in S:
                        if len(c) == 4:
                            o = sorted(c, key=pos.get)
                            val *= E(W[frozenset((o[0], o[2]))], W[frozenset((o[1], o[3]))])
                    tot += val
                return tot
            want = F(0)
            for k in left[1:-1]:
                for l in right[1:-1]:
                    s = sum(W.get(frozenset(e), F(0)) for e in ((i, k), (k, j), (j, l), (l, i)))
                    want += trees(left, k)*trees(right, l)*N1(W[frozenset((k, l))], s)
            assert got == want
        # Regge counting: partners of a cross a, partners of the other chords of the graph do not
        count = 0
        for nb, J, S, partner in terms(poly):
            for a in chords:
                if a in nb:
                    cross = lambda c, d: len(c | d) == 4 and sum(min(c) < v < max(c) for v in d) == 1
                    assert all(not cross(e, a) for b in nb if b != a for e in partner[b])
                    assert all(cross(e, a) for e in partner[a])
                    count += 1
        print(f'n = {n}: {sum(1 for _ in terms(poly))} graphs; symmetry, level-0 and level-1 factorisation on {len(chords)} chords; {count} partner checks')


def propagator(gam=0.25, N=12):
    """p(Y; t) = int_0^(1) chi x^(Y-1) k(x t): only pole at Y = 0, and p t^Y -> const (Regge)."""
    import mpmath as mp
    mp.mp.dps = 20
    k = lambda xi: 1 - mp.gammainc(N, xi**-gam, regularized=True)   # 1 - e^-q sum_(i<N) q^i/i!
    h = lambda s: mp.exp(-1/s) if s > 0 else mp.mpf(0)
    chi = lambda x: h(mp.mpf(2)/3 - x)/(h(mp.mpf(2)/3 - x) + h(x - mp.mpf(1)/3))
    cuts = [mp.mpf(10)**e for e in range(-24, 0, 3)] + [mp.mpf(1)/3, mp.mpf(2)/3]
    for Y in (mp.mpf('0.3'), mp.mpf('0.8')):
        const = None
        for t in (10**2, 10**5, 10**8, 10**11, 10**14):
            f = lambda s: chi(mp.exp(s))*mp.exp(s*Y)*k(mp.exp(s)*t)
            val = mp.quad(f, [mp.log(c) for c in [mp.mpf(10)**-60] + cuts])
            print(f'Y = {float(Y)}, t = {t:.0e}: p t^Y = {mp.nstr(val*mp.mpf(t)**Y, 8)}')
    for z in (mp.mpc(0, 1), mp.mpc(-1, '1e-9')):
        print('flatness at arg xi =', mp.nstr(mp.arg(z), 3), [mp.nstr(abs(k(z*mp.mpf(10)**-e) - 1), 3) for e in (4, 8, 12, 16)])


if __name__ == '__main__':
    {'rules': rules, 'propagator': propagator}[sys.argv[1]]()
