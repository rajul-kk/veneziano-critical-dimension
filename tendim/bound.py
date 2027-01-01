"""Exact checks for Theorems SS' and TT of BOUND.md: root systems with x^2 | sum w (q.x)^6, vanishing Kaluza-Klein traces, null shifts. Usage: python -B -X utf8 bound.py (seconds)"""
from fractions import Fraction
from itertools import combinations, product
import random
import sympy as sp


def reduce_mod(P, x):
    """Remainder of P modulo sum x_i^2, eliminating x_0^2."""
    return sp.rem(sp.expand(P), sum(v ** 2 for v in x), x[0])


# Lemma 3, power sums: identities in p_n, checked for several ranks; they are symmetric polynomials of degree 6 with coefficients linear in N
A, B = sp.symbols('A B')
for N in range(3, 8):
    x = sp.symbols('x0:%d' % N)
    p = lambda n: sum(v ** n for v in x)
    P = A * p(6) + B * sum((a + b) ** 6 + (a - b) ** 6 for a, b in combinations(x, 2))
    assert sp.expand(P - (A + (2 * N - 32) * B) * p(6) - 30 * B * p(4) * p(2)) == 0
    assert reduce_mod(p(6), x) != 0
    Q = sum((a - b) ** 6 for a, b in combinations(x, 2))
    assert sp.expand(Q - N * p(6) + 6 * p(5) * p(1) - 15 * p(4) * p(2) + 10 * p(3) ** 2) == 0
print('D, B, C, BC: P = [A + (2N - 32) B] p6 + 30 B p4 p2, so A = (32 - 2N) B and N <= 16')


# A_n, M = n + 1: on sum x = sum x^2 = 0, p3 = 3 e3 and p6 = 3 e3^2 - 6 e6; e6 is zero for M < 6 and free for M >= 6
value = lambda M, e3, e6: M * (3 * e3 ** 2 - 6 * e6) - 10 * (3 * e3) ** 2
assert all(value(M, 1, 0) for M in (3, 4, 5)) and sp.Poly(value(sp.Symbol('M'), 0, 1)).as_expr() == -6 * sp.Symbol('M')
print('A_n, n >= 2: P does not vanish on x^2 = 0')


half = Fraction(1, 2)
e8 = [tuple(half * s for s in signs) for signs in product((1, -1), repeat=8) if signs.count(-1) % 2 == 0]
for a, b in combinations(range(8), 2):
    for s, t in product((1, -1), repeat=2):
        v = [Fraction(0)] * 8
        v[a], v[b] = Fraction(s), Fraction(t)
        e8.append(tuple(v))
dot = lambda u, v: sum(a * b for a, b in zip(u, v))
r1 = e8[-1]
r2 = next(r for r in e8 if dot(r, r1) == -1)
systems = {'E8': (e8, []), 'E7': ([r for r in e8 if dot(r, r1) == 0], [r1]), 'E6': ([r for r in e8 if dot(r, r1) == dot(r, r2) == 0], [r1, r2])}
for name, (roots, normals) in systems.items():
    # null vectors u + iv from orthogonal u, v of equal norm, sums of two roots (single roots are too special for E7)
    sums = sorted({tuple(a + 2 * b for a, b in zip(r, q)) for r, q in combinations(roots[::5], 2)})[::7]
    found = []
    for u, v in combinations(sums, 2):
        if dot(u, v) == 0 and dot(u, u) == dot(v, v):
            re = im = 0
            for r in roots:
                a, b = dot(r, u), dot(r, v)
                re += a ** 6 - 15 * a ** 4 * b ** 2 + 15 * a ** 2 * b ** 4 - b ** 6
                im += 6 * a ** 5 * b - 20 * a ** 3 * b ** 3 + 6 * a * b ** 5
            found.append((int(re), int(im)))
        if len(found) == 6:
            break
    print('%s: %d roots, P on null vectors u + iv: %s' % (name, len(roots), found))
    assert len(roots) == {'E8': 240, 'E7': 126, 'E6': 72}[name] and found and any(map(any, found)) == (name != 'E8')

# Step 3: Kaluza-Klein traces. F = f x^4 + g x^2 M + h M^2 (M = sum of the k squares m^2), sources only in x^4
k, X, M, f, g, h, s = sp.symbols('k X M f g h s')             # X = x_i^2
F = f * X ** 2 + g * X * M + h * M ** 2
x_dx = lambda G: 2 * X * sp.diff(G, X)
dxx = lambda G: 2 * sp.diff(G, X) + 4 * X * sp.diff(G, X, 2)
lap_m = lambda G: 2 * k * sp.diff(G, M) + 4 * M * sp.diff(G, M, 2)
m_dm = lambda G: 2 * M * sp.diff(G, M)
# sum over m of (x d_m - m d_x)^2 = x^2 Lap_m + M d_x^2 - k x d_x - m.d_m - 2 x d_x m.d_m
rot = X * lap_m(F) + M * dxx(F) - k * x_dx(F) - m_dm(F) - 2 * x_dx(m_dm(F))
eq = sp.expand((2 - k) * F + (4 - k) * x_dx(F) + (X + M) * dxx(F) + k * F - rot - s * X ** 2)
sol = sp.solve(sp.Poly(eq, X, M).coeffs(), (f, g, h), dict=True)
print('Kaluza-Klein traces for symbolic k:', sol)
assert sol == [{f: s / 30, g: 0, h: 0}]

# Theorem TT: close a set of W charges (root, shift) under reflections; read off p, s and the densities. Shifts in units of Lambda_B / 2


def closure(gens, k):
    """All images q + n of the generators under the reflections; n modulo 8 half units, enough to see Lambda_B / 2 Lambda_B."""
    seen, todo = set(gens), list(gens)
    while todo:
        Q = todo.pop()
        for R in list(seen):
            for (q, n), (r, m) in ((Q, R), (R, Q)):
                c2 = Fraction(2 * sum(a * b for a, b in zip(q, r)), sum(a * a for a in r))
                assert c2.denominator == 1
                new = (tuple(a - c2 * b for a, b in zip(q, r)), tuple(int(a - c2 * b) % 8 for a, b in zip(n, m)))
                new = (tuple(map(int, new[0])), new[1])
                if new not in seen:
                    seen.add(new)
                    todo.append(new)
    return seen


random.seed(2)
for k_, p_, s_ in ((1, 1, 0), (1, 0, 2), (1, 1, 1), (2, 1, 0), (2, 1, 3)):
    zero = (0,) * k_
    unit = [tuple(2 * (i == a) for i in range(k_)) for a in range(k_)]   # generators of Lambda_B
    cosets = list(product((0, 1), repeat=k_))
    W = [((1, -1, 0), zero), ((0, 1, -1), zero), ((0, 1, 1), zero)] + [((1, -1, 0), u) for u in unit]
    W += [((2, 0, 0), tuple(2 * c for c in n)) for n in random.sample(cosets, p_)] + [((1, 0, 0), n) for n in random.sample(cosets, s_)]
    S = closure(W, k_)
    count = lambda q: len({n for r, n in S if r == q})
    full = 4 ** k_                                            # classes of Lambda_B mod 8 half units
    assert count((1, 1, 0)) == count((0, 1, -1)) == full and count((0, 2, 0)) * 2 ** k_ == p_ * full and count((0, 0, 1)) == s_ * full
print('TT: reflections keep p classes for 2e_i (density p/2^k) and s classes for e_i (density s), for five choices of k, p, s')
for name, short, long_, N in (('F4', (24, 2), (24, 4), 4), ('G2', (6, 2), (6, 6), 2)):
    # x^2 | P means that the degree-6 harmonic part vanishes: here both orbits are 4-designs, so test P on one null vector
    roots = {'F4': ([v for v in product((-1, 0, 1), repeat=4) if sum(map(abs, v)) == 2], [tuple(2 * a for a in v) for v in product((-1, 0, 1), repeat=4) if sum(map(abs, v)) == 1] + list(product((1, -1), repeat=4))),
             'G2': ([(1, -1, 0), (-1, 1, 0), (0, 1, -1), (0, -1, 1), (1, 0, -1), (-1, 0, 1)], [(2, -1, -1), (-2, 1, 1), (-1, 2, -1), (1, -2, 1), (-1, -1, 2), (1, 1, -2)])}[name]
    x = (1, 1, 1, sp.sqrt(-3)) if name == 'F4' else (1, sp.Rational(-1, 2) + sp.sqrt(-3) / 2, sp.Rational(-1, 2) - sp.sqrt(-3) / 2)
    P_short, P_long = (sp.simplify(sum(sp.expand(sum(a * b for a, b in zip(r, x)) ** 6) for r in orbit)) for orbit in roots)
    print('%s: density of long roots needed: %s' % (name, -P_short / P_long))
    assert (len(roots[0]), len(roots[1])) == (short[0], long_[0]) and -P_short / P_long == {'F4': sp.Rational(1, 8), 'G2': sp.Rational(1, 27)}[name]
