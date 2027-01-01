"""Checks for Theorem ZZ of EQUATION.md: the coefficients of the F^4 equation from the algebra of so(N,k). Usage: python -B -X utf8 equation.py (seconds)"""
from itertools import product, permutations
import random
import sympy as sp

random.seed(1)
al, be, ga = sp.symbols('alpha beta gamma')
s = sp.Rational(1, 4)                                       # [X_ea, X_fb] = s (delta_ab J_ef + delta_ef J_ab), as D = (1/2) d/dtheta
delta = lambda i, j: int(i == j)


def rotate(F, e, f, idx):
    """J_ef on a tensor: replaces an index f by e, minus the reverse."""
    out = 0
    for n, i in enumerate(idx):
        out += delta(f, i) * F[idx[:n] + (e,) + idx[n + 1:]] - delta(e, i) * F[idx[:n] + (f,) + idx[n + 1:]]
    return out


def solve(N, k):
    """All (alpha, beta, gamma) for which D_e.D_f F_abcd is symmetric in f, a, b, c, d."""
    vals = {}
    F = {i: vals.setdefault(tuple(sorted(i)), random.randint(-9, 9)) for i in product(range(N), repeat=4)}
    rhs, T = {}, {}
    for idx in product(range(N), repeat=6):
        e, f, *r = idx
        b = g = 0
        for p in permutations(r):
            b += sp.Rational(delta(e, p[0]) * F[(p[1], p[2], p[3], f)] + delta(f, p[0]) * F[(p[1], p[2], p[3], e)], 48)
            g += sp.Rational(delta(p[0], p[1]) * F[(p[2], p[3], e, f)], 24)
        T[idx] = (delta(e, f) * F[tuple(r)], b, g, sp.Rational(k, 2) * s * rotate(F, e, f, tuple(r)))
    eqs = set()
    for idx in product(range(N), repeat=6):
        e, f, a, *r = idx
        d = [x - y for x, y in zip(T[idx], T[(e, a, f, *r)])]
        eqs.add(d[0] * al + d[1] * be + d[2] * ga + d[3])
    return sp.solve(list(eqs - {0}), [al, be], dict=True)


# step 5: t = (10 - k)/4 and the symmetry of D_e.D_f F leave one solution
for k in range(1, 7):
    sol, = solve(2, k)
    assert sol == {al: ga / 6 - sp.Rational(k, 4), be: 4 * ga / 3 - k}
    g, = sp.solve(sol[al] + sol[be] / 2 + sp.Rational(k, 2) - sp.Rational(10 - k, 4), ga)
    assert (sol[al].subs(ga, g), sol[be].subs(ga, g), g) == (sp.Rational(2 - k, 4), 4 - k, 3)
print('k = 1 to 6: alpha = (2 - k)/4, beta = 4 - k, gamma = 3')

# one charge p in SO(2,k): X_ea p_f = delta_ef P_a / 2 and X_ea P_b = delta_ab p_e / 2. What the W loop leaves over in the full equation
N = 2
b0, c0 = sp.symbols('b0 c0')                                # integration constants of B and C
y = sp.Symbol('y', positive=True)
for k in range(1, 7):
    p, P = sp.symbols('p:%d' % N), sp.symbols('P:%d' % k, positive=True)
    x = sum(q * q for q in P)
    A = y ** (1 - sp.Rational(k, 2))
    B = sp.integrate(A, y) / 2 + b0                         # B' = A/2 and C' = B/2 make the gradient symmetric
    C = sp.integrate(B, y) / 2 + c0
    A, B, C = (f.subs(y, x) for f in (A, B, C))

    def F(i):
        a, b, c, d = i
        out = p[a] * p[b] * p[c] * p[d] * A
        for m, n in (((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))):
            out += (delta(*m) * p[n[0]] * p[n[1]] + delta(*n) * p[m[0]] * p[m[1]]) * B + delta(*m) * delta(*n) * C
        return out

    def X(e, a, f):
        return P[a] * sp.diff(f, p[e]) / 2 + p[e] * sp.diff(f, P[a]) / 2

    left_over = {}
    for idx in [(0, 0, 0, 0, 0, 0), (0, 0, 1, 1, 1, 1), (0, 1, 0, 0, 0, 1), (1, 1, 0, 0, 1, 1), (0, 0, 0, 0, 0, 1)]:
        e, f, *r = idx
        r = tuple(r)
        d = sum(X(e, a, X(f, a, F(r))) + X(f, a, X(e, a, F(r))) for a in range(k)) / 2 - sp.Rational(2 - k, 4) * delta(e, f) * F(r)
        for q in permutations(r):
            d -= sp.Rational(4 - k, 48) * (delta(e, q[0]) * F(q[1:] + (f,)) + delta(f, q[0]) * F(q[1:] + (e,)))
            d -= sp.Rational(3, 24) * delta(q[0], q[1]) * F(q[2:] + (e, f))
        for n in (1, 2):                                    # two points of the moduli space with different charges
            at = {q: sp.Rational(n + j + (j * j) % 3, 3) for j, q in enumerate(p + P)}
            left_over[idx, n] = sp.expand(sp.expand_log(d.subs(at), force=True))
    zero = {b0: 0, c0: 0}
    if k == 4:                                              # smooth in x: the logarithms cancel, but the tensor depends on the charge
        assert all(v.has(sp.log) is False for v in left_over.values()) and any(v.subs(zero) != 0 for v in left_over.values())
        print('k = 4: one W boson leaves a term without logarithm or pole, from the divergence of a single loop')
    elif k == 6:                                            # a multiple of the symmetric delta delta delta, whose components are 1, 0, 1/5, 1/5, 1/5
        want = dict(zip(sorted({i for i, _ in left_over}), (1, 0, sp.Rational(1, 5), sp.Rational(1, 5), sp.Rational(1, 5))))
        assert {i: want[i] for i, _ in left_over} == {i: v.subs(zero) / sp.Rational(-15, 8) for (i, n), v in left_over.items()}
        print('k = 6: one W boson leaves the constant -15/8 delta delta delta')
    else:
        assert all(v.subs(zero) == 0 for v in left_over.values())
        print('k = %d: the loop of one W boson obeys the full equation' % k)
