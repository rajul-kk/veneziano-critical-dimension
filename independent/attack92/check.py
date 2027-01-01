"""Independent checks of Theorem SS'. Usage: python -B -X utf8 check.py (about a minute)"""
from itertools import combinations, combinations_with_replacement, product
import numpy as np
import sympy as sp
from scipy.optimize import linprog

# 1. The averaged equation as a tensor equation in e, f, for general k, without rotation averaging.
# X = (x, m): a U-invariant F obeys X_eg F = kappa_eg F with kappa_eg = x_e d/dm_g - m_g d/dx_e (up to sign),
# and the commutator gives delta_ef * D, where D is the total scaling derivative in the size of Lambda.
k, al, be, ga, u, y, X2, s = sp.symbols('k alpha beta gamma u y X2 s')
x = sp.symbols('x1 x2')
M = sp.Symbol('M')                                            # sum of m_g^2


def rhs(F, e, f):
    """4 x the supergravity right-hand side, contracted with X; F = F(x, M), e and f in K."""
    d = lambda G, i: sp.diff(G, x[i])
    return (2 - k) * int(e == f) * F + (4 - k) * (x[e] * d(F, f) + x[f] * d(F, e)) / 2 + (x[0] ** 2 + x[1] ** 2 + M) * d(d(F, e), f)


def rotations(F, e, f):
    """Sum over g of kappa_eg kappa_fg F, symmetrised, for F depending on m through M only."""
    d = lambda G, i: sp.diff(G, x[i])
    FM = sp.diff(F, M)

    def one(e, f):                                            # kappa_fg F = m_g H, with H = 2 x_f F_M - d_f F
        H = 2 * x[f] * FM - d(F, f)
        return x[e] * (k * H + 2 * M * sp.diff(H, M)) - M * d(H, e)
    return (one(e, f) + one(f, e)) / 2


def equation(F, D, e, f):
    return sp.expand(rotations(F, e, f) + int(e == f) * D * F - rhs(F, e, f))


# 1a. Exact solution for one charge Q: a y^4 + b y^2 X^2 + c X^4, y = Q_L.X, u = |Q_R|^2. Structures Q_eQ_f, X_(eQ_f), delta_ef.
G = al * u ** (1 - k / 2) * y ** 4 + be * u ** (2 - k / 2) * y ** 2 * X2 + ga * u ** (3 - k / 2) * X2 ** 2
Gy, Gu, GX = (sp.diff(G, v) for v in (y, u, X2))
structures = [
    2 * k * Gu + 4 * u * sp.diff(G, u, 2) - X2 * sp.diff(G, y, 2),                                                    # Q_e Q_f
    k * Gy + 4 * u * sp.diff(G, y, u) - (4 - k) * Gy - 4 * X2 * sp.diff(G, y, X2),                                     # X_e Q_f + X_f Q_e, twice
    u * sp.diff(G, y, 2) - 2 * (4 - k) * GX - 4 * X2 * sp.diff(G, X2, 2),                                              # X_e X_f
    2 * u * Gu - (2 - k) * G - 2 * X2 * GX]                                                                            # delta_ef
eqs = []
for S in structures:
    eqs += sp.Poly(sp.expand(sp.powsimp(sp.expand(S * u ** (k / 2)), force=True)), y, X2).coeffs()
sol = sp.solve([sp.simplify(e) for e in eqs], (be, ga), dict=True)
print('1a. single-charge solution |Q_R|^(2-k):', sol)
assert len(sol) == 1

# 1b. Take Q in Lambda (null), average its direction: an independent solution of the reduced equation with D = 6 - k.
r2 = x[0] ** 2 + x[1] ** 2
Fnull = sp.expand((al * 3 * M ** 2 / (k * (k + 2)) + be * M / k * (r2 + M) + ga * (r2 + M) ** 2).subs(sol[0]))
print('1b. reduced equation on it (D = 6 - k):', [sp.simplify(equation(Fnull, 6 - k, e, f)) for e, f in ((0, 0), (0, 1))])
assert all(sp.simplify(equation(Fnull, 6 - k, e, f)) == 0 for e, f in ((0, 0), (0, 1)))

# 1c. General quartic at the scaling of the sources, D = -k.
c = sp.symbols('c0:9')
f4 = sum(c[i] * x[0] ** (4 - i) * x[1] ** i for i in range(5))
F = f4 + M * (c[5] * x[0] ** 2 + c[6] * x[0] * x[1] + c[7] * x[1] ** 2) + c[8] * M ** 2
for e, f in ((0, 0), (0, 1), (1, 1)):
    assert sp.expand(equation(f4, -k, e, f) + sp.diff(r2 * f4, x[e], x[f])) == 0
print('1c. for F = F(x): lhs - rhs = -d_e d_f (x^2 F) for every e, f in K')
rows = [co for e, f in ((0, 0), (0, 1), (1, 1)) for co in sp.Poly(equation(F, -k, e, f), *x, M).coeffs()]
# sources sit only in M^0: the equations with M are homogeneous, and those alone must kill c5..c8
rowsM = [co for e, f in ((0, 0), (0, 1), (1, 1)) for mon, co in sp.Poly(equation(F, -k, e, f), *x, M).terms() if mon[2] > 0]
for kk in range(1, 7):
    A = sp.Matrix([[sp.diff(r, ci).subs(k, kk) for ci in c] for r in rows])
    AM = sp.Matrix([[sp.diff(r, ci).subs(k, kk) for ci in c] for r in rowsM])
    kills = all(v[i] == 0 for v in AM.nullspace() for i in (5, 6, 7, 8))
    print('    k = %d: homogeneous solutions %d, M-equations alone kill the Kaluza-Klein traces: %s' % (kk, len(A.nullspace()), kills))
    assert not A.nullspace() and kills

# 2. x^2 | sum w (q.x)^6 iff the degree-6 harmonic part vanishes iff w is in the kernel of a positive Gram matrix.


def zonal(N, dots, a, b):
    """Degree-6 zonal harmonic in N dimensions at (q, q'), for scaled integer dots; a, b = scaled norms."""
    if N == 1:
        return 0
    n = a * b
    return dots ** 6 - 15 / (N + 8) * n * dots ** 4 + 45 / ((N + 8) * (N + 6)) * n ** 2 * dots ** 2 - 15 / ((N + 8) * (N + 6) * (N + 4)) * n ** 3


def unit(n, *entries):
    v = np.zeros(n)
    for i, a in entries:
        v[i] = a
    return v


def lines_system(name, n):
    """Orbits of root lines."""
    pm = [unit(n, (i, 1), (j, t)) for i, j in combinations(range(n), 2) for t in (1, -1)]
    if name == 'A':
        return [np.array([unit(n + 1, (i, 1), (j, -1)) for i, j in combinations(range(n + 1), 2)])]
    if name == 'D':
        return [np.array(pm)]
    if name == 'B':                                           # B, C and BC: all multiples of e_i count together
        return [np.array(pm), np.eye(n)]
    if name == 'G':
        a = [unit(3, (i, 1), (j, -1)) for i, j in combinations(range(3), 2)]
        return [np.array(a), np.array([unit(3, (0, -1), (1, -1), (2, -1)) + 3 * unit(3, (i, 1)) for i in range(3)])]
    half = [np.array(v) / 2 for v in product((1, -1), repeat=n if name == 'F' else 8) if v[0] == 1]
    if name == 'F':
        return [np.array(pm), np.vstack([np.eye(4), np.array(half)])]
    e8 = np.array([unit(8, (i, 1), (j, t)) for i, j in combinations(range(8), 2) for t in (1, -1)] + [h for h in half if np.prod(h) > 0])
    r1, r2 = unit(8, (0, 1), (1, 1)), unit(8, (1, -1), (2, 1))
    if n <= 7:
        e8 = e8[e8 @ r1 == 0]
    if n == 6:
        e8 = e8[e8 @ r2 == 0]
    return [e8]


def gram(components):
    """Normalised Gram matrix of the harmonic parts for a list of (name, rank)."""
    orbits = [(i, o) for i, (name, n) in enumerate(components) for o in lines_system(name, n)]
    N = sum(n for _, n in components)
    g = np.zeros((len(orbits),) * 2)
    for a, (i, o) in enumerate(orbits):
        for b, (j, p) in enumerate(orbits):
            dots = p @ o[0] if i == j else np.zeros(len(p))
            g[a, b] = len(o) * np.sum(zonal(N, dots, o[0] @ o[0], p[0] @ p[0]))
    size = np.array([len(o) * (o[0] @ o[0]) ** 3 for _, o in orbits])
    return g / np.outer(size, size), [i for i, _ in orbits], size


def solve(components):
    """Weights >= 0, not all zero on any component, in the kernel; None if there are none."""
    g, owner, size = gram(components)
    A_ub = -np.array([[float(o == i) for o in owner] for i in range(len(components))])
    r = linprog(np.zeros(len(owner)), A_ub=A_ub, b_ub=-np.ones(len(components)), A_eq=g * 1e3, b_eq=np.zeros(len(owner)), bounds=(0, 1e4), method='highs',
                options={'primal_feasibility_tolerance': 1e-9})
    return r.x / size if r.status == 0 else None


simple = lambda n: [('A', n)] + ([('B', n)] if n >= 2 else []) + ([('D', n)] if n >= 4 else []) + ([('G', 2)] if n == 2 else []) + \
    ([('F', 4)] if n == 4 else []) + ([('E', n)] if 6 <= n <= 8 else [])
label = lambda comps: '+'.join('%s%d' % c for c in comps)
single = [((t,), solve([t])) for n in range(1, 27) for t in simple(n)]
print('2. irreducible, rank <= 26:', ', '.join(label(c) for c, w in single if w is not None))
for n in range(3, 17):
    w = solve([('B', n)])
    assert w is not None and abs(w[1] - (32 - 2 * n) * w[0]) < 1e-6 * w[0] * 32
assert max(sum(n for _, n in c) for c, w in single if w is not None) == 16
small = [t for n in range(1, 18) for t in simple(n)]
pairs = [p for p in combinations_with_replacement(small, 2) if sum(n for _, n in p) <= 18 and solve(list(p)) is not None]
print('   two components, rank <= 18:', ', '.join(map(label, pairs)))
tiny = [t for n in (1, 2, 4, 8) for t in simple(n)]
assert not [p for p in combinations_with_replacement(tiny, 3) if solve(list(p)) is not None]
print('   three components from rank 1, 2, 4, 8: none')

# 3. Known theories: weight of a line = density of charges in the unit cell of Wilson lines = 1/(index of allowed n in Lambda).
# Root of norm 2: density 1. Root of norm 2p with q/p in the dual of L: n must lie in p Lambda* , density p^-(unscaled U's).


def test(name, roots, tol=1e-9):
    """roots: list of (array of vectors, density). Checks x^2 | P, and returns the harmonic norm relative to the trivial bound."""
    v = np.vstack([r for r, _ in roots])
    w = np.concatenate([np.full(len(r), d) for r, d in roots])
    N = np.linalg.matrix_rank(v)
    n = np.sum(v * v, axis=1)
    z = zonal(N, v @ v.T, n[:, None], n[None, :])
    ratio = (w @ z @ w) / (w @ n ** 3) ** 2
    print('   %-34s N = %2d, harmonic part %.1e -> %s' % (name, N, abs(ratio), 'holds' if abs(ratio) < tol else 'FAILS'))
    return abs(ratio) < tol


pad = lambda a, l, r: np.hstack([np.zeros((len(a), l)), a, np.zeros((len(a), r))])
D = lambda n: lines_system('D', n)[0]
E8 = lines_system('E', 8)[0]
D4long = np.vstack([2 * np.eye(4), 2 * lines_system('F', 4)[1][4:]])     # norm 4, half of it in D4*
a2, a2long = lines_system('G', 2)
print('3. known theories, cusp by cusp:')
ok = [test('heterotic E8+E8', [(pad(E8, 0, 8), 1), (pad(E8, 8, 0), 1)]),
      test('heterotic D16', [(D(16), 1)]),
      test('CHL Z2, d <= 9, K = E8', [(E8, 1)]),
      test('CHL Z2, d <= 8, K = D8 (C8)', [(D(8), 1), (2 * np.eye(8), 1 / 4)]),
      test('CHL Z2, d <= 7, K = D4+D4 (F4+F4)', [(pad(D(4), 0, 4), 1), (pad(D(4), 4, 0), 1), (pad(D4long, 0, 4), 1 / 8), (pad(D4long, 4, 0), 1 / 8)]),
      test('CHL Z2, d <= 6, K = D8*(2) (B8)', [(2 ** .5 * np.eye(8), 1), (2 ** .5 * D(8), 1 / 16)]),
      test('CHL Z2, d <= 5, K = E8(2)', [(2 ** .5 * E8, 1 / 32)]),
      test('CHL Z3, d <= 7, K = A2+A2 (G2+G2)', [(pad(a2, 0, 3), 1), (pad(a2, 3, 0), 1), (pad(a2long, 0, 3), 1 / 27), (pad(a2long, 3, 0), 1 / 27)])]
assert all(ok)
print('   controls (must fail):')
bad = [test('II_{2,26} at the cusp D24', [(D(24), 1)]),
       test('CHL C8 with density 1/2', [(D(8), 1), (2 * np.eye(8), 1 / 2)]),
       test('A2+A2 without long roots', [(pad(a2, 0, 3), 1), (pad(a2, 3, 0), 1)]),
       test('D4+D4 with density 1/4', [(pad(D(4), 0, 4), 1), (pad(D(4), 4, 0), 1), (pad(D4long, 0, 4), 1 / 4), (pad(D4long, 4, 0), 1 / 4)])]
assert not any(bad)
print('done')
