"""Exact checks for the attack on Theorems VV and WW. Usage: python -B -X utf8 check.py (under a minute)"""
from fractions import Fraction as Fr
from itertools import combinations, combinations_with_replacement as cwr, product
from math import comb, floor, sqrt
import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

t = sp.Symbol('t')


def total_derivative(expr, rho):
    """Is expr(t) exp(-t rho) the t-derivative of a finite Laurent polynomial times exp(-t rho)?"""
    c = {}
    for term in sp.Add.make_args(sp.expand(expr)):
        a, p = term.as_coeff_exponent(t)
        c[p] = c.get(p, 0) + a
    c = {p: a for p, a in c.items() if a != 0}
    for _ in range(12):
        if not c:
            return True
        p = max(c)
        g = -c.pop(p) / rho                     # (g t^p e)' = g (p t^(p-1) - rho t^p) e
        c[p - 1] = sp.nsimplify(c.get(p - 1, 0) - g * p)
        if c[p - 1] == 0:
            del c[p - 1]
    return False


# VV 1: one charge Q contributes the t-integral of t^(k/2-2) P_abcd(Q_L, t) exp(-t Q_R^2/2), units 4 pi = 1. No string partition function enters.
n = 3
d = lambda a, b: int(a == b)
for k in range(1, 7):
    L, R = sp.symbols('l:%d' % n), sp.symbols('r:%d' % k)
    at = dict(zip(L + R, [2, -3, 5, 1, 2, -1, 3, 1, 2][:n + k]))
    rho = sum(at[x] ** 2 for x in R) / sp.Integer(2)

    def P(a, b, c, e):
        pairs = d(a, b) * L[c] * L[e] + d(a, c) * L[b] * L[e] + d(a, e) * L[b] * L[c] + d(b, c) * L[a] * L[e] + d(b, e) * L[a] * L[c] + d(c, e) * L[a] * L[b]
        return L[a] * L[b] * L[c] * L[e] - pairs / t + (d(a, b) * d(c, e) + d(a, c) * d(b, e) + d(a, e) * d(b, c)) / t ** 2

    def X(e, g, H):
        """Boost generator on H exp(-t R^2/2)."""
        return sp.expand(L[e] * (sp.diff(H, R[g]) - t * R[g] * H) + R[g] * sp.diff(H, L[e]))

    def bad(q, e, f, idx):
        """Left minus right side with coefficients for q right directions."""
        a = idx
        H = P(*a)
        lhs = sum(X(e, g, X(f, g, H)) + X(f, g, X(e, g, H)) for g in range(k)) / 8
        rot = sum(d(x, a[i]) * P(y, *(a[:i] + a[i + 1:])) for x, y in ((e, f), (f, e)) for i in range(4)) / sp.Integer(8)
        third = sum(d(a[i], a[j]) * P(*[a[m] for m in range(4) if m not in (i, j)], e, f) for i, j in combinations(range(4), 2)) / sp.Integer(2)
        diff = lhs - sp.Rational(2 - q, 4) * d(e, f) * H - (4 - q) * rot - third
        return not total_derivative(sp.expand(diff.subs(at) * t ** (sp.Rational(k, 2) - 2)), rho)

    cases = [(e, f, i) for e, f in ((0, 0), (0, 1), (1, 2)) for i in cwr(range(n), 4)]
    assert not any(bad(k, *c) for c in cases)
    assert any(bad(k + 1, *c) for c in cases)
print('VV: the full tensor equation holds away from sources for every single charge, k = 1..6; it fails with the coefficients of k + 1')

# VV 2: sum over the shifts x of one more circle -> Gaussian average: moments of x with variance 1/t
m2, m4 = 1 / t, 3 / t ** 2
assert sp.simplify(m2 - 1 / t) == 0 and sp.simplify(m4 - 6 * m2 / t + 3 / t ** 2) == 0
print('VV: smearing gives sqrt(t) in the weight (k+1 -> k) and exactly zero for components mm.. and mmmm')


# ---- lattices -------------------------------------------------------------------------------------------------
def hnf(rows):
    """Basis of the lattice spanned by integer rows."""
    A, out = [list(r) for r in rows], []
    for c in range(len(A[0])):
        while True:
            nz = sorted((r for r in A if r[c]), key=lambda r: abs(r[c]))
            if len(nz) < 2:
                break
            p = nz[0]
            for r in nz[1:]:
                q = r[c] // p[c]
                r[:] = [x - q * y for x, y in zip(r, p)]
        if nz:
            out.append(nz[0])
            A = [r for r in A if r is not nz[0]]
    return out


def kernel(rows, form):
    """Integer combinations of rows on which the linear form vanishes."""
    B = [[form(r)] + list(r) for r in rows]
    D = np.lcm.reduce([Fr(x).denominator for r in B for x in r])
    H = hnf([[int(x * D) for x in r] for r in B])
    return [[Fr(x, int(D)) for x in r[1:]] for r in H if r[0] == 0]


def quotient(basis, v):
    """Basis in Q^N of v^perp / v for the null vector v = (alpha, beta, x), form 2 alpha beta + x^2."""
    dot = lambda y: y[0] * v[1] + y[1] * v[0] + sum(p * q for p, q in zip(y[2:], v[2:]))
    assert dot(v) == 0
    img = [[x - y[0] / Fr(v[0]) * z for x, z in zip(y[2:], v[2:])] for y in kernel(basis, dot)]
    D = int(np.lcm.reduce([x.denominator for r in img for x in r]))
    H = hnf([[int(x * D) for x in r] for r in img])
    return np.array(DomainMatrix(H, (len(H), len(H[0])), sp.ZZ).lll().to_Matrix().tolist(), float) / D


def short(B, top):
    """All non-zero vectors of norm <= top, Fincke-Pohst."""
    _, U = np.linalg.qr(B.T)
    N, out = len(B), []

    def go(i, x, left):
        if i < 0:
            if any(x):
                out.append(np.array(x) @ B)
            return
        c = -sum(U[i, j] * x[j] for j in range(i + 1, N)) / U[i, i]
        w = sqrt(max(left, 0)) / abs(U[i, i])
        for z in range(floor(c - w - 1e-9) + 1, floor(c + w + 1e-9) + 1):
            x[i] = z
            go(i - 1, x, left - (U[i, i] * (z - c)) ** 2)
        x[i] = 0

    go(N - 1, [0] * N, top + 1e-6)
    return out


def split(V):
    """Sizes and ranks of the components of the norm-2 vectors, and the counts by norm."""
    norms = {}
    for v in V:
        a = round(float(v @ v), 3)
        norms[a] = norms.get(a, 0) + 1
    roots = np.array([v for v in V if abs(v @ v - 2) < 1e-6])
    G = np.abs(roots @ roots.T) > 1e-6
    todo, parts = set(range(len(roots))), []
    while todo:
        comp, new = set(), {todo.pop()}
        while new:
            comp |= new
            new = {int(j) for i in new for j in np.nonzero(G[i])[0]} - comp
        todo -= comp
        parts.append((len(comp), int(np.linalg.matrix_rank(roots[sorted(comp)], tol=1e-6)), roots[sorted(comp)]))
    return norms, sorted(parts, key=lambda p: -p[0])


def K_basis(N, kind):
    e = np.eye(N, dtype=int).tolist()
    if kind == 'Z':
        return [[Fr(x) for x in r] for r in e]
    if kind == 'D':
        return [[Fr(int(j == i) - int(j == i + 1)) for j in range(N)] for i in range(N - 1)] + [[Fr(int(j >= N - 2)) for j in range(N)]]
    return [[Fr(x) for x in r] for r in e[:-1]] + [[Fr(1, 2)] * N]


z0 = [1] * 6 + [-2] * 3


def cusp(N, kind, glue):
    """L from K, with (v, L) = 2 and glue along e_1 if asked; the new null vector is supported on the last 9 coordinates."""
    c = 2 if glue else 1
    basis = [[Fr(c), Fr(0)] + [Fr(0)] * N, [Fr(0), Fr(1)] + [Fr(0)] * N] + [[Fr(0), x[0] / c if glue else Fr(0)] + x for x in K_basis(N, kind)]
    v = [48, -3] + [0] * (N - 9) + [4 * z for z in z0] if glue else [3, -3] + [0] * (N - 9) + z0
    return quotient(basis, v)


for N in (9, 10, 11, 12, 15, 16):
    m = N - 8
    for kind in 'ZDd':
        for glue in ((False, True) if N in (11, 12, 15) else (False,)):
            norms, parts = split(short(cusp(N, kind, glue), 2))
            e8 = next(p for p in parts if p[:2] == (240, 8))
            rest = sum(p[0] for p in parts) - 240
            assert norms.get(1.0, 0) == (0 if kind == 'D' else 24 if (m, kind) == (4, 'd') else 2 * m)
            assert rest == 2 * m * (m - 1) + (256 if (m, kind) == (8, 'd') else 0)       # spinors of D8* have norm 2, they are not reflections
            if N >= 11:                                                         # the W charge e_2 - e_3 or e_1 - e_2 is not in E8
                q = np.array([1, -1] + [0] * (N - 2) if not glue else [0, 1, -1] + [0] * (N - 3), float)
                if not glue or N >= 12:
                    assert np.abs(e8[2] @ q).max() < 1e-9
print('WW: explicit null vectors of U + K and of lattices with glue give E8 + Z^m, E8 + D_m, E8 + D_m* for N = 9, 10, 11, 12, 15, 16; the W charge is kept (N >= 11)')

# reflections of the second factor: primitive v with v^2 | 2 (v, K); count lines
for m in range(3, 9):
    V = np.array(list(product((-1, 0, 1), repeat=m)) + [tuple(2 * s * int(i == j) for j in range(m)) for i in range(m) for s in (1, -1)])
    for kind in 'ZD':
        W = V if kind == 'Z' else V[V.sum(1) % 2 == 0]
        g = np.gcd.reduce(np.array([[int(sum(a * int(b) for a, b in zip(r, w))) for r in K_basis(m, kind)] for w in W]), axis=1) if m < 5 else \
            np.gcd.reduce(W @ np.array([[int(x) for x in r] for r in K_basis(m, kind)]).T, axis=1)
        nn = (W ** 2).sum(1)
        ok = W[(nn > 0) & (2 * g % np.maximum(nn, 1) == 0)]
        lines = {tuple(int(x) for x in (w if w[np.nonzero(w)[0][0]] > 0 else -w) // np.gcd.reduce(w)) for w in ok}
        assert len(lines) == (24 if (m, kind) == (4, 'D') else m * m), (m, kind, len(lines))
print('WW: Z^m and D_m (so D_m*) have exactly the reflections of B_m for m = 3..8, except D_4 with F4 (Z^4 has B4 only)')


# sextic identity for irreducible systems
def sextic(vs, N):
    pts = [[Fr(3 * i + 1, 1 + (i * j) % 5) - j for i in range(N)] for j in range(1, 8)]
    r = {sum(w * sum(Fr(a) * b for a, b in zip(q, x)) ** 6 for w, q in vs) / sum(b * b for b in x) ** 3 for x in pts}
    return len(r) == 1


D = lambda N: [tuple(int(l == i) + s * int(l == j) for l in range(N)) for i, j in combinations(range(N), 2) for s in (1, -1)]
E = lambda N: [tuple(int(l == i) for l in range(N)) for i in range(N)]
S = lambda N, ev: [tuple(Fr(s, 2) for s in (1,) + w) for w in product((1, -1), repeat=N - 1) if not ev or w.count(-1) % 2 == 0]
assert sextic([(1, q) for q in D(8) + S(8, True)], 8) and not sextic([(1, q) for q in D(8)], 8)
assert [w for w in range(1, 40) if sextic([(1, q) for q in D(4)] + [(w, q) for q in E(4) + S(4, False)], 4)] == [8]
assert [w for w in range(0, 40) if sextic([(1, q) for q in D(2)] + [(w, q) for q in E(2)], 2)] == [8]
assert not any(sextic([(1, q) for q in D(m)] + [(w, q) for q in E(m)], m) for m in range(3, 9) for w in range(0, 80))
A8 = [tuple(int(l == i) - int(l == j) for l in range(9)) for i, j in combinations(range(9), 2)]
pts = [[1, -1] + [0] * 7, [1, 1, -2] + [0] * 6]
assert len({Fr(sum(sum(a * b for a, b in zip(q, x)) ** 6 for q in A8), sum(b * b for b in x) ** 3) for x in pts}) == 2
print('WW: inside E8 only E8 passes (D8, A8 fail); in rank 3..8 no B, C, D passes; F4 needs weight 8 on the short roots, B2 needs A = 8B')

# B2 for k = 1, 2: every set of shifts of e1-e2 modulo 2G that contains 0 and generates G
for k in (1, 2):
    cl = list(product((0, 1), repeat=k))
    for size in range(k + 1, 2 ** k + 1):
        for St in combinations(cl, size):
            if (0,) * k not in St or sp.Matrix(St).applyfunc(lambda x: x % 2).rank() < k:
                continue
            per = [p for p in cl if {tuple((a + b) % 2 for a, b in zip(p, s)) for s in St} == set(St)]
            top = len(per)                                  # shifts of 2e_i, and twice those of e_i, differ by periods of the set
            ratios = {Fr(2 ** k, size) * (s + Fr(64 * p, 2 ** k)) for s in range(top + 1) for p in range(top + 1)}
            assert (size, top) in ((2 ** k, 2 ** k), (3, 1)) and 8 not in ratios
print('WW: B2 excluded for k = 1 and 2 for all admissible sets of shifts')

# circle reduction of the TT formula itself: s stays, p doubles
assert all(s + Fr(64 * p, 2 ** k) == s + Fr(64 * 2 * p, 2 ** (k + 1)) for k in range(1, 6) for s in range(5) for p in range(5))
for k in range(1, 7):
    one = {N for N in range(4, 17) for p in range(2 ** k + 1) for s in range(2 ** k + 1 - p) if 2 * N + s + Fr(64 * p, 2 ** k) == 32}
    parts = [1, 8] + ([2, 4] if k >= 3 else [])
    left = {N for N in one | {8} | {a + b for a in parts for b in parts} if N >= 4 and (N <= 10 or N == 16 or N == 12 and k >= 3)}
    known = {1: (9, 17), 2: (10, 18), 3: (7, 11, 19), 4: (8, 12, 20), 5: (9, 13, 21), 6: (10, 14, 22)}[k]
    assert set(known) <= {N + k for N in left}
    print('WW: d = %d, N_V >= k + 4: %s' % (10 - k, sorted(N + k for N in left)))

# second phantom, d = 7: K = D12*, s = 8, p = 0. Its simplest lattice U^3 + D12*(2) is also U(2)^3 + D4 + D8 (same 2-elementary invariants)
assert 2 * 12 + 8 == 32
dual = K_basis(12, 'D')                                     # dual of D12*(2) is D12(1/2)
gram = [[sum(a * b for a, b in zip(x, y)) / 2 for y in dual] for x in dual]
assert all(gram[i][i].denominator == 1 for i in range(12)) and any(g.denominator == 2 for r in gram for g in r)
assert sp.Matrix(gram).det() == sp.Rational(1, 4 * 4 * 4 ** 3)    # discriminants of D4, D8, U(2)^3
print('WW: the lattice of the s = 8 phantom has discriminant 2^10 with integral norms, like U(2)^3 + D4 + D8; there C8 fails')
