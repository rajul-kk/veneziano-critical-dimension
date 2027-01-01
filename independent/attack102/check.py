"""Independent checks for the attack on Theorem Omega, no string integral used: python -B -X utf8 check.py"""
from fractions import Fraction as Fr
from itertools import combinations, combinations_with_replacement as cwr, product
import sympy as sp

s, w = sp.symbols('s w')


# 1. The averaged F^4 equation for one circle, solved directly.
# Moduli space at fixed 9D dilaton: H^(n+1), ds^2 = (drho^2 + dy^2)/rho^2, rho ~ radius; index 0 = rho; F = rho^s T, T constant.
# D = nabla/2. On averages d/dy drops out, except for the kinks of the W loops, which give the source.
def nabla(T, rank, n):
    G = {}
    for b in range(n + 1):
        for I in product(range(n + 1), repeat=rank):
            if b == 0:
                G[(b,) + I] = s * T[I]
                continue
            v = 0
            for p, i in enumerate(I):
                if i == b:
                    v -= T[I[:p] + (0,) + I[p + 1:]]
                elif i == 0:
                    v += T[I[:p] + (b,) + I[p + 1:]]
            G[(b,) + I] = v
    return G


def system(n):
    d = lambda i, j: int(i == j)
    X = {I: sp.Symbol('T' + ''.join(map(str, I))) for I in cwr(range(n + 1), 4)}
    T = {I: X[tuple(sorted(I))] for I in product(range(n + 1), repeat=4)}
    G = nabla(T, 4, n)
    H = nabla(G, 5, n)
    first, second = [], {}
    for e, *I in product(range(n + 1), repeat=5):
        first.append(G[(e, *I)] - G[(I[0], e, *I[1:])])
    for e, f in cwr(range(n + 1), 2):
        for I in cwr(range(n + 1), 4):
            lhs = (H[(e, f) + I] + H[(f, e) + I]) / sp.Integer(8)
            beta = sum(d(x, I[p]) * T[(y,) + I[:p] + I[p + 1:]] for x, y in ((e, f), (f, e)) for p in range(4)) / sp.Integer(8)
            gamma = sum(d(I[p], I[q]) * T[tuple(I[r] for r in range(4) if r not in (p, q)) + (e, f)] for p, q in combinations(range(4), 2)) / sp.Integer(6)
            second[(e, f) + I] = lhs - (sp.Rational(1, 4) * d(e, f) * T[I] + 3 * beta + 3 * gamma)
    return X, first, second


for n in (1, 2, 3):
    X, first, second = system(n)
    unknowns = list(X.values())
    eqs = [sp.expand(q) for q in first + list(second.values()) if q != 0]
    M = sp.Matrix([[sp.diff(q, u) for u in unknowns] for q in {q for q in eqs if q != 0}])
    powers = [v for v in sp.Rational(1, 2) * sp.Matrix(range(-20, 21) if n < 3 else range(-14, 9)) if M.subs(s, v).rank() < len(unknowns)]
    print('n = %d: homogeneous powers of rho among the half-integers tried (-10..10, for n = 3 -7..4):' % n, powers)
    for v in powers:
        ker = M.subs(s, v).nullspace()
        x = sp.symbols('x1:%d' % (n + 1))
        for k in ker:
            val = dict(zip(unknowns, k))
            A = sum(val[X[tuple(sorted(I))]] * sp.prod([x[i - 1] for i in I]) for I in product(range(1, n + 1), repeat=4))
            print('   rho^%s, part with four gauge indices:' % v, sp.factor(A))
            if n > 1:
                assert sp.rem(sp.expand(A), sp.expand(sum(z * z for z in x) ** 2), x[0]) == 0

# Source: F contains -K sum_Q |q.y - m|/rho q^4, so the regular part of (1/4) rho^2 d_e d_f F averages to +(K/2) rho sum_q q^6.
# n = 1 (roots +-q, x^2 F = c sum (q x)^6) fixes c, which does not depend on n since the equation has no trace over n.
X, first, second = system(1)
c = sp.Symbol('c')
qs = sp.symbols('q')
src = lambda I: 2 * qs ** 6 / 2 if 0 not in I else 0
val = {X[I]: (2 * c * qs ** 6 if 0 not in I else 0) for I in X}
res = [sp.expand((e.subs(s, 1).subs(val) if e != 0 else 0) + src(I)) for I, e in second.items()]
sol = sp.solve([r for r in res if r != 0], c, dict=True)
assert sol == [{c: sp.Rational(1, 15)}] and all(sp.expand(sp.sympify(e).subs(s, 1).subs(val)) == 0 for e in first)
print('averaged equation: x^2 F = (K rho/15) sum over all roots (q.x)^6')
# the same constant with n = 2 and a generic source x^2 P(x)
X, first, second = system(2)
x1, x2 = sp.symbols('x1 x2')
P = 3 * x1 ** 4 - 7 * x1 ** 3 * x2 + 5 * x1 ** 2 * x2 ** 2 + 2 * x2 ** 4


def polar(poly, I):
    return sp.diff(poly, *[(x1, x2)[i - 1] for i in I]) / sp.factorial(len(I))


val = {X[I]: (polar(P, I) / 15 if 0 not in I else 0) for I in X}
assert all(sp.expand(sp.sympify(e).subs(s, 1).subs(val) + (polar(sp.expand((x1 ** 2 + x2 ** 2) * P), I) / 2 if 0 not in I else 0)) == 0 for I, e in second.items())

# 2. The group from one circle and one cusp: every ten-dimensional root has all momenta, so equal weights.

def roots(kind, N):
    R = []
    for i, j in combinations(range(N), 2):
        R.append((i, 1, j, -1))
        if kind != 'A':
            R.append((i, 1, j, 1))
    one = {'B': [1], 'C': [2]}.get(kind, [])
    return R, one


def divisible(kind, N):
    """x^2 divides the sum of sixth powers? Tested at null points in exact Gaussian integers."""
    R, one = roots(kind, N)
    if kind == 'A':  # trace zero and null
        pts = [[1, sp.exp(2 * sp.pi * sp.I / 3).expand(complex=True), sp.exp(-2 * sp.pi * sp.I / 3).expand(complex=True)] + [0] * (N - 3)] 
    else:
        pts = [[3, 4, 5 * sp.I] + [0] * (N - 3), [1, sp.I] + [0] * (N - 2)]
    for p in pts:
        t = sum((a * p[i] + b * p[j]) ** 6 for i, a, j, b in R) + sum((k * v) ** 6 for k in one for v in p)
        if sp.simplify(sp.expand(t)) != 0:
            return False
    return True


good = [(k, N) for k in 'ABCD' for N in range(3, 21) if divisible(k, N)]
print('classical algebras su(3..20) and rank 3..20 that pass at the large-radius cusp (A labelled by n of su(n)):', good)
assert good == [('D', 16)]

# 3. Normalisations. All roots (both signs) of D16 give 60 p2 p4; the 30 of MEET.md counts one sign.
y = [Fr(v) for v in (1, 2, 3, -1)] + [Fr(0)] * 12
allroots = sum((a * y[i] + b * y[j]) ** 6 for i, j in combinations(range(16), 2) for a in (1, -1) for b in (1, -1))
p = lambda k: sum(v ** k for v in y)
assert allroots == 60 * p(2) * p(4)
# Loop: L9 = (1/2) sum_Q int dt/t (4 pi t)^(-9/2) t^4 e^(-t m^2) tau(Q.y), m = |q.y - n| / rho * sqrt(2/a), so K = sqrt(pi) (4 pi)^(-9/2) sqrt(2/a).
a, g, kap, al, pi = sp.symbols('a g kappa alpha', positive=True) + (sp.pi,)
K = -sp.gamma(sp.Rational(-1, 2)) / 2 * (4 * pi) ** sp.Rational(-9, 2) * sp.sqrt(2 / a)
C10 = sp.simplify(sp.Rational(60, 15) * K / (2 * pi * sp.sqrt(a / 2)))  # rho = R sqrt(2/a), L9 = 2 pi R L10
assert sp.simplify(C10 - 1 / (128 * pi ** 5 * a)) == 0
print('ten-dimensional coefficient of sum tau(y_i), without a lattice integral:', C10)
# BPS unit from supergravity: e^(-2 phi)(R/2k^2 - F^2/4) on a circle, 9D dilaton fixed: metric (d ln R)^2/k^2 + dA^2/R^2,
# so theta = k A/R on a unit hyperbolic space; W mass g A/R = g theta/k; BPS: m = sqrt(2/a) sqrt(2) theta.
aa = sp.solve(sp.Eq(g / kap, 2 / sp.sqrt(a)), a)[0]
assert sp.simplify(1 / aa - g ** 2 / (4 * kap ** 2)) == 0
C = sp.simplify(C10.subs(a, aa) * (g / sp.sqrt(2)) ** 4)
print('coefficient of sum tau(f_i):', C)

# 4. The same number from ten-dimensional anomaly cancellation and supersymmetry (Green-Schwarz; Tseytlin 1995).
# Tr_adj F^6 = 15 tr F^2 tr F^4, I = Tr_adj F^6/(1440 (2 pi)^5); H = dB - (k^2/g^2) omega; superinvariant X [tr tau(F)/8 + B tr F^4/4!].
XX = sp.solve(sp.Eq(w * kap ** 2 / g ** 2 / 24, sp.Rational(15, 1440) / (2 * pi) ** 5), w)[0]
GS = XX / 8 * 2 * (g / sp.sqrt(2)) ** 4
assert sp.simplify(GS - C) == 0
print('Green-Schwarz plus supersymmetry gives the same coefficient')

# 5. Disk: expand the determinant for the relative factor, fix the total by F^2/(4 g^2); any orientifold factor cancels.
f1, f2, e = sp.symbols('f1 f2 e')
dbi = sp.series(sp.sqrt((1 + e ** 2 * f1 ** 2) * (1 + e ** 2 * f2 ** 2)), e, 0, 6).removeO()  # Euclidean, two planes
assert sp.expand(dbi.coeff(e, 4) + (f1 ** 4 + f2 ** 4 - 2 * f1 ** 2 * f2 ** 2) / 8) == 0
disk = 2 * (g / sp.sqrt(2)) ** 4 * (2 * pi * al) ** 2 / (8 * g ** 2)
num = sp.solve(sp.Eq(disk, C), kap ** 2)
print('kappa^2 alpha^2/g^4 =', sp.simplify(num[0] * al ** 2 / g ** 4), ', textbook g^2 = 2 (2 pi)^(7/2) alpha kappa gives', sp.simplify(1 / (4 * (2 * pi) ** 7)))
assert sp.simplify(num[0] * al ** 2 / g ** 4 - 1 / (4 * (2 * pi) ** 7)) == 0
