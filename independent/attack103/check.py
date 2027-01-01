"""Independent exact checks of the heterotic lemma: python -B -X utf8 check.py (seconds)."""
import random
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product

import sympy as sp

random.seed(103)
D = 10


def dot(a, b):
    """Split metric: coordinate i is paired with i + 5, so null momenta are rational."""
    return sum(a[i] * b[(i + 5) % D] for i in range(D))


def lin(*terms):
    return [sum(c * v[i] for c, v in terms) for i in range(D)]


# ---------------------------------------------------------------- A. three-point couplings from the action
n1, n2 = ([Q(i == j) for i in range(D)] for j in (0, 1))
MOM = [n1, n2, lin((-1, n1), (-1, n2))]


def pol(leg):
    """Random polarisation transverse to all three momenta (all products k_i.k_j vanish)."""
    e = [Q(random.randint(-4, 4)) for _ in range(D)]
    if leg == 0:
        e[5] = Q(0)
    elif leg == 1:
        e[6] = Q(0)
    else:
        e[6] = -e[5]
    return e


def ym(e, k):
    return sum(dot(e[i], e[j]) * dot(lin((1, k[i]), (-1, k[j])), e[l]) for i, j, l in ((0, 1, 2), (1, 2, 0), (2, 0, 1)))


def f3(e, k):
    """tr F1 F2 F3 with F = k e - e k."""
    tot = Q(0)
    for signs in product((0, 1), repeat=3):
        row = [(k[i], e[i]) if not s else (e[i], k[i]) for i, s in enumerate(signs)]
        tot += (-1)**sum(signs) * dot(row[0][1], row[1][0]) * dot(row[1][1], row[2][0]) * dot(row[2][1], row[0][0])
    return tot


ETA = [[Q((j - i) % D == 5) for j in range(D)] for i in range(D)]
up = [(i + 5) % D for i in range(D)]


def H0(B, k):
    """(dB)_mnr with the derivative replaced by k; lower indices."""
    kl = [k[up[i]] for i in range(D)]
    return {(m, n, r): kl[m] * B[n][r] + kl[n] * B[r][m] + kl[r] * B[m][n] for m, n, r in product(range(D), repeat=3)}


def tensor(eL, eR, sign):
    a, b = ([e[up[i]] for i in range(D)] for e in (eL, eR))
    return [[(a[i] * b[j] + sign * a[j] * b[i]) / 2 for j in range(D)] for i in range(D)]


def contract(X, Y):
    return sum(v * Y[up[m], up[n], up[r]] for (m, n, r), v in X.items() if v)


def cs_abelian(a1, k1, a2, k2):
    """a1 ^ d a2 + a2 ^ d a1, components, derivative -> k."""
    out = {}
    v = [[x[up[i]] for i in range(D)] for x in (a1, k1, a2, k2)]
    F = lambda a, k: [[k[i] * a[j] - k[j] * a[i] for j in range(D)] for i in range(D)]
    F1, F2 = F(v[0], v[1]), F(v[2], v[3])
    for m, n, r in product(range(D), repeat=3):
        out[m, n, r] = sum(v[0][x] * F2[y][z] + v[2][x] * F1[y][z] for x, y, z in ((m, n, r), (n, r, m), (r, m, n)))
    return out


def spin(h, k):
    """Linear spin connection omega[m][a][b], lower indices, derivative -> k."""
    kl = [k[up[i]] for i in range(D)]
    return [[[(kl[b] * h[a][m] - kl[a] * h[b][m]) / 2 for b in range(D)] for a in range(D)] for m in range(D)]


def cs_lorentz(h1, k1, h2, k2):
    """tr(w1 d w2 + w2 d w1), tr over real antisymmetric matrices w^a_b."""
    w1, w2 = spin(h1, k1), spin(h2, k2)
    l1, l2 = ([k[up[i]] for i in range(D)] for k in (k1, k2))
    tr = lambda x, y: sum(x[a][b] * y[up[b]][up[a]] for a in range(D) for b in range(D) if x[a][b])
    G = [[tr(w1[m], w2[n]) for n in range(D)] for m in range(D)]
    out = {}
    for m, n, r in product(range(D), repeat=3):
        out[m, n, r] = sum(l2[y] * G[x][z] - l2[z] * G[x][y] + l1[y] * G[z][x] - l1[z] * G[y][x]
                           for x, y, z in ((m, n, r), (n, r, m), (r, m, n)))
    return out


def double_copy(left, L, R, signs):
    """left(L) x ym(R), each leg projected on symmetric (+1) or antisymmetric (-1) tensors."""
    tot = Q(0)
    for flips in product((0, 1), repeat=3):
        c = 1
        for f, s in zip(flips, signs):
            c *= s if f else 1
        l = [R[i] if f else L[i] for i, f in enumerate(flips)]
        r = [L[i] if f else R[i] for i, f in enumerate(flips)]
        tot += c * left(l, MOM) * ym(r, MOM)
    return tot / 8


def traceless_pair(leg):
    while True:
        a, b = pol(leg), pol(leg)
        if dot(a, a) != 0:
            return a, lin((1, b), (-dot(a, b) / dot(a, a), a))


# Action (1/2k^2)(R - H^2/12) - F^2/4g^2, H = dB - c A^a dA^a + l tr(w dw); fields h, B = 2 kappa e, A = g e.
# The factor 8 kappa^3/kappa^2 = 8 kappa is common; each derivative is i k.
norm, zl, cc = set(), set(), set()
for _ in range(3):
    pairs = [traceless_pair(i) for i in range(3)]
    L, R = [p[0] for p in pairs], [p[1] for p in pairs]
    # h B B from -H^2/12, trace part zero; i^2 = -1
    h, B2, B3 = tensor(L[0], R[0], 1), tensor(L[1], R[1], -1), tensor(L[2], R[2], -1)
    X2, X3 = H0(B2, MOM[1]), H0(B3, MOM[2])
    hBB = -Q(8, 24) * 3 * 2 * sum(h[up[m]][up[a]] * X2[m, n, r] * X3[a, up[n], up[r]]
                                  for m in range(D) for a in range(D) if h[up[m]][up[a]]
                                  for n in range(D) for r in range(D) if X2[m, n, r])
    N = hBB / double_copy(ym, L, R, (1, -1, -1))
    norm.add(N)
    # B h h from the Lorentz Chern-Simons term with l = 1; i^4 = 1
    B, h2, h3 = tensor(L[0], R[0], -1), tensor(L[1], R[1], 1), tensor(L[2], R[2], 1)
    Bhh = -Q(8, 24) * 2 * contract(H0(B, MOM[0]), cs_lorentz(h2, MOM[1], h3, MOM[2]))
    zl.add(Bhh / (N * double_copy(f3, L, R, (-1, 1, 1))))
    # B A A from the gauge Chern-Simons term with c = kappa^2/g^2: factor 2 kappa g^2 c/kappa^2 = 2 kappa
    BAA = -(-Q(2, 24)) * 2 * -1 * contract(H0(B, MOM[0]), cs_abelian(R[1], MOM[1], R[2], MOM[2]))
    q = lin((1, MOM[1]), (-1, MOM[2]))
    copy = (dot(q, L[0]) * ym(R, MOM) - dot(q, R[0]) * ym([L[0], R[1], R[2]], MOM)) / 2
    cc.add(BAA / (N * copy))
assert len(norm) == len(zl) == len(cc) == 1
z_over_l, c_sign = zl.pop(), cc.pop()
print(f'A. H = dB - c A^a dA^a + l tr(w dw): left factor YM + z tr F^3, z = {z_over_l} l; c = {c_sign} kappa^2/g^2')
assert z_over_l == 2 and c_sign == -1

# ---------------------------------------------------------------- B. the universal number, field theory only
s, t, z, K, g = sp.symbols('s t z K gamma')
u = -s - t
# leg 3 off shell, legs 1 and 2 polarised along an extra direction y
k = [n1, [Q(3), Q(2), Q(0), Q(0), Q(0), Q(5), Q(0), Q(0), Q(0), Q(0)]]
k[1][6] = -k[1][0] * k[1][5] / k[1][1]
assert dot(k[1], k[1]) == 0 and dot(k[0], k[1]) != 0
k3, e3 = lin((-1, k[0]), (-1, k[1])), [Q(random.randint(-4, 4)) for _ in range(D)]


def tr3y():
    """tr F1 F2 F3 with e1 = e2 = y: dot products by hand rule y.y = 1, y.k = y.e3 = 0."""
    vec = {'k1': (k[0], 0), 'k2': (k[1], 0), 'k3': (k3, 0), 'e3': (e3, 0), 'y': ([Q(0)] * D, 1)}
    d = lambda a, b: dot(vec[a][0], vec[b][0]) + vec[a][1] * vec[b][1]
    F = [('k1', 'y'), ('k2', 'y'), ('k3', 'e3')]
    tot = Q(0)
    for sg in product((0, 1), repeat=3):
        r = [f[::-1] if x else f for f, x in zip(F, sg)]
        tot += (-1)**sum(sg) * d(r[0][1], r[1][0]) * d(r[1][1], r[2][0]) * d(r[2][1], r[0][0])
    return tot


w = tr3y() / (dot(k[0], k[1]) * dot(lin((1, k[0]), (-1, k[1])), e3))
a = -sp.Rational(w.numerator, w.denominator) * z / 2  # vertex (k1 - k2).e (1 + a s), s = -2 k1.k2
A = ((t - u) / s * (1 + a * s)**2 + (s - u) / t * (1 + a * t)**2)  # only gluon exchange: one real scalar
A0, A1 = A.subs(z, 0), sp.diff(A, z).subs(z, 0)
# M = t8F_R^4 * A_L(1234)/u up to one common factor; M0 = K sum 1/(-s_i), M1 = 3 gamma
ratio = sp.simplify(A1 * z / A0)
sol = sp.solve(sp.Eq(ratio * K * (-1/s - 1/t - 1/u), 3 * g), g)[0]
sol = sp.simplify(sol)
print('B. four y vectors: gamma =', sol, ' so gamma = l K')
assert sp.simplify(sol - z * K / 2) == 0

# A1 is proportional to u alone, so A1/u has no poles
assert sp.simplify(sp.diff(A1 / u, s)) == 0 == sp.simplify(sp.diff(A1 / u, t))

# heterotic string: same number from the closed form
al = sp.Symbol('alpha', positive=True)
G = sp.gamma(1 - al*s/4) * sp.gamma(1 - al*t/4) * sp.gamma(1 - al*u/4) / (
    sp.gamma(1 + al*s/4) * sp.gamma(1 + al*t/4) * sp.gamma(1 + al*u/4))
assert sp.simplify(sp.limit((K * G / (-t * (1 + al*t/4)) + K/t).subs(s, sp.Rational(1, 3) * t), t, 0) - al*K/4) == 0
# heterotic three-graviton vertex (textbook): eta k_ij + (alpha'/8) k23 k31 k12 on the left; k_ij.e = 2 k.e
print('   string: gamma = alpha K/4 (limit computed); textbook cubic vertex z = alpha/2, l = alpha/4 (not computed): same ratio')

# ---------------------------------------------------------------- C. homogeneous solutions, radius power p


def tensors(N, power, sign=1):
    T = {i: sp.Symbol('T' + ''.join(map(str, i))) for i in combinations_with_replacement(range(N), 4)}
    get = lambda i: T[tuple(sorted(i))]

    def grad(e, i):
        if e == 0:
            return power * get(i)
        out = 0
        for pos, x in enumerate(i):
            if x == 0:
                out += sign * get(i[:pos] + (e,) + i[pos+1:])
            elif x == e:
                out -= sign * get(i[:pos] + (0,) + i[pos+1:])
        return out
    eqs = {sp.expand(grad(e, (f,) + b) - grad(f, (e,) + b))
           for e, f in combinations(range(N), 2) for b in combinations_with_replacement(range(N), 3)} - {0}
    return sp.linear_eq_to_matrix(sorted(eqs, key=str), list(T.values()))[0], list(T)


for N in (2, 3):
    for sign in (1, -1):
        M, idx = tensors(N, 0, sign)
        ns = M.nullspace()
        delta = sp.Matrix([sum((i[0] == i[x]) * (i[y] == i[q]) for x, y, q in ((1, 2, 3), (2, 1, 3), (3, 1, 2))) for i in idx])
        assert len(ns) == 1 and sp.Matrix.hstack(ns[0], delta).rank() == 1
print('C. T = c delta delta for N = 2, 3, both signs of the connection.')
for q in range(-3, 4):
    M, idx = tensors(3, q)
    sols = M.nullspace()
    v = sols[0]
    ratio = v[idx.index((1, 1, 1, 1))] / v[idx.index((0, 0, 0, 0))] if len(sols) == 1 else 'not fixed'
    single = v[idx.index((1, 1, 1, 1))] - 3 * v[idx.index((1, 1, 2, 2))] if len(sols) == 1 else 'free'
    print(f'   T ~ radius^{q}, N = 3: {len(sols)} solution(s), T_1111/T_yyyy = {ratio}, trF^4 part = {single}')

# ---------------------------------------------------------------- D. the pole that the anomaly forces
b, x = sp.symbols('beta x', positive=True)
v = sp.Symbol('v')
gs = lambda y: sp.gamma(1 - b * y) / sp.gamma(1 + b * y)
assert sp.simplify(gs(x) * gs(-x)) == 1
assert sp.limit(gs(v).subs(b, 1), v, -1) == 0 and sp.limit(1 / gs(v).subs(b, 1), v, 1) == 0
assert sp.residue(-K / (v * (1 + v)), v, -1) == K  # G = 1: the spacelike pole survives
print('D. beta != 0 with G = 1 leaves a pole at t = -1/beta; g(x)g(-x) = 1 turns its zero into a pole at +1/beta')

# ---------------------------------------------------------------- E. normalisation at t -> 0; pole strengths put in by hand, only the colour factor is computed
# gluon exchange 2 g^2 (q.q') s/(-t), graviton exchange kappa^2 s^2/(-t); colour of [G/(st)](..) at t -> 0 is
# Tr([1,4][2,3]) = q.q' for roots in the normalisation of the trace. SU(4) in so(8): Tr_fund = 1 gives root^2 = 2.
E = lambda i, j: sp.Matrix(4, 4, lambda m, n: int(m == i and n == j))
c4 = E(0, 1) * E(1, 0) - E(1, 0) * E(0, 1)
col = (c4 * c4).trace()
assert col == 2
# with root^2 = 1 (tr T^2 = 1 in the SO vector) q.q' = 1, so g^2_pole = 2 g^2 * 1/2 = g^2 and K = kappa^2
gg, kap = sp.symbols('g kappa', positive=True)
C8 = sp.Symbol('C8', positive=True)  # t8F^4 -> C8 s^2 forward, common to both
gpole = 2 * gg**2 * 1 / (C8 * col)
print('E. K/g_pole^2 =', sp.simplify(kap**2 / C8 / gpole), 'with root^2 = 1; root^2 = 2 would give kappa^2/(2 g^2)')

# ---------------------------------------------------------------- F. variance and its limit
w1, k1, k2 = sp.symbols('w k1 k2')
assert sp.factor(w1*k1**2 + (1-w1)*k2**2 - (w1*k1 + (1-w1)*k2)**2 - w1*(1-w1)*(k1-k2)**2) == 0
print('F. gamma - K^2 = w(1-w)(K1-K2)^2 for pure mixtures')
