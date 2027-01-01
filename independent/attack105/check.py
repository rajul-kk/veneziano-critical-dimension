"""Own checks for the attack on Theorem Lambda: python -B -X utf8 check.py (seconds)."""
from itertools import combinations, permutations

import sympy as sp

x1, x2, x3 = X = sp.symbols('x1 x2 x3')
x4 = -x1 - x2 - x3
s, t, b, K, e = sp.symbols('s t beta K epsilon')

# ---------------------------------------------------------------- A. the six-gluon equation and Theorem Lambda


def eq_dd(D):
    """Left side of eq. 3.10 of 2612.39162, colour tr(12)tr(34)tr(56), with the prefactor 1/(x2 x3)."""
    return (D(x2 + x3, x1) * (x2 * D(x3, x2) - x3 * D(x2, x3)) + (x1 + x3) * D(x2, x1 + x3) * D(x3, x1)
            + (x3 + x4) * D(x3, x1 + x2) * D(x2, x1)) / (x2 * x3)


def eq_ds(D, S):
    """Eq. 3.11, colour tr(13)tr(2456), with the prefactor 1/(x1 x3 x4)."""
    return ((x1 + x3) * D(x4, x2) * S(x1, x3) - x1 * D(x4, x1) * S(x3, x1 + x4)
            - x3 * D(x4, x3) * S(x1, x3 + x4)) / (x1 * x3 * x4)


m = sp.Symbol('m', positive=True)       # one level at m^2 = m
g1 = lambda x: (m + x) / (m - x)
S1 = lambda a, c: g1(a) * g1(c) * g1(-a - c)
for bb in (0, 1 / m, b):                # b generic: the equation alone allows every beta
    D1 = lambda a, c: S1(a, c) / (1 + bb * a)
    assert sp.simplify(eq_dd(D1)) == 0 and sp.simplify(eq_ds(D1, S1)) == 0
D1 = lambda a, c: S1(a, c) / (1 + b * a)
at = sp.cancel(sp.together(D1(s, t) * (1 + b * s))).subs(s, -1 / b)
assert sp.solve(sp.Eq(sp.numer(sp.together(at)), 0), b) and sp.simplify(at.subs(b, 1 / m)) == 0
print('A1 equations 3.10, 3.11 hold for every beta; the pole at -1/beta is cancelled only by g(-1/beta) = 0')

# Meromorphy: d_t G(s, 0) = F'(0) - F'(s) and d_s log G = F'(s) - F'(s + t), F odd.
a3, a5 = sp.symbols('a3 a5')
F = lambda z: a3 * z**3 + a5 * z**5
G = sp.exp(F(s) + F(t) + F(-s - t))
assert sp.expand(sp.diff(G, t).subs(t, 0) + sp.diff(F(s), s)) == 0
assert sp.expand(sp.diff(sp.log(G), s).doit() - sp.diff(F(s), s) + sp.diff(F(s), s).subs(s, s + t)).simplify() == 0
print('A2 F\' from the forward limit and from d_s log G')

# Residue of the single trace at s = m: not zero, and its adjoint part (1/t - 1/u) is not zero.
R = sp.cancel(sp.limit(g1(s) * (m - s), s, m) * g1(t) * g1(-m - t))
u = -m - t
adj = sp.simplify(R * (1 / t - 1 / u))
assert R != 0 and adj != 0
# With the string's tower g(s) = Gamma(1-s)... the first residue is t(1+t) up to sign, so the adjoint part is 1 + 2t: spin 1.
VS1 = sp.expand(sp.simplify((t * (t + 1)) * (1 / t + 1 / (1 + t))))
assert VS1 == 1 + 2 * t
print('A3 the pole at g^2/kappa^2 has an adjoint part (spin 1 in the string)')

# The value: long root length^2 1 for tr T^2 = 1 in the vector, also for the spinor weights of e8.
assert sp.Rational(1, 2) * 2 == 1 and 8 * sp.Rational(1, 2)**2 * sp.Rational(1, 2) == 1

# No constant-weight term is gauge invariant: p_i ^ Phi = 0 for i = 1..5 and Phi in Lambda^4 of a 5-space gives Phi = 0.
phi = sp.symbols('f1:6')
quads = [tuple(k for k in range(5) if k != i) for i in range(5)]
wedge = [sum(f * sp.Matrix([[int(r == c) for c in range(5)] for r in (i, *q)]).det() for f, q in zip(phi, quads)) for i in range(5)]
assert sp.solve(wedge, phi) == {f: 0 for f in phi}
print('B0 no gauge-invariant eps p^4 e^6 with constant weight')

# ---------------------------------------------------------------- B. what a violation of the parity condition must look like
# Collinear point: p6 = p3, p5 = -p1 - p2 - p4 - 2 p3. All epsilon(p_a p_b p_c p_d) are multiples of epsilon(p1 p2 p3 p4).
P = {1: (1, 0, 0, 0), 2: (0, 1, 0, 0), 3: (0, 0, 1, 0), 4: (0, 0, 0, 1), 5: (-1, -1, -2, -1), 6: (0, 0, 1, 0)}
E = {q: sp.Matrix([P[i] for i in q]).det() for q in permutations(range(1, 7), 4)}
sij = {(2, 3): x1, (2, 6): x1, (3, 4): x2, (4, 6): x2, (5, 6): x3, (3, 5): x3, (1, 3): x4, (1, 6): x4, (3, 6): 0,
       (1, 2): x2 + x3, (4, 5): x1 + x4, (1, 4): x1 + x3, (2, 5): x2 + x4, (1, 5): x1 + x2, (2, 4): x3 + x4}
z = lambda i, j: 0 if i == j else sp.expand(sij[min(i, j), max(i, j)])
assert all(sp.expand(sum(z(i, j) for j in range(1, 7))) == 0 for i in range(1, 7))


def sign(p):
    return (-1)**sum(p[i] > p[j] for i, j in combinations(range(6), 2))


def stabiliser(traces):
    canon = lambda tr: min(tuple(w[i:] + w[:i]) for w in (list(tr), list(tr)[::-1]) for i in range(len(tr)))
    ref = sorted(map(canon, traces))
    out = []
    for p in permutations(range(1, 7)):
        if sorted(canon([p[i - 1] for i in tr]) for tr in traces) == ref:
            out.append(p)
    return out


COL = {'DD tr(12)tr(34)tr(56)': [(1, 2), (3, 4), (5, 6)], 'DS tr(13)tr(2456)': [(1, 3), (2, 4, 5, 6)]}


def span(traces, weight, extra):
    """Values at the collinear point of all Bose-symmetric sums of sgn eps(p_a p_b p_c p_d) weight(labels)."""
    st, vals = stabiliser(traces), []
    rng = range(1, 7)
    for lab in permutations(rng):
        if lab[0] > lab[1] or lab[1] > lab[2] or lab[2] > lab[3]:
            continue
        for ij in extra:
            tot = 0
            for h in st:
                l = [h[i - 1] for i in lab]
                if E[tuple(l[:4])]:
                    tot += sign(l) * E[tuple(l[:4])] * weight(l, [l[i] for i in ij])
            tot = sp.expand(tot)
            if tot != 0:
                vals.append(tot)
    return basis(vals)


def monos(d):
    return [x1**i * x2**j * x3**(d - i - j) for i in range(d + 1) for j in range(d + 1 - i)]


def vec(p, d):
    p = sp.Poly(p, *X)
    return [p.coeff_monomial(q) for q in monos(d)]


def basis(vals):
    if not vals:
        return []
    d = sp.Poly(vals[0], *X).total_degree()
    M = sp.Matrix(sorted({tuple(vec(v, d)) for v in vals}))
    return [sum(c * q for c, q in zip(r, monos(d))) for r in M.rref()[0].tolist() if any(r)]


for name, tr in COL.items():
    print('B1', name, '| eps p^4 e^6 with constant weight:', span(tr, lambda l, i: sp.Integer(1), [()]),
          '| gauge invariant with two more momenta, field strengths only:', span(tr, lambda l, i: z(l[4], l[5]), [()]))

# All gauge-invariant parity-odd six-gluon trees of the order p^6 e^6, with a B-field pole allowed. The part eps(Phi, e1..e6)
# has Phi in Lambda^4(p1..p5), fixed by p_i ^ Phi = phi_i vol, sum phi_i = 0. Terms eps(p^5 e^5)(e_i.q) shift phi_i by p_i.q.
# A pole from B exchange (residue w, zero for the restricted polarisations) shifts phi_e and phi_f by the same w.
def odd_degree1(traces):
    st = stabiliser(traces)
    pairs = [q for q in combinations(range(1, 7), 2)]
    ind = [q for q in pairs if 6 not in q and q != (4, 5)]      # nine independent invariants in ten dimensions
    red = {q: sp.Matrix([int(q == r) for r in ind]) for q in ind}
    red[4, 5] = -sum((red[q] for q in ind), sp.zeros(9, 1))
    for i in range(1, 6):
        red[i, 6] = -sum((red[min(i, k), max(i, k)] for k in range(1, 6) if k != i), sp.zeros(9, 1))
    unknown = [('q', i, k) for i in range(1, 7) for k in range(1, 7) if k != i]
    unknown += [('w', tr, q) for tr in traces if len(tr) == 2 for q in ind]

    def phis(un):
        kind, i, q = un
        return {i: (min(i, q), max(i, q))} if kind == 'q' else {i[0]: q, i[1]: q}

    M = sp.Matrix.hstack(*[sum((red[q] for q in phis(un).values()), sp.zeros(9, 1)) for un in unknown])

    def value(un):
        """Symmetrised coefficient at the collinear point; linear in the unknowns."""
        tot = 0
        for h in st:
            for i, q in phis(un).items():
                i, q = h[i - 1], tuple(h[k - 1] for k in q)
                if i < 6:
                    tot += (-1)**(i - 1) * E[tuple(k for k in range(1, 6) if k != i)] * z(*q)
        return sp.expand(tot)

    val = [value(un) for un in unknown]
    return basis([v for v in (sp.expand(sum(c * y for c, y in zip(n, val) if c)) for n in M.nullspace()) if v != 0])


for name, tr in COL.items():
    print('B2', name, '| all gauge-invariant with two more momenta, B pole included:', odd_degree1(tr))

# Violations produced by four-gluon functions that differ from the solution, lowest orders.
a = sp.Symbol('a')
one_ = lambda p, q: sp.Integer(1)
v0 = sp.factor(eq_ds(one_, lambda p, q: 1 - a * p * q))
print('B3 single-trace F^4 with coefficient a and a graviton pole: DS violation', v0)
assert sp.simplify(v0).free_symbols == {a}
c2, c3 = sp.symbols('c2 c3')
Dd = lambda p, q: 1 - b * p + c2 * p**2 + c3 * q * (-p - q)
v1 = sp.expand(sp.cancel(eq_dd(lambda p, q: Dd(e * p, e * q))))
lead = sp.factor(sp.Poly(v1, e).coeff_monomial(e**2))
print('B4 double trace 1 - beta s + c2 s^2 + c3 t u: DD violation at first order', lead)
ds1 = sp.factor(sp.Poly(sp.expand(sp.cancel(eq_ds(lambda p, q: Dd(e * p, e * q), one_))), e).coeff_monomial(e**2))
print('B5 the same in DS (c3 = 0, since B_D(0, t) = 1)', ds1)

# Violation at the next order in DD and DS: B_D = 1 - b s + b^2 s^2 + d3 s^3 + d4 stu, B_S = 1 + g stu.
d3, d4, g = sp.symbols('d3 d4 g')
D3 = lambda p, q: 1 - b * e * p + (b * e * p)**2 + e**3 * (d3 * p**3 - d4 * p * q * (p + q))
S3 = lambda p, q: 1 - e**3 * g * p * q * (p + q)
print('B6 next order, DD:', sp.factor(sp.Poly(sp.expand(sp.cancel(eq_dd(D3))), e).coeff_monomial(e**3)),
      '| DS:', sp.factor(sp.Poly(sp.expand(sp.cancel(eq_ds(D3, S3))), e).coeff_monomial(e**3)))
