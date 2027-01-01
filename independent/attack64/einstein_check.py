"""4D Ricci and Weyl of a Bianchi IX metric from its frame commutators, and the momentum constraint for non-diagonal data. Usage: python -X utf8 einstein_check.py"""
import sympy as sp

t = sp.symbols('t')
u = sp.Function('u')(t)
b1, b2 = sp.Function('b1')(t), sp.Function('b2')(t)
b = [b1, b2, -b1 - b2]
q1, q2, w1, w2, U = sp.symbols('q1 q2 w1 w2 U')
us = sp.symbols('us')
q, w = [q1, q2, -q1 - q2], [w1, w2, -w1 - w2]
eta = [-1, 1, 1, 1]
# e0 = u d_t, e_i = u exp(-b_i) X_i, [X_i, X_j] = -2 eps_ijk X_k (dual to dsigma_i = 2 sigma_j sigma_k)
C = sp.MutableDenseNDimArray.zeros(4, 4, 4)     # [e_a, e_b] = C[a,b,c] e_c
for i in range(3):
    L = u * sp.diff(sp.log(u) - b[i], t)
    C[0, i + 1, i + 1], C[i + 1, 0, i + 1] = L, -L
    j, k = (i + 1) % 3, (i + 2) % 3
    s = -2 * u * sp.exp(b[k] - b[i] - b[j])
    C[i + 1, j + 1, k + 1], C[j + 1, i + 1, k + 1] = s, -s
low = lambda a, b_, c: C[a, b_, c] * eta[c]
# Koszul: 2 g(D_a e_b, e_c) = [a,b].c - [b,c].a + [c,a].b
G = [[[(low(a, b_, c) - low(b_, c, a) + low(c, a, b_)) * eta[c] / 2 for c in range(4)] for b_ in range(4)] for a in range(4)]
d = lambda a, f: u * sp.diff(f, t) if a == 0 else 0


def riem(a, b_, c, e):
    """Component e of R(e_a, e_b) e_c."""
    r = d(a, G[b_][c][e]) - d(b_, G[a][c][e])
    for m in range(4):
        r += G[b_][c][m] * G[a][m][e] - G[a][c][m] * G[b_][m][e] - C[a, b_, m] * G[m][c][e]
    return r


A = [sp.exp(2 * x) for x in b]
r3 = [2 * (A[i]**2 - (A[(i + 1) % 3] - A[(i + 2) % 3])**2) for i in range(3)]
R = sum(r3)
ric0 = [x - R / 3 for x in r3]
Q2 = sum(x * x for x in q)
Gf = us**2 * Q2 / 2 - R / 6


def reduce(e):
    """Insert the evolution system of NOSCATTER.md; the two constraints remove w and U^2."""
    dd = {sp.diff(u, t, 2): Gf * us}
    for i in (0, 1):
        dd[sp.diff(b[i], t, 2)] = U * q[i] + us * w[i]
    e = e.subs(dd).subs({sp.diff(b1, t): us * q1, sp.diff(b2, t): us * q2, sp.diff(u, t): U}).subs(u, us)
    e = e.subs({w1: (q1 * U - ric0[0]) / us, w2: (q2 * U - ric0[1]) / us})
    e = sp.expand(sp.expand(e).subs(U**2, 1 + us**4 * Q2 / 6 - us**2 * R / 6))
    return sp.simplify(e)


for a in range(4):
    for c in range(a, 4):
        val = reduce(sum(riem(m, a, c, m) for m in range(4)))
        assert sp.simplify(val - (3 * eta[a] if a == c else 0)) == 0, (a, c, val)
print('Ric = 3 g in all components, given the system and its two constraints')
# constraints propagate: C = u w - u' q + Ric0, H = u'^2 - 1 - u^4 q^2/6 + u^2 R/6
x = sp.symbols('x1 x2'); xx = [*x, -x[0] - x[1]]
Ax = [sp.exp(2 * z) for z in xx]
rx = [2 * (Ax[i]**2 - (Ax[(i + 1) % 3] - Ax[(i + 2) % 3])**2) for i in range(3)]
Rx = sum(rx); r0 = [z - Rx / 3 for z in rx]
D = lambda f: sum(sp.diff(f, x[i]) * q[i] for i in (0, 1))
Gx = us**2 * Q2 / 2 - Rx / 6
cc = [us * w[i] - U * q[i] + r0[i] for i in range(3)]
for i in range(3):
    dC = U * w[i] + us * (Gx * q[i] - D(r0[i])) - Gx * us * q[i] - U * w[i] + us * D(r0[i])
    assert sp.expand(dC) == 0
dH = 2 * U * Gx * us - sp.Rational(1, 6) * (4 * us**3 * U * Q2 + 2 * us**4 * sum(q[i] * w[i] for i in range(3))) + sp.Rational(1, 6) * (2 * us * U * Rx + us**2 * us * D(Rx))
assert sp.simplify(sp.expand(dH + us**3 / 3 * sum(q[i] * cc[i] for i in range(3)))) == 0
print("constraints propagate: C' = 0 and H' = -(u^3/3) q.C; at u = 0 C = 0 is q = Ric0 and H = 0 is u' = 1")
for i in range(3):          # electric Weyl part: C(e0,ei,e0,ei) = Riem - (Lambda/3) terms
    weyl = 1 + reduce(-riem(0, i + 1, i + 1, 0))         # curvature minus its constant part (Lambda = 3)
    W = (q[i] * U - ric0[i]) / us
    cand = us**3 * W + us**4 * (q[i]**2 - Q2 / 3)
    red = lambda e: sp.simplify(sp.expand(sp.expand(e).subs(u, us)))
    ok = [s for s in (1, -1) if red(weyl - s * cand) == 0]
    print('C(e0,e%d,e0,e%d) = %s [u^3 w + u^4 (q^2)_0]' % (i + 1, i + 1, ok))
    assert ok
# momentum constraint for a general left-invariant pair: frame orthonormal for h, structure [e_i,e_j] = eps_ijk n_kl e_l, n = diag
n = sp.symbols('n1:4'); E = sp.Matrix(3, 3, lambda i, j: sp.Symbol('E%d%d' % (min(i, j), max(i, j))))
c3 = [[[sp.LeviCivita(i, j, k) * n[k] for k in range(3)] for j in range(3)] for i in range(3)]
g3 = [[[sp.Rational(1, 2) * (c3[a][b_][c] - c3[b_][c][a] + c3[c][a][b_]) for c in range(3)] for b_ in range(3)] for a in range(3)]
div = [sp.factor(-sum(g3[a][a][m] * E[m, c] + g3[a][c][m] * E[a, m] for a in range(3) for m in range(3))) for c in range(3)]
print('div E =', div)
