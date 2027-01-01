"""Exact inhomogeneous vacuum solutions on R x S^3 with Lambda=3 near de Sitter: python -X utf8 exact_solution.py

ds^2 = (p^2+q^2)(dp^2/P + dq^2/Q) + [P (dtau+q^2 dsig)^2 - Q (dtau-p^2 dsig)^2]/(p^2+q^2),  q in R is time,
P = (B^2-p^2)(p^2-A^2) + 2 n p,  Q = -(q^2+A^2)(q^2+B^2) - 2 m q.   n=m=0 is de Sitter.
"""
import numpy as np
import sympy as sp

p, q, m, n, A, B = sp.symbols('p q m n A B', real=True)
P = (B**2 - p**2) * (p**2 - A**2) + 2 * n * p
Q = -(q**2 + A**2) * (q**2 + B**2) - 2 * m * q
r2 = p**2 + q**2
g = sp.zeros(4)                                              # coordinates p, q, tau, sigma
g[0, 0], g[1, 1] = r2 / P, r2 / Q
g[2, 2], g[2, 3], g[3, 3] = (P - Q) / r2, (P * q**2 + Q * p**2) / r2, (P * q**4 - Q * p**4) / r2
g[3, 2] = g[2, 3]
x = (p, q)
par = (p, q, m, n, A, B)
f0 = sp.lambdify(par, g, 'mpmath')
f1 = [sp.lambdify(par, g.diff(a), 'mpmath') for a in x]
f2 = [[sp.lambdify(par, g.diff(a).diff(b), 'mpmath') for b in x] for a in x]


def riemann(*v):
    arr = lambda M: np.array(M.tolist(), dtype=object)
    G = arr(f0(*v)); d = np.full((4, 4, 4), sp.mpmath.mpf(0) if hasattr(sp, 'mpmath') else 0, dtype=object); dd = np.zeros((4, 4, 4, 4), dtype=object)
    for a in range(2):
        d[a] = arr(f1[a](*v))
        for b in range(2):
            dd[a, b] = arr(f2[a][b](*v))
    from mpmath import matrix, inverse
    Gi = arr(inverse(matrix(G.tolist())))
    low = lambda D: (np.einsum('bac->abc', D) + np.einsum('cab->abc', D) - D) / 2      # Gamma_{a;bc}
    Ga = low(d); U = np.einsum('ae,ebc->abc', Gi, Ga)
    R = (np.einsum('bcad->abcd', dd) + np.einsum('adbc->abcd', dd) - np.einsum('bdac->abcd', dd) - np.einsum('acbd->abcd', dd)) / 2 \
        + np.einsum('ead,ebc->abcd', U, Ga) - np.einsum('eac,ebd->abcd', U, Ga)
    return G, Gi, R


from mpmath import mp, mpf, sqrt, polyroots
mp.dps = 40
par0 = dict(m=mpf('.07'), n=mpf('.05'), A=mpf(1), B=mpf('1.6'))
w = list(par0.values())
for pt in ((mpf('1.2'), mpf('.3')), (mpf('1.45'), mpf('-2.1'))):
    G, Gi, R = riemann(*pt, *w)
    Ric = np.einsum('ac,abcd->bd', Gi, R)
    s = 1 if abs(sum(Ric[i, i] / G[i, i] for i in range(2)) - 6) < 1 else -1
    print("max |Ric - 3g| at (p,q) =", tuple(map(float, pt)), ":", float(abs(s * Ric - 3 * G).max()))
    assert abs(s * Ric - 3 * G).max() < 1e-25
print("roots of Q (none real => smooth for all q):", [mp.nstr(z, 4) for z in polyroots([-1, 0, -(w[2]**2 + w[3]**2), -2 * w[0], -(w[2] * w[3])**2])])
print("roots of P (S^3 between the two positive ones):", [mp.nstr(z, 4) for z in polyroots([-1, 0, w[2]**2 + w[3]**2, 2 * w[1], -(w[2] * w[3])**2])])


def electric(pp, qq):
    """|q|^3 times the electric Weyl part in the orthonormal frame (d_p, dtau+q^2 dsig, dtau-p^2 dsig), unit normal d_q."""
    v = (pp, qq, *w); G, Gi, R = riemann(*v)
    W = s * R - (np.einsum('ac,bd->abcd', G, G) - np.einsum('ad,bc->abcd', G, G))        # Lambda = 3
    PP, QQ, rr = P.subs(dict(zip(par, v))), Q.subs(dict(zip(par, v))), pp**2 + qq**2
    PP, QQ = mpf(PP), mpf(QQ)
    N = np.array([0, sqrt(-QQ / rr), 0, 0], dtype=object)
    e1 = np.array([sqrt(PP / rr), 0, 0, 0], dtype=object)
    e2 = np.array([0, 0, pp**2, 1], dtype=object) / sqrt(PP * rr)
    e3 = np.array([0, 0, qq**2, -1], dtype=object) / sqrt(-QQ * rr)
    F = np.array([e1, e2, e3])
    return abs(qq)**3 * np.einsum('ia,b,jc,d,abcd->ij', F, N, F, N, W)


for pp in (mpf('1.1'), mpf('1.5')):
    a, b = electric(pp, mpf(10)**8), electric(pp, -mpf(10)**8)
    print("p =", float(pp), " |q|^3 E at q=+inf:", [mp.nstr(a[i, i], 6) for i in range(3)], " at q=-inf:", [mp.nstr(b[i, i], 6) for i in range(3)])
    assert abs(a + b).max() < 1e-6 and abs(a).max() > .05
c = sp.symbols('c')
bd = sp.simplify(sp.limit(((P * (c + q**2)**2 - Q * (c - p**2)**2) / r2 / q**2).subs({m: sp.Rational(7, 100)}), q, sp.oo)
                 - sp.limit(((P * (c + q**2)**2 - Q * (c - p**2)**2) / r2 / q**2).subs({m: sp.Rational(7, 100)}), q, -sp.oo))
print("boundary metric dp^2/P + P dsig^2 + (dtau-p^2 dsig)^2, difference between the two ends:", bd,
      "; Gauss curvature of its base -P''/2 =", sp.expand(-P.diff(p, 2) / 2), "(depends on p: not homogeneous)")
