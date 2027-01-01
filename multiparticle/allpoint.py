"""Checks of the all-n construction (Theorem 12) in exact arithmetic: python allpoint.py"""
from fractions import Fraction as F
from random import Random
import sympy as sp

u, a, c, t = sp.symbols('u a c t')      # u = kL.kR, a = kL^2, c = kR^2, all transverse to P
ys = sp.symbols('y1:5')


def harmonic(j, d):
    """Traceless part of (kL.kR)^j in d dimensions, as a polynomial in u and a*c."""
    p = [sp.Integer(1), u]
    for i in range(1, j):
        p.append(sp.expand(u*p[i] - sp.Rational(i*(i + d - 3), (2*i + d - 2)*(2*i + d - 4))*a*c*p[i-1])
                 if d != 2 else sp.expand(u*p[i] - sp.Rational(1, 2 if i == 1 else 4)*a*c*p[i-1]))
    return p[j]


def kernel(m, r, M, D):
    """g^2_{m,j} from the four-point residue, and the off-shell residue N_m(Yt; y1..y4)."""
    d, P2 = D - 1, -sp.Rational(M) - m
    k0 = -M - P2/4                                      # on-shell k^2
    R = sp.expand(sp.rf(1 - t + r, m)/sp.rf(1 + r, m))  # t stands for Yt
    on = sp.Poly(R.subs(t, 2*k0 - 2*u + M), u)          # Xt = (kR - kL)^2, Yt = Xt + M
    g2, rest = {}, on.as_expr()
    for j in range(m, -1, -1):
        g2[j] = sp.Poly(rest, u).coeff_monomial(u**j)
        rest = sp.expand(rest - g2[j]*harmonic(j, d).subs({a: k0, c: k0}))
    assert rest == 0
    q = [y - M for y in ys]                             # q_i^2; q1+q2 = P = -(q3+q4)
    kL2, kR2 = (q[0] + q[1])/2 - P2/4, (q[2] + q[3])/2 - P2/4
    kLP, kRP = (q[0] - q[1])/2, -(q[2] - q[3])/2        # kL = (q1-q2)/2, kR = (q3-q4)/2
    dot = (kL2 + kR2 - (t - M))/2
    sub = {u: dot - kLP*kRP/P2, a: kL2 - kLP**2/P2, c: kR2 - kRP**2/P2}
    N = sp.expand(sum(g2[j]*harmonic(j, d).subs(sub, simultaneous=True) for j in g2))
    assert sp.expand(N.subs({y: 0 for y in ys}) - R) == 0
    return g2, N


def residue_check(m, seed):
    """Six points, level m on chord 14: N_m in chord variables against tensors built from explicit momenta."""
    R = Random(seed)
    D, r = R.randint(4, 7), sp.Rational(R.randint(0, 4), 3)
    p = [[R.randint(-4, 4) for _ in range(D)] for _ in range(5)]
    p.append([-sum(v[i] for v in p) for i in range(D)])
    dot = lambda v, w: -v[0]*w[0] + sum(x*z for x, z in zip(v[1:], w[1:]))
    add = lambda i, j: [sum(p[(i-1+s) % 6][z] for s in range((j - i) % 6)) for z in range(D)]
    P = add(1, 4)
    if dot(P, P) == 0:
        return None
    M = -sp.Integer(dot(P, P)) - m                      # puts chord 14 exactly at level m
    if any(2*i + 2*M == 0 for i in (m,)):
        return None
    g2, N = kernel(m, r, M, D)
    P2 = sp.Integer(dot(P, P))
    perp = lambda v: [x - sp.Rational(dot(v, P))/P2*z for x, z in zip(v, P)]
    for k in (2, 3):
        for l in (5, 6):                                # quadrilateral (1,k,4,l) with diagonals 14 and kl
            q = [add(1, k), add(k, 4), add(4, l), add(l, 1)]
            kl = add(k, l)
            left = N.subs({t: dot(kl, kl) + M, **{y: dot(v, v) + M for y, v in zip(ys, q)}})
            kL = perp([sp.Rational(x - z, 2) for x, z in zip(q[0], q[1])])
            kR = perp([sp.Rational(x - z, 2) for x, z in zip(q[2], q[3])])
            val = {u: dot(kL, kR), a: dot(kL, kL), c: dot(kR, kR)}
            assert sp.expand(left - sum(g2[j]*harmonic(j, D-1).subs(val) for j in g2)) == 0
    return True


def V(s, t, y):
    """Any dihedrally symmetric test vertex."""
    y1, y2, y3, y4 = y
    return 1/(1 + s) + 1/(1 + t) + s*t + (y1 + y2 + y3 + y4)*(s + t) + y1*y3 + y2*y4


def amplitude(poly, Y):
    """Sum over dissections of a polygon into triangles and quadrilaterals."""
    y = lambda i, j: Y.get(frozenset((i, j)), F(0))

    def J(s):                                           # current of the sub-polygon s over its base (s[0], s[-1])
        return F(1) if len(s) == 2 else body(s)/y(s[0], s[-1])

    def body(s):
        n, tot = len(s) - 1, F(0)
        for i in range(1, n):
            tot += J(s[:i+1])*J(s[i:])
            for l in range(i+1, n):
                tot += J(s[:i+1])*J(s[i:l+1])*J(s[l:])*V(y(s[0], s[l]), y(s[i], s[n]),
                                                        (y(s[0], s[i]), y(s[i], s[l]), y(s[l], s[n]), y(s[0], s[n])))
        return tot
    return body(poly)


def dissection_check(n, seed):
    """Cyclic and reflection symmetry, and factorisation on every level-0 pole."""
    R = Random(seed)
    pts = list(range(1, n+1))
    chords = [(i, j) for i in pts for j in pts if j > i+1 and (i, j) != (1, n)]
    Y = {frozenset(x): F(R.randint(1, 60), R.randint(1, 9)) for x in chords}
    A = amplitude(pts, Y)
    assert all(amplitude(pts[k:] + pts[:k], Y) == A for k in pts) and amplitude(pts[::-1], Y) == A
    for i, j in chords:
        def f(e):
            return e*amplitude(pts, {**Y, frozenset((i, j)): e})
        # e*A is analytic at e = 0: compare with the product up to O(e)
        Z = {**Y, frozenset((i, j)): F(0)}
        want = amplitude(pts[i-1:j], Z)*amplitude(pts[j-1:] + pts[:i], Z)
        e = F(1, 10**12)
        assert abs(f(e) - want) < F(1, 10**6)*(1 + abs(want))
    return len(chords)


if __name__ == '__main__':
    for m in (1, 2, 3):
        _, N = kernel(m, sp.Rational(1, 2), sp.Rational(1, 5), 5)
        d = sp.Poly(N, t, *ys).total_degree()
        w = max(e[0] + F(sum(e[1:]), 2) for e in sp.Poly(N, t, *ys).monoms())
        assert d <= 2*m and w <= m                      # weight: 1 for Y_t, 1/2 for each side
        done = sum(residue_check(m, s) is True for s in range(8))
        print(f'level {m}: N_m on shell = R_m; total degree {d} <= {2*m}, weight {w} <= {m}; tensor form equal at {done} momentum points x 4 quadrilaterals')
    for n in (5, 6, 7, 8):
        print(f'n = {n}: dihedral symmetry and all', dissection_check(n, n), 'level-0 factorisations hold')
