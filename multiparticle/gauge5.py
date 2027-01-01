"""Checks of the five-point amplitude at m^2 = -1 (Theorem 15), exact: python gauge5.py"""
from fractions import Fraction as F
from random import Random
import sympy as sp

a, b, c, d, r, Y = sp.symbols('Y14 Y35 Y24 Y25 r Y', positive=True)
h = 1/(1 + r)


def ward():
    """Level-1 residue of Koba-Nielsen on 13 = G [1 + (1-Y24)/Y14 + (1-Y25)/Y35], the general transverse vector form."""
    # integrand y^(Y13-1) v^(Y14-1) (1-y)^(Y24-1) (1-v)^(Y35-1) (1-yv)^(Y25-Y24-Y35): coefficient of y, over Beta(Y14, Y35)
    res = (1 - c) - a/(a + b)*(d - c - b)
    G = a*b/(a + b)
    assert sp.simplify(res - G*(1 + (1 - c)/a + (1 - d)/b)) == 0
    # the bracket is 2 k.(p3/Y14 - p5/Y35), k = (p1-p2)/2, from momenta with p1+p2 = P, P^2 = 0, p_i^2 = 1
    kp3, kp5 = (a - 2*c + 2)/4, (2*d - b - 2)/4
    assert sp.simplify(2*(kp3/a - kp5/b) - (1 + (1 - c)/a + (1 - d)/b)) == 0
    print('Koba-Nielsen level 1: transverse form holds')


def difference(top=8):
    """rho_m = R_m(r) - h R_m(0): constant r/(1+r) at levels 0 and 1; sign of the leading coefficient from level 2."""
    R = lambda m, q: sp.rf(1 - Y + q, m)/sp.rf(1 + q, m)
    rho = [sp.factor(sp.simplify(sp.expand_func(R(m, r) - h*R(m, 0)))) for m in range(top)]
    assert all(sp.simplify(x - r*h) == 0 for x in rho[:2])
    lead = [sp.Poly(sp.expand(x.subs(r, 1)), Y).LC()*(-1)**m for m, x in enumerate(rho) if m > 1]
    assert all(x < 0 for x in lead)
    print('rho_0 = rho_1 = r/(1+r); leading-spin coefficient negative at levels 2 to', top - 1, '(r = 1)')


def graphs(seed=1):
    """The correction C_5 with test functions: symmetry, level 0 gives Delta, level 1 is a pure scalar exchange."""
    R = Random(seed)
    q = F(2, 3)
    s = q/(1 + q)
    ch = [frozenset(x) for x in ((1, 3), (2, 4), (3, 5), (1, 4), (2, 5))]
    cross = lambda x, y: not x & y and sum(min(x) < v < max(x) for v in y) == 1
    p = lambda y, part: 1/y + 2 + sum(t + t*t for t in part)
    N = {1: lambda t, z: s, 2: lambda t, z: t*t + z - 3}
    P = lambda y, t, z: sum(N[m](t, z)/(y + m) for m in N) + t*y + z
    E = lambda x, y: 5 + x*y + x + y

    def C(Y, only=None, res=None):
        """Sum over the five triangulations {a, b} and the five single chords; res = (chord, level) keeps that residue."""
        def prop(kind, e, part, z):
            if res and e == res[0]:
                if kind == 'p':
                    return F(res[1] == 0)
                return N[res[1]](part[0], z) if res[1] else F(0)
            return p(Y[e], part) if kind == 'p' else P(Y[e], part[0], z)
        tot = F(0)
        for i, e in enumerate(ch):
            for f in ch[i+1:]:
                if cross(e, f) or (res and res[0] not in (e, f)):
                    continue
                pe = [g for g in ch if cross(g, e) and not cross(g, f)]
                pf = [g for g in ch if cross(g, f) and not cross(g, e)]
                A = lambda kind, u, v, pu: prop(kind, u, [Y[g] for g in pu], Y[v])
                tot += s*A('p', e, f, pe)*A('p', f, e, pf)
                tot += A('P', e, f, pe)*A('p', f, e, pf) + A('p', e, f, pe)*A('P', f, e, pf)
            if not res or res[0] == e:
                part = [g for g in ch if cross(g, e)]
                quad = [g for g in ch if g != e and not cross(g, e)]
                tot += prop('p', e, [Y[g] for g in part], F(0))*E(Y[quad[0]], Y[quad[1]])
        return tot
    val = {e: F(R.randint(1, 40), R.randint(1, 9)) for e in ch}
    turn = {e: frozenset(v % 5 + 1 for v in e) for e in ch}
    flip = {e: frozenset(6 - v for v in e) for e in ch}
    assert C(val) == C({e: val[turn[e]] for e in ch})
    assert C(val) == C({e: val[flip[e]] for e in ch})
    for e in ch:
        quad = [g for g in ch if g != e and not cross(g, e)]
        crossing = [g for g in ch if cross(g, e)]
        x, y = val[quad[0]], val[quad[1]]
        at0 = {**val, e: F(0)}
        Delta = s*(p(x, [y]) + p(y, [x])) + P(x, y, 0) + P(y, x, 0) + E(x, y)
        assert C(at0, res=(e, 0)) == Delta
        at1 = {**val, e: F(-1)}
        H = C(at1, res=(e, 1))
        assert H == s*(p(x, [y]) + p(y, [x]))
        assert H == C({**at1, **{g: val[g] + 7 for g in crossing}}, res=(e, 1))
    print('C_5: dihedral symmetry; level 0 = Delta and level 1 = scalar exchange on all 5 chords')


if __name__ == '__main__':
    ward()
    difference()
    graphs()
