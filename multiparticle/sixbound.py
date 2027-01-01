"""Exact checks of the bounded six-point extension (Theorem 8) at given levels: python sixbound.py 1 2"""
import sys
from math import factorial
from random import Random
import sympy as sp

b, x = sp.symbols('b x')
CH = ('13', '14', '15', '24', '25', '26', '35', '36', '46')


def average(e, r):
    """Mean over w = 2b-b^2 of a polynomial in b, weight r w^(r-1), integer r >= 1 (r = 0: value at b = 0)."""
    if r == 0:
        return sp.cancel(e).subs(b, 0)
    s = sp.symbols('s')
    out = 0
    for (k,), c in sp.Poly(sp.expand(sp.cancel(e).subs(b, 1 - s)), s).terms():
        den = sp.Integer(1)
        for i in range(1, r+1):
            den *= sp.Rational(k, 2) + i
        out += c*factorial(r)/den
    return out


def logs(n, y, z, bb):
    """Coefficients (x^1, x^2) of log u_X, and of -log(1-x), at fixed left y and right z."""
    f = lambda U: U/(1 - bb*(1 - U))
    q = lambda t: (1 - bb)*t/(1 - bb*t)
    a, c, e = q(y), q(x), q(z)
    if n == 5:      # pentagon 1,2,3,4',5' cut on 14'
        U = {'24': (1-a)/(1-a*c), '25': 1-a*c, '35': (1-c)/(1-a*c)}
    else:
        U = {'24': (1-a)/(1-a*c), '25': (1-a*c)/(1-a*c*e), '26': 1-a*c*e, '35': (1-c)*(1-a*c*e)/((1-a*c)*(1-c*e)),
             '36': (1-c*e)/(1-a*c*e), '46': (1-e)/(1-c*e)}
    out = {}
    for k, v in U.items():
        num, den = sp.fraction(sp.together(sp.cancel(f(v))))
        v1 = []
        for P in (num, den):
            p = sp.Poly(sp.expand(P), x)
            p0, p1, p2 = [p.coeff_monomial(x**i) for i in range(3)]
            v1.append((p1, p2, p0))
        # a common factor vanishing at y = 1 cancels between u and its value at x = 0
        l = []
        for p1, p2, p0 in v1:
            t1 = sp.cancel(p1/p0) if p0 != 0 else 0
            t2 = sp.cancel(p2/p0) if p0 != 0 else 0
            l.append((t1, t2 - t1**2/2))
        out[k] = (sp.cancel(l[0][0]-l[1][0]), sp.cancel(l[0][1]-l[1][1]))
    return out


def coeff(m, L, Y):
    """x^m coefficient of prod u_X^{Y_X} / (1-x), stripped of its value at x = 0."""
    s1 = 1 + sum(L[k][0]*Y[k] for k in L)
    s2 = sp.Rational(1, 2) + sum(L[k][1]*Y[k] for k in L)
    return s1 if m == 1 else s2 + s1**2/2


def tensors(m, y, bb, M, Pp1, Pp3, Y24):
    """Five-point residue at level m as A + B.k + k.C.k; B, C in the basis (p1, p3)."""
    k1, k3 = sp.symbols('k1 k3')            # p1.k, p3.k
    Y = {'24': Y24, '35': -M - Pp3 + 2*k3, '25': -M - Pp1 - 2*k1}
    p = sp.Poly(sp.expand(coeff(m, logs(5, y, 0, bb), Y)), k1, k3)
    c = p.coeff_monomial
    return c(1), (c(k1), c(k3)), ((c(k1**2), c(k1*k3)/2), (c(k1*k3)/2, c(k3**2)))


def check(m, r, y, seed, scale=None, chords=('24', '25', '26')):
    """Averaged minimal residue D_m minus the uncorrected one at left position y; must vanish at y = 0, 1.

    scale: multiply the variables of these chords by it (default: those that cross 13)."""
    R = Random(seed)
    q = lambda: sp.Rational(R.randint(1, 40), R.randint(3, 11))
    M, D = q(), sp.Integer(R.randint(3, 20))        # M = m^2
    X = {k: q() for k in CH}
    X['14'] = -(M + m)
    if y == 0: X['13'] = -M                         # level 0 on the chord that ends there
    if y == 1: X['24'] = -M
    if scale is not None:
        X.update({k: X[k]*scale for k in chords})
    P2, kk = X['14'], -M + (M + m)/4
    z, b2 = sp.Rational(R.randint(1, 9), 10), sp.Rational(R.randint(1, 9), 10) if r else sp.Integer(0)
    # planar momenta: 2 p_i.p_j = X_{i,j+1} + X_{i+1,j} - X_{i,j} - X_{i+1,j+1}, with X_{i,i+1} = -M, X_{ii} = 0
    def XX(i, j):
        i, j = sorted(((i-1) % 6 + 1, (j-1) % 6 + 1))
        return 0 if i == j else X.get(f'{i}{j}', -M)
    dot = lambda i, j: -M if i == j else (XX(i, j+1) + XX(i+1, j) - XX(i, j) - XX(i+1, j+1))/2
    PL = {i: sum(dot(i, j) for j in (1, 2, 3)) for i in range(1, 7)}
    perp = lambda i, j: dot(i, j) - PL[i]*PL[j]/P2
    AL, BL, CL = tensors(m, y, b, M, PL[1], PL[3], X['24'] + M)
    AR, BR, CR = tensors(m, z, b2, M, -PL[6], -PL[4], X['46'] + M)     # mirrored order 6,5,4
    A0, B0, C0 = tensors(m, 0, b, M, 0, P2/2, 0)
    lt, rt = (1, 3), (6, 4)
    tr = lambda C, idx: sum(C[i][j]*perp(idx[i], idx[j]) for i in (0, 1) for j in (0, 1))
    S = lambda A, C, idx: A + kk*tr(C, idx)/(D - 1)
    av = lambda e: average(e, r)
    p0 = -M - P2/4
    S0, b0, c0 = av(A0 + kk*C0[1][1]*p0/(D-1)), av(B0[1]), av(C0[1][1])
    AL, BL, CL = av(AL), [av(t) for t in BL], [[av(t) for t in row] for row in CL]
    out = S(AL, CL, lt)*S(AR, CR, rt)/S0
    out += sum(BL[i]*BR[j]*perp(lt[i], rt[j]) for i in (0, 1) for j in (0, 1))/b0
    if m == 2:
        full = sum(CL[i][j]*CR[k][l]*perp(lt[i], rt[k])*perp(lt[j], rt[l])
                   for i in (0, 1) for j in (0, 1) for k in (0, 1) for l in (0, 1))
        out += (full - tr(CL, lt)*tr(CR, rt)/(D - 1))/c0
    six = {k: X[k] + M for k in CH}
    return sp.cancel(out - coeff(m, logs(6, y, z, b2), six))      # inside (0 < y < 1) meaningful for r = 0 only


if __name__ == '__main__':
    for m in map(int, sys.argv[1:]):
        for r in (0, 1, 2):
            for y in (0, 1):
                d = [check(m, r, sp.Integer(y), s) for s in range(4)]
                print(f'level {m}, r = {r}, end y = {y}: differences', d)
        print(f'level {m}, r = 0, inside (y = 1/3):', check(m, 0, sp.Rational(1, 3), 5))
        T = sp.symbols('T')
        for y in (sp.Rational(1, 10**4), sp.Rational(1, 10**8)):
            p = sp.Poly(sp.interpolate([(s, check(m, 0, y, 5, s)) for s in range(1, 6)], T), T)
            print(f'  y = {float(y):.0e}: (coefficient of degree j in X24, X25, X26) / y^j =',
                  [float(p.coeff_monomial(T**j)/y**j) for j in range(p.degree() + 1)])
