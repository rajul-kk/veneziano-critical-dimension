"""Two vectors and two scalars at m^2 = -1 (Theorem 16), exact: python vector2.py"""
from fractions import Fraction as F
import sympy as sp
from allpoint import harmonic, kernel, u, a as kk, c as kk2, t as Yt4

s, t, e12, A, B, C, E, sig = sp.symbols('s t e12 A B C E sigma')    # s, t = Y; A,B = e1.p2, e1.p3; C,E = e2.p1, e2.p3
p12, p23, p13 = (s + 1)/2, t/2, -(s + 1 + t)/2
M1 = e12*p12 - A*C                                                  # tr F1F2
M2 = p13*A*E - p13*p23*e12 - B*p12*E + B*p23*C                      # p3 F1 F2 p3
p24, p14 = -p12 - p23, -p12 - p13
e1p4, e2p4 = -A - B, -C - E
J1J2 = e12*p14*p23 + p12*e1p4*E - p23*e1p4*C - p14*A*E              # J1 = F1 p4, J2 = F2 p3
J2k = p24*E - p23*e2p4                                              # J2.p4 (J.P = 0)
J1k = -(p13*e1p4 - p14*B)                                           # k' = P/2 - p3


def string():
    """The Koba-Nielsen amplitude is a M1 + b M2, a = 2G(s)G(t+1)/G(s+t+1), b = -4G(s+1)G(t)/G(s+t+2)."""
    beta = lambda x, y: sp.gamma(x)*sp.gamma(y)/sp.gamma(x + y)
    # x^(s+1) (1-x)^t [E1 E2 + 2 e12/x^2]/2, E1 = -2A/x - 2B, E2 = 2C/x - 2E/(1-x)
    K = -2*A*C*beta(s, t+1) + 2*A*E*beta(s+1, t) - 2*B*C*beta(s+1, t+1) + 2*B*E*beta(s+2, t) + e12*beta(s, t+1)
    a, b = 2*sp.gamma(s)*sp.gamma(t+1)/sp.gamma(s+t+1), -4*sp.gamma(s+1)*sp.gamma(t)/sp.gamma(s+t+2)
    assert sp.expand(a*M1).coeff(A*C) == -a and sp.simplify(sp.expand(b*M2).coeff(B*E) + b*p12) == 0
    diff = sp.expand(K - a*M1 - b*M2)
    assert all(sp.gammasimp(diff.coeff(x)) == 0 for x in (e12, A*C, A*E, B*C, B*E))


def spin_exchange():
    """Each spin exchanged between A phi and A phi is a polynomial in M1, M2: the two structures it is built from are."""
    assert sp.expand(J1J2 - M2 + t/2*M1) == 0
    assert sp.expand(J2k*J1k + (s + 1)/2*M2 - t*(s + t + 1)/4*M1) == 0


def string_residue(m):
    """(a, b) of the string amplitude at t = -m, m >= 1."""
    f = lambda x, n: sp.prod([x - i for i in range(n)])
    sign = sp.Integer(-1)**(m-1)/sp.factorial(m-1)
    return 2*sign*f(s - 1, m - 1), 4*sign/m*f(s, m - 1)


def demanded(m, r, D):
    """(a, b) of the t = -m residue forced by A(A phi phi phi): sum over the spin-j states seen by phi phi."""
    P2, h = sp.Integer(1 - m), 1/(1 + sp.sympify(r))
    k2, q2 = 1 - P2/4, sp.Rational(1, 2) - P2/4 - 1/(4*P2)          # phi phi side, A phi side (transverse)
    g2, _ = kernel(m, sp.sympify(r), -1, D)
    f = sp.prod([sig - i for i in range(1, m)])*sp.Integer(-1)**(m-1)/sp.factorial(m-1)
    poly = sp.expand(-4/sp.sqrt(2)/m*f.subs(sig, k2 + sp.Rational(1, 2) - P2/4 - 1 - 2*u) if m > 1 else 0)
    H = lambda j, x, y: harmonic(j, D-1).subs({kk: x, kk2: y}, simultaneous=True)
    J, L = 0, 0
    for j in range(m, 0, -1):
        d = sp.Poly(sp.diff(H(j, k2, q2), u), u)
        beta = j*sp.Poly(poly, u).coeff_monomial(u**(j-1))/d.coeff_monomial(u**(j-1))
        poly = sp.expand(poly - beta*d.as_expr()/j)
        if g2[j] == 0:
            assert beta == 0
            continue
        b2, Hq = h*beta**2/g2[j], H(j, q2, q2)
        J += b2/j**2*sp.diff(Hq, u)
        L += b2/j**2*sp.diff(Hq, u, 2)
    assert poly == 0
    kkp = (1 - P2/2 - (s + 1))/2                                    # full k.k' from X_34 = (k-k')^2
    val = {u: kkp - 1/(4*P2)}
    T = (sp.sympify(J).subs(val)*J1J2 + sp.sympify(L).subs(val)*J2k*J1k).subs(t, -m)
    x, y = sp.symbols('x y')
    m1, m2 = M1.subs(t, -m), M2.subs(t, -m)
    eqs = [sp.expand(T - x*m1 - y*m2).coeff(q) for q in (e12, A*C, A*E, B*C, B*E)]
    sol = sp.solve(eqs[1:3], [x, y], dict=True)[0]
    assert all(sp.simplify(q.subs(sol)) == 0 for q in eqs)
    out = [sp.cancel(sol[x]), sp.cancel(sol[y])]
    assert all(sp.denom(sp.together(q)).free_symbols == set() and sp.degree(q, s) <= m - 1 for q in out if q != 0)
    return out


def forward(m, r, D):
    """m b_m at s = -1 (forward A phi scattering) demanded by A(A phi phi phi), m >= 2; the string total is 4."""
    r, d, P2 = F(r), D - 1, F(1 - m)
    k2, q2 = 1 - P2/4, F(1, 2) - P2/4 - 1/(4*P2)

    def mul(p, x0, x1):                                             # p(u) (x0 + x1 u)
        out = [F(0)]*(len(p) + 1)
        for i, v in enumerate(p):
            out[i] += v*x0
            out[i+1] += v*x1
        return out

    def har(w):
        H = [[F(1)], [F(0), F(1)]]
        for i in range(1, m):
            n = mul(H[i], 0, 1)
            for l, v in enumerate(H[i-1]):
                n[l] -= F(i*(i + d - 3), (2*i + d - 2)*(2*i + d - 4))*w*v
            H.append(n)
        return H
    diff = lambda p: [i*v for i, v in enumerate(p)][1:]
    R, off = [F(1)], [F(4, m)]                                      # t-channel residues of phi^4 and, up to 1/sqrt 2, A phi^3
    for i in range(m):                                              # Y = 2 k2 - 2u - 1
        R = [v/(1 + r + i) for v in mul(R, 1 + r + i - 2*k2 + 1, 2)]
    for i in range(1, m):                                           # sigma = k2 + k'^2 - 2u - 1
        off = [v/i for v in mul(off, k2 + F(1, 2) - P2/4 - 1 - i, -2)]
    Hp, Hx, Hq, tot = har(k2*k2), har(k2*q2), har(q2*q2), F(0)
    for j in range(m, 0, -1):
        g2 = R[j]
        R = [v - g2*(Hp[j][i] if i <= j else 0) for i, v in enumerate(R)]
        dH = diff(Hx[j])
        beta = j*off[j-1]/dH[-1]
        off = [v - beta/j*(dH[i] if i < j else 0) for i, v in enumerate(off)]
        assert g2 > 0
        tot += beta**2/(2*g2*(1 + r))/j**2*sum(v*q2**i for i, v in enumerate(diff(Hq[j])))
    return m*tot


if __name__ == '__main__':
    string()
    spin_exchange()
    print('string amplitude = a M1 + b M2; so is the exchange of each single spin')
    print('level 2, r = 0, D = 26:', [sp.factor(x) for x in demanded(2, 0, 26)], 'string:', [sp.factor(x) for x in string_residue(2)])
    for m, r, D in ((2, 0, 10), (2, 1, 26), (2, 1, 40), (3, 1, 10), (3, 1, 40), (4, 1, 30), (5, sp.Rational(1, 2), 30)):
        print(f'level {m}, r = {r}, D = {D}: gauge-invariant polynomials', [sp.factor(x) for x in demanded(m, r, D)])
    for r, D in ((F(1, 100), 10), (F(1, 2), 10), (1, 10), (1, 40)):
        print(f'forward strength m b_m, r = {r}, D = {D}, allowed average {float(4/(1 + F(r))):.3f}:',
              ' '.join(f'{m}:{float(forward(m, r, D)):.3f}' for m in (2, 3, 4, 8, 16, 32, 64, 100)))
