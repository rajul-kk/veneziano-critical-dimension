"""Checks of the bounded five-point extension (Theorem 6): python fivepoint.py symbolic|numeric"""
import sys
import numpy as np
import sympy as sp

b, r = sp.symbols('b r', positive=True)
y, v, P = sp.symbols('y v P')
w = 2*b - b**2
U13, U14 = [(1 - b)*q/(1 - b*q) for q in (y, v)]
u24, u25, u35 = [sp.factor(sp.cancel(U/(1 - b*(1 - U)))) for U in
                 ((1-U13)/(1-U13*U14), 1-U13*U14, (1-U14)/(1-U13*U14))]


def average(poly):
    """Mean over w of a polynomial in b = 1 - sqrt(1-w), weight r w^(r-1)."""
    e = sp.symbols('e')
    p = sp.Poly(sp.expand(poly.subs(b, 1 - e)), e)
    return sum(c*sp.gamma(1+r)*sp.gamma(1+sp.Rational(k, 2))/sp.gamma(1+r+sp.Rational(k, 2)) for (k,), c in p.terms())


def symbolic(N=4):
    """Boundary values and four-point residues."""
    four = (1 - v)/(1 - w*v)
    assert [sp.cancel(x.subs(y, 0)) for x in (u24, u25, u35 - four)] == [1, 1, 0]
    print('u24 =', u24, '\nu25 =', u25, '\nu35 =', u35)
    # coefficients of (1-v)^(-1) four^(-P), from G' = G * (log G)'
    d = [1 + P*(1 - w**(k+1)) for k in range(N)]
    G = [sp.Integer(1)]
    for n in range(1, N+1):
        G.append(sp.expand(sum(d[k]*G[n-1-k] for k in range(n))/n))
    for n in range(N+1):
        want = sp.rf(1 + P + r, n)/sp.rf(1 + r, n)
        for p in range(n+1):    # degree n in P, so n+1 points decide
            assert sp.simplify(sp.gammasimp(average(G[n].subs(P, p)) - want.subs(P, p))) == 0
    print(f'averaged four-point residues equal (1+t+r-m^2)_n/(1+r)_n for n <= {N}')


def numeric():
    """Cyclic symmetry and the unsubtracted pole sum at b = 0.3."""
    us = [sp.lambdify((y, v), e.subs(b, sp.Rational(3, 10)), 'numpy') for e in (u24, u25, u35)]
    x = np.arange(-3.6, 3.6001, 0.05)       # tanh-sinh nodes
    t = 1/(1 + np.exp(-np.pi*np.sinh(x)))
    wt = 0.05*np.pi*np.cosh(x)              # times t(1-t), cancelled by the measure dt/(t(1-t))
    F = lambda T, Z, p, q, s: us[0](T, Z)**p*us[1](T, Z)**q*us[2](T, Z)**s
    T, Z = np.meshgrid(t, t, indexing='ij')
    ok = (T < 1 - 1e-13) & (Z < 1 - 1e-13)

    def A(Y):
        """Y = (Y13, Y24, Y35, Y14, Y25), the cyclic order of the chords."""
        a, p, s, c, q = Y
        val = np.zeros_like(T)
        val[ok] = T[ok]**a*Z[ok]**c*F(T[ok], Z[ok], p, q, s)
        return wt @ val @ wt
    Y = [1.3, 2.4, 1.7, 1.9, 2.2]
    vals = [A(Y[k:] + Y[:k]) for k in range(5)]
    print('five rotations:', vals)
    assert np.ptp(vals) < 1e-8*vals[0]
    a, p, s, c, q = Y
    M, R, z = 4096, 0.99, t[t < 1 - 1e-13]
    G = np.array([(wt[:len(z)]*z**c*F(R*np.exp(2j*np.pi*k/M), z, p, q, s)).sum()/(1 - R*np.exp(2j*np.pi*k/M)) for k in range(M)])
    co = np.fft.fft(G).real/M/R**np.arange(M)
    for n in (10, 100, 1000):
        print('pole sum,', n, 'levels:', (co[:n]/(a + np.arange(n))).sum())


if __name__ == '__main__':
    {'symbolic': symbolic, 'numeric': numeric}[sys.argv[1]]()
