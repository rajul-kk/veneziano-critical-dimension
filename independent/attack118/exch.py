"""Checks on EXCHANGE.md: open pole at T = 1, T-thresholds of single pairs, transforms, type 0 factor. Usage: python exch.py"""
import numpy as np, mpmath as mp
from math import pi, sqrt, gamma
from scipy.integrate import quad
from scipy.special import eval_jacobi
F = lambda T: gamma(1-T)/gamma(1-T/2)**2
print('1. leading closed term: F(T)^2 at alpha\'T = .5,.9,.99,.999, 1.25:', [round(F(T)**2, 3) for T in (.5, .9, .99, .999, 1.25)])
a, b = 2*pi*sqrt(5/8), 2*pi*sqrt(3/8)
def cont(T, hi=2.):                          # leading closed continuum, cut off at p = 2 (heavier closed weights add with the same sign)
    return quad(lambda p: (np.cosh(a*p)-np.cos(b*p))/(1.25+2*p*p-T), 0, hi)[0]
print('   (1-T)^2 F^2 int rho/(m^2-T), T->1:', [round((1-T)**2*F(T)**2*cont(T), 4) for T in (.9, .99, .999)], ' -> double pole, positive')
def corr(x, w):                              # same-boundary correlator in the closed channel, full modulus e^{-2 pi w}
    q = np.exp(-2*pi*w); r = 2*np.sin(pi*x)
    for n in range(1, 60): r *= (1-2*q**n*np.cos(2*pi*x)+q**(2*n))/(1-q**n)**2
    return r
for w in (.3, 1.):
    print(f'   full modulus w={w}: (1-T) int dx corr^-T =', [round((1-T)*2*quad(lambda y: corr(y**(1/(1-T)), w)**-T*y**(T/(1-T))/(1-T), 0, .5**(1-T), limit=200)[0], 4) for T in (.9, .97, .99)], '-> 1/pi =', round(1/pi, 4))
# 2. pair (X,Y) of equal mass M, massless string exchanged in both trees: Im_s singular at T* = 4M^4/(s-4M^2)
def pairint(s, T, M2):
    x = M2/s; A = (1-2*x)/sqrt(1-4*x); z = 1+2*T/s        # int dOmega/((A-n.n1)(A-n.n2)), n1.n2 = z
    B = lambda y: A*A-(1+z)/2-(1-z)/2*(2*y-1)**2          # Feynman parameter
    return 4*pi*quad(lambda y: 1/B(y), 0, 1, limit=400)[0]
for s in (10, 100, 1000):
    Ts = 4/(s-4); print(f'2. s={s}, M=M_s: T* = {Ts:.4g}; integral at T/T* = 0,.5,.99,.9999:', [round(pairint(s, r*Ts, 1.)/pairint(s, 0, 1.), 3) for r in (0, .5, .99, .9999)])
# 3. trace with the sign: closed Ramond continuum, weights 3/8 + p^2/2, density cosh + cos
for t in (.4, 1, 2.):
    l = sqrt(t)*mp.exp(5*pi*t/8)*(1+mp.exp(-pi*t)); r = 2*mp.quad(lambda p: (mp.cosh(a*p)+mp.cos(b*p))*mp.exp(-pi*p*p/t), [0, 1, 2, 4, 8, 16]); print('3. sign trace ratio', mp.nstr(r/l, 12))
# 4. helicity functions d^J_22, d^J_00 beyond z = 1: ((1+z)/2)^2 P^(0,4)_{J-2}; Taylor coefficients at z = 1
from sympy import symbols, jacobi, Poly, expand, legendre
e = symbols('e'); ok = all(c >= 0 for J in range(2, 12) for c in Poly(expand((1+e/2)**2*jacobi(J-2, 0, 4, 1+e)), e).all_coeffs()) and all(c >= 0 for J in range(12) for c in Poly(expand(legendre(J, 1+e)), e).all_coeffs())
print('4. all Taylor coefficients >= 0 for J < 12:', ok)
# 5. graviton coefficient: boson loop (theta3) and fermion loop (theta4 in the closed channel) for the vector-vector closed level
print('5. trajectories at T=0,.75,1,1.25: open 1+T', [1+T for T in (0, .75, 1, 1.25)], ' closed 2+(T-5/4)/2', [2+(T-1.25)/2 for T in (0, .75, 1, 1.25)])
