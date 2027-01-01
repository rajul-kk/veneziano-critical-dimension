"""Closed-channel exchange made by the gluon tower alone, and Newton's constant as a growth coefficient. Usage: python exchange.py"""
from math import pi, sqrt
import mpmath as mp
import numpy as np
# 1. sqrt(t) V_D(t) = int dp rho_D(p) exp(-pi p^2/t), with a = (9-D)/16 and h_closed = a + p^2/2
def rho(D, p):
    a = mp.mpf(9-D)/16; return mp.cosh(2*mp.pi*mp.sqrt(2*a)*p)-mp.cos(2*mp.pi*mp.sqrt(1-2*a)*p)
for D in range(4, 10):
    a = mp.mpf(9-D)/16
    for t in (.3, 1, 2.5):
        lhs = mp.sqrt(t)*mp.exp(2*mp.pi*t*a)*(1-mp.exp(-mp.pi*t))
        rhs = 2*mp.quad(lambda p: rho(D, p)*mp.exp(-mp.pi*p*p/t), [0, 1, 2, 4, 8, 16])
        assert abs(rhs/lhs-1) < 1e-10
    print(f'D={D}: gluon tower alone gives a positive continuum from m^2 = {float(4*a):.2f} M_s^2')
# 2. torus: super-Virasoro towers P(t) = Z_internal * eta/sqrt(theta3/eta); check P(t) sqrt(t) e^{-5 pi/(8t)} -> G^2 as t -> 0
th = lambda x: mp.nsum(lambda k: mp.exp(-mp.pi*x*k*k), [-mp.inf, mp.inf])
eta = lambda t: mp.exp(-mp.pi*t/12)*mp.qp(mp.exp(-2*mp.pi*t))
for R in (.7, 1., 1.5):
    G2 = (2*pi**2)**3/(2*pi*R)**6
    r = [th(2*t*R*R)**6*(mp.sqrt(th(t)/eta(t))/eta(t))**5*mp.sqrt(t)*mp.exp(-5*mp.pi/(8*t)) for t in (.2, .1, .05, .025)]
    print('torus R=%.1f' % R, 'G^2 = %.5g' % G2, 'limit:', [mp.nstr(x, 6) for x in r])
# 3. number of towers below h against exp(pi sqrt(5 h)): exact count on the torus R^2 = 1/2 (internal lattice Z^6, h = n^2/2)
N = 160                                       # powers of w = q^{1/2}
def mul(a, b): return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(N+1)]
s1 = [0]*(N+1)
for k in range(-13, 14):
    if k*k <= N: s1[k*k] += 1
p = [1]+[0]*N
for _ in range(6): p = mul(p, s1)
f = [1]+[0]*N
for r in range(1, N+1, 2):
    for j in range(N, r-1, -1): f[j] += f[j-r]
for n in range(2, N+1, 2):
    for j in range(n, N+1): f[j] += f[j-n]
for _ in range(5): p = mul(p, f)
tot = np.cumsum([float(x) for x in p])
for j in (20, 80, 160):
    h = j/2; print('h = %g: ln(count)/(pi sqrt(5h)) = %.3f' % (h, np.log(tot[j])/(pi*sqrt(5*h))))
