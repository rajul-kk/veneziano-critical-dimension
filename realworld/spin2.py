"""Certified c with G^2 + sum_{0<h<1/2} b_h^2 >= c (internal N=1 SCFT, c=9). Usage: python spin2.py <degree> <margin>"""
import sys
from fractions import Fraction as Q
import numpy as np, sympy as sp, mpmath as mp
from scipy.optimize import linprog
n = int(sys.argv[1]); z = sp.symbols('z'); mp.mp.dps = 40
lag = [sp.Poly(sp.assoc_laguerre(j, sp.Rational(-1, 2), z), z) for j in range(n+1)]
C = [np.array([float(c) for c in p.all_coeffs()]) for p in lag]
s = (-1.)**np.arange(n+1)
def R(y):                                     # rows for sign conditions, Gaussian stripped
    y = np.atleast_1d(y); M = np.array([np.polyval(c, 2*np.pi*y) for c in C]).T.astype(float); return M/np.abs(M).max(1)[:, None]
def E(y):                                     # values with the Gaussian e^{-pi y}
    y = np.atleast_1d(y); return np.array([np.polyval(c, 2*np.pi*y)*np.exp(-np.pi*y) for c in C]).T
g = lambda a: a + np.concatenate([np.linspace(0, 1, 500), np.linspace(1, 3+n/2, 1100), np.geomspace(3+n/2, 60+20*n, 150)])
m = float(sys.argv[2])
A1, A2 = -R(g(-5/8)), R(g(.374))*s; b1, b2 = np.full(len(A1), -m), np.full(len(A2), -m)
light = np.linspace(-5/8, 3/8, 500); v = lambda sg: (E(-5/8)-E(3/8))[0]*sg
A = np.vstack([A1, A2, E(light)*s, v(s)]); b = np.r_[b1, b2, np.full(500, 1-1e-6), 1-1e-6]
r = linprog(-v(1.), A_ub=A, b_ub=b, bounds=(None, None), method='highs')
if r.status: sys.exit(f'{n}: {r.message}')
a = [sp.Rational(Q(float(x)).limit_denominator(10**14)) for x in r.x]
P = sum((x*p for x, p in zip(a, lag)), sp.Poly(0, z)); H = sum(((-1)**j*a[j]*lag[j] for j in range(n+1)), sp.Poly(0, z))
lo, hi = sp.Rational(-3928, 1000), sp.Rational(2351, 1000)   # below -5pi/4 and 3pi/4
ok1 = P.eval(lo) > 0 and P.count_roots(lo, None) == 0
ok2 = H.eval(hi) < 0 and H.count_roots(hi, None) == 0
h = lambda t: mp.polyval([mp.mpf(c.p)/c.q for c in H.all_coeffs()], 2*mp.pi*t)*mp.exp(-mp.pi*t)
f = lambda t: mp.polyval([mp.mpf(c.p)/c.q for c in P.all_coeffs()], 2*mp.pi*t)*mp.exp(-mp.pi*t)
q = sp.Poly(H.diff()*2 - H, z)                # critical points of H e^{-z/2}
crit = [mp.mpf(str(x))/(2*mp.pi) for x in q.nroots(n=30, maxsteps=500) if abs(sp.im(x)) < 1e-15]
top = max(h(t) for t in [mp.mpf(-5)/8, mp.mpf('.3745')] + [t for t in crit if -.625 <= t <= .3745])
vc = h(mp.mpf(-5)/8)-h(mp.mpf(3)/8); c = f(mp.mpf(-5)/8)-f(mp.mpf(3)/8)
print(f'n={n} m={m}: signs exact {ok1} {ok2}; max on light range {mp.nstr(top, 8)}; vacuum {mp.nstr(vc, 8)}; c = {mp.nstr(c/max(top, vc), 8)}', flush=True)
