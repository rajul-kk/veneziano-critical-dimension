"""On-shell bound: rational functional, sign conditions by exact root counts, light range on a dense grid; also a one-derivative version. Usage: python cert.py"""
import numpy as np, sympy as sp
from fractions import Fraction as Q
from math import pi, sqrt, exp
from scipy.optimize import linprog
from lp import basis, FF
z = sp.symbols('z')
def run(n, m=1e-7):
    s = (-1.)**np.arange(n+1); g = lambda a: a+np.r_[np.linspace(0, 4, 1500), np.geomspace(4, 60+20*n, 250)]
    nr = lambda M: M/np.abs(M).max(1)[:, None]; h = np.linspace(0, .4995, 1200); y = 2*h-5/8
    v = (basis([-5/8], n)*np.exp(5*pi/8)-basis([3/8], n)*np.exp(-3*pi/8))[0]
    lim = lambda h: np.minimum(FF(h), 50)
    A = np.vstack([-nr(basis(g(-5/8), n)), nr(basis(g(.374), n)*s), basis(y, n)*np.exp(-pi*y)[:, None]*s, v*s])
    b = np.r_[np.full(3500, -m), lim(h)*(1-1e-5)-1e-7, 1-1e-5]
    r = linprog(-v, A_ub=A, b_ub=b, bounds=(None, None), method='highs')
    if r.status: return print(n, r.message)
    a = [sp.Rational(Q(float(x)).limit_denominator(10**14)) for x in r.x]
    lag = [sp.Poly(sp.assoc_laguerre(j, sp.Rational(-1, 2), z), z) for j in range(n+1)]
    P = sum((x*p for x, p in zip(a, lag)), sp.Poly(0, z)); H = sum(((-1)**j*a[j]*lag[j] for j in range(n+1)), sp.Poly(0, z))
    lo, hi = sp.Rational(-3928, 1000), sp.Rational(2351, 1000)
    ok = P.eval(lo) > 0 and P.count_roots(lo, None) == 0, H.eval(hi) < 0 and H.count_roots(hi, None) == 0
    val = lambda p, y: np.polyval([float(c) for c in p.all_coeffs()], 2*pi*y)*np.exp(-pi*y)
    h = np.linspace(0, .4999, 400001); h = h[2*h-5/8 < float(hi)/(2*pi)]; gap = (np.minimum(FF(h), 1e3)-val(H, 2*h-5/8)).min()
    vc = val(H, -5/8)-val(H, 3/8); c = val(P, -5/8)-val(P, 3/8)
    print('degree', n, 'signs exact', ok, ' min(F^2 - fhat) on light grid', gap, ' vacuum', vc, ' c_onshell =', c, flush=True)
for n in (7, 9): run(n)
V = lambda t: exp(5*pi*t/8)*(1-exp(-pi*t)); dV = lambda t: 5*pi/8*V(t)+pi*exp(-3*pi*t/8)
best = (0,)
for hs in np.arange(.40, .4999, .002):
    d = hs-5/16; h = np.linspace(0, hs, 4001)[:-1]
    for t in np.linspace(.2, (-.5+sqrt(.25+5*pi**2*d))/(5*pi/4), 60):
        K = ((hs-h)/hs*np.exp(-2*pi*h/t)/FF(h)).max(); K = max(K, 1.007)
        c = sqrt(t)*((2*pi*d/t**2-1/(2*t))*V(t)-dV(t))*t**2/(2*pi*hs)*exp(-5*pi/(8*t))/K
        best = max(best, (c, hs, t, K))
print('one-derivative on-shell: c, h*, t, K =', best)
a = np.array([.022, .07]); g2 = 4*pi*a; print('singlet Regge strength / closed bound (c=.0043), N=3:', 4*g2/3/(.0043*g2**2/2/pi))
ln = lambda m: 1/.118+7/(2*pi)*np.log(m/91.19); print('one-loop alpha_s (nf=6) at 1e4,1e9,1e13,1e16:', [round(1/ln(m), 4) for m in (1e4, 1e9, 1e13, 1e16)])
hs, t = .498, .5; d = hs-5/16; h = np.linspace(0, hs, 2000001)[:-1]; r = (hs-h)/hs*np.exp(-2*pi*h/t)/FF(h)
print('h*=.498, t=.5: max of weight/F^2 =', r.max(), 'at h =', h[r.argmax()], ' second peak', r[h > .25].max(), ' c =', sqrt(t)*((2*pi*d/t**2-1/(2*t))*V(t)-dV(t))*t**2/(2*pi*hs)*exp(-5*pi/(8*t))/1.007)
