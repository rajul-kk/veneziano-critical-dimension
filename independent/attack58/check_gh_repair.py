"""Corollary 60 / Prop 51(c): can gh->gh be repaired with the gg-gh couplings that five gluons imply? Member units M=1. Usage: check_gh_repair.py"""
import numpy as np
from scipy.special import eval_jacobi, roots_legendre
N = 4

def data(m):
    x, w = roots_legendre(2*m+12); t = m*(x-1)/2; u = -m-t
    p = np.prod([((t+k)/k)**2 for k in range(1, m)], axis=0) if m > 1 else 1+0*t
    y = lambda z: 1/(z*(z+1)); g = p*t*u/m
    gg = N*p*(t-u)/m**2 - p*t*u/m*(y(t)-y(u))
    gh = p*np.sqrt(t*u/m**3)
    E = g*(-m*u)/(m*t*u)                       # H = 1/(stu)
    O = g*t/(t*(1+t))                          # H2 = 1/(t(1+t)), lambda = 1
    dE = g*(-m*u)/((1+m)*(1+t)*(1+u))          # H deformation 1/((1+s)(1+t)(1+u)): no massless pole
    out = []
    for J in range(1, 2*m+3):
        d00 = eval_jacobi(J, 0, 0, x)
        d10 = np.sqrt((J+1)/J)*np.sqrt(1-x*x)/2*eval_jacobi(J-1, 1, 1, x)
        d11 = (1+x)/2*eval_jacobi(J-1, 0, 2, x); d1m = (1-x)/2*eval_jacobi(J-1, 2, 0, x)
        c = lambda f, d: (2*J+1)/2*(w*f*d).sum()
        out.append((c(gg, d00), c(gh, d10), c(E, d11), c(O, d1m), c(dE, d11)))
    return np.array(out)

LV = list(range(1, 31))
D = {m: data(m) for m in LV}
# normalisations: sign of O and size of gh^2 from uniqueness of the top state (spin 2m-1)
tops = []
for m in LV:
    a, b, e, o, de = D[m][2*m-2]
    tops.append((a*(e+abs(o))/b**2, o/e, de/e*(m+1)/m))
tops = np.array(tops); print("top: a(e+|o|)/b^2, o/e, (de/e)(m+1)/m\n", tops[[0, 1, 2, 9, 29]])
B2 = tops[0, 0]; sg = np.sign(tops[0, 1])
print("spins above 2m-1 vanish:", max(np.abs(D[m][2*m-1:]).max()/np.abs(D[m]).max() for m in LV))

def worst(rho, th):
    lo = (9, None)
    for m in LV:
        for J in range(1, 2*m):
            a, b, e, o, de = D[m][J-1]; o *= sg; E = e+th*de
            vals = [((E-o)/e, 'minus')]
            if J % 2: vals += [(((E+o)-rho*B2*b*b/a)/e, 'adj det')]
            else: vals += [((E+o)/e, 'plus')]
            for v, n in vals: lo = min(lo, (v, (m, J, n)))
    return lo
for rho in (1.0, 1.05, 1.2, 1.5, 2.0):
    for f in (0, 4.0, 4.4): print("rho", rho, "theta", f*(rho-1), "least (normalised) margin %.2e at %s" % worst(rho, f*(rho-1)))
for m in (1, 2, 5, 10, 20, 30):
    d = D[m][:2*m-1]; J = np.arange(1, 2*m)
    need = sum(B2*r[1]**2/r[0] for r in d[::2]); print("m", m, "share of forward gh->gh residue forced by gg couplings", need/(d[:, 2].sum()))
