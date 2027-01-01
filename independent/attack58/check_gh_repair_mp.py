"""High-precision version of check_gh_repair.py. Usage: check_gh_repair_mp.py RHO THETA LEVEL ..."""
import sys
import mpmath as mp
from scipy.special import roots_legendre
mp.mp.dps = 80
def jac(Jm, a, b, x):
    P = [mp.mpf(1), (a+1)+(a+b+2)*(x-1)/2]
    for n in range(2, Jm+1):
        c = 2*n+a+b
        P.append(((c-1)*(c*(c-2)*x+a*a-b*b)*P[-1]-2*(n+a-1)*(n+b-1)*c*P[-2])/(2*n*(n+a+b)*(c-2)))
    return P
def level(m, rho, th):
    n = 2*m+4; Jm = 2*m+1; T = [[mp.mpf(0)]*5 for _ in range(Jm+1)]
    for x in roots_legendre(n)[0]:
        x = mp.mpf(float(x))
        for _ in range(4):
            P = jac(n, 0, 0, x); dp = n*(x*P[n]-P[n-1])/(x*x-1); x -= P[n]/dp
        P = jac(n, 0, 0, x); dp = n*(x*P[n]-P[n-1])/(x*x-1); w = 2/((1-x*x)*dp*dp)
        t = m*(x-1)/2; u = -m-t; p = mp.mpf(1)
        for k in range(1, m): p *= ((t+k)/k)**2
        g = p*t*u/m; y = lambda z: 1/(z*(z+1))
        f = [4*p*(t-u)/m**2-g*(y(t)-y(u)), p*mp.sqrt(t*u/mp.mpf(m)**3), g*(-u)/(t*u), g/(1+t), g*(-m*u)/((1+m)*(1+t)*(1+u))]
        j11, j02, j20 = jac(Jm, 1, 1, x), jac(Jm, 0, 2, x), jac(Jm, 2, 0, x)
        for J in range(1, Jm+1):
            d = [P[J], mp.sqrt(mp.mpf(J+1)/J)*mp.sqrt(1-x*x)/2*j11[J-1], (1+x)/2*j02[J-1], (1-x)/2*j20[J-1], (1+x)/2*j02[J-1]]
            for i in range(5): T[J][i] += (2*J+1)*w*f[i]*d[i]/2
    low = (mp.inf,)
    for J in range(1, 2*m):
        a, b, e, o, de = T[J]; E = e+th*de
        v = [E-o] + ([E+o-rho*16*b*b/a, a] if J % 2 else [E+o])
        low = min(low, (min(q/e if i < 2 else mp.sign(q) for i, q in enumerate(v)), J))
    return mp.nstr(low[0], 6), low[1], mp.nstr(max(abs(q) for q in T[2*m])/T[1][2], 3)
rho, th = mp.mpf(sys.argv[1]), mp.mpf(sys.argv[2])
for m in map(int, sys.argv[3:]): print("level", m, "least margin / e_J, spin, leakage above top spin:", level(m, rho, th), flush=True)
