"""F_n of pairs gluon + any tower string Y in g1 g3 -> X Y (colour-disjoint disk ordering 1 X 3 Y): exact sum over Y level by level, growth in s. Usage: python incl.py [Smax]"""
import sys
import numpy as np
from functools import lru_cache
from scipy.special import gammaln, gammasgn
# alpha'=1/2 inside: Y has mass^2 2N, S = alpha' s = s/2. monomials: exponents (x, 1-x, 1-xw, y, 1-y, 1-yw, 1-xyw, 1-w, w)
PT = {(1,0):(1,0,0,0,0,0,0,0,1),(2,0):(0,0,0,0,0,0,0,0,1),(3,0):(0,)*9,(4,0):(0,0,0,-1,0,0,0,0,0),(2,1):(0,1,0,0,0,0,0,0,1),(3,1):(0,0,1,0,0,0,0,0,0),
      (4,1):(0,0,0,-1,0,0,1,0,0),(3,2):(0,0,0,0,0,0,0,1,0),(4,2):(0,0,0,-1,0,1,0,0,0),(4,3):(0,0,0,-1,1,0,0,0,0)}
eta = np.array([-1., 1, 1, 1])
dot = lambda a, b: (eta*a*b).sum(-1)
def pf(F):                                    # Wick sum for fermions F = [(point, vec)], ordered left to right
    if not F: yield 1., (0,)*9; return
    p, v = F[0]
    for i in range(1, len(F)):
        q, u = F[i]
        if q == p: continue
        c = dot(v, u)
        if not np.any(c): continue
        e = (0,)*9 if p == 5 else PT[p, q]
        for a, m in pf(F[1:i]+F[i+1:]): yield (-1)**(i-1)*c*a, tuple(x-y for x, y in zip(m, e))
def bos(P, k):                                # bosonic Wick sum for i dX at points P
    if not P: yield 1., (0,)*9; return
    p, v = P[0]
    for q in range(5):
        if q == p: continue
        s, e = (1, PT[p, q]) if p > q else (-1, PT[q, p])
        c = s*dot(v, k[q])
        if np.any(c):
            for a, m in bos(P[1:], k): yield c*a, tuple(x-y for x, y in zip(m, e))
    for i in range(1, len(P)):
        q, u = P[i]; c = dot(v, u); e = PT[max(p, q), min(p, q)]
        if np.any(c):
            for a, m in bos(P[1:i]+P[i+1:], k): yield c*a, tuple(x-2*y for x, y in zip(m, e))
def terms(k1, kX, k3, e1, eX, e3):
    k = {0: k1, 1: kX, 2: k3, 3: -k3, 4: -kX}; E = {1: eX, 2: e3, 3: e3, 4: eX}; out = {}
    for mask in range(16):
        P = [p for j, p in enumerate((4, 3, 2, 1)) if mask >> j & 1]; F = [(5, e1)]
        for p in (4, 3, 2, 1):
            if p not in P: F += [(p, k[p]), (p, E[p])]
        F.append((0, e1)); fs = list(pf(F))
        for a, m in bos([(p, E[p]) for p in P], k):
            for b, n in fs:
                key = tuple(x+y for x, y in zip(m, n)); out[key] = out.get(key, 0)+a*b
    return out
def binom(e, n):                              # coefficients of (1-z)^e, z^0..z^n ; e array
    e = np.asarray(e, float); c = [np.ones_like(e)]
    for j in range(n): c.append(c[-1]*(j-e)/(j+1))
    return np.array(c)
def level(T, N, tau, ups):                    # coefficient of w^N of the integral over x, y
    a0, b0 = tau/2, ups/2; tot = 0
    @lru_cache(None)
    def H(a, b, c):                           # H[m] = int x^{a0+a+m}(1-x)^{b0+b}(1-xw)^{-b0+c}, polynomial in w; returns moments beta table
        A = a0+a+1+np.arange(0, 2*N+3)[:, None]; B = b0+b+1
        be = gammasgn(A)*gammasgn(B)*gammasgn(A+B)*np.exp(gammaln(A)+gammaln(B)-gammaln(A+B)); g = binom(-b0+c, N+2)
        return be, g
    for (xa, xb, xc, ya, yb, yc, g, h, f), c in T.items():
        M = N-(f+2)                           # w^2 from the weights; y^-2 from the conjugate vertex
        if M < 0: continue
        bx, gx = H(xa, xb, xc); by, gy = H(ya-2, yb, yc); G = binom(float(g), M); W = binom(float(h), M)
        W1 = W
        for m in range(M+1):
            if G[m] == 0: continue
            R = M-m; X = gx[:R+1]*bx[m:m+R+1]; Y = gy[:R+1]*by[m:m+R+1]
            for j in range(R+1):
                if W1[j] == 0: continue
                r = R-j; tot = tot+c*G[m]*W1[j]*(X[:r+1]*Y[r::-1]).sum(0)
    return tot
def kin(s, N, th):                            # momenta (incoming k), mostly plus, in the c.m. frame
    E = np.sqrt(s)/2; q = (s-2*N)/(2*np.sqrt(s)); o = np.zeros_like(th); I = o+1
    k1 = np.stack([E*I, o, o, E*I], -1); k3 = np.stack([E*I, o, o, -E*I], -1)
    pX = np.stack([q*I, q*np.sin(th), o, q*np.cos(th)], -1)
    x, y = np.stack([o, I, o, o], -1), np.stack([o, o, I, o], -1); xX = np.stack([o, np.cos(th), o, -np.sin(th)], -1)
    return k1, -pX, k3, x, y, xX
def dF(s, N, z):                              # sum over polarisations of |A|^2 at c = cos th, th array
    k1, kX, k3, x, y, xX = kin(s, N, z); tau = 2*dot(k1, kX); ups = 2*dot(k3, kX); r = 0
    for e1 in (x, y):
        for e3 in (x, y):
            for eX in (xX, y): r = r+level(terms(k1, kX, k3, e1, eX, e3), N, tau, ups)
    return r/4, tau, ups
if __name__ == '__main__':
    g0 = np.polynomial.legendre.leggauss(28); th = np.array([.7, 1.3]); k1, kX, k3, x, y, xX = kin(9.7, 2, th)
    a = level(terms(k1, kX, k3, x, xX, y+x), 2, 2*dot(k1, kX), 2*dot(k3, kX)); b = level(terms(k1, kX, k3, x, xX+.37*kX, x+y-.6*k3), 2, 2*dot(k1, kX), 2*dot(k3, kX))
    print('gauge invariance at level 2:', a, b)
    r, tau, ups = dF(9.7, 0, th); from scipy.special import gamma as Ga
    F = Ga(1+tau/2)*Ga(1+ups/2)/Ga(1+(tau+ups)/2)           # colour-ordered 4-gluon tree ~ F * YM, sum_hel |YM|^2 ~ (s^4+t^4+u^4)/(t u)^2
    print('level 0 against F^2 YM^2 (ratio constant):', r/(F**2*(9.7**4+tau**4+ups**4)/(tau*ups)**2))
    S = 12.5; c, cw = np.polynomial.legendre.leggauss(400); T, U = S*(1-c)/2, S*(1+c)/2          # level 0 of F_2, plain integral over cos(theta)
    F = Ga(1+T)*Ga(1+U)/Ga(1+S); ref = (cw*.25*F**2*(S**4+T**4+U**4)/S**2).sum()
    u = g0[0]*6.5; th = 2*np.arctan(np.exp(u)); r, tau, ups = dF(2*S, 0, th)
    print('level 0 of F_2, rapidity against cos(theta) integral:', (g0[1]*6.5*np.sin(th)**2*S*r/(2*S)*(tau*ups/(4*S))**2).sum()/ref)
    Smax = int(sys.argv[1]) if len(sys.argv) > 1 else 24
    g, gw = np.polynomial.legendre.leggauss(28)
    Ss = [s for s in (6.5, 12.5, 18.5, 24.5, 34.5, 48.5) if s <= Smax+1]; res = {}; prev = None
    for S in Ss:
        s = 2*S; tot = np.zeros(3); big = 0; mn = 1e9
        for N in range(int(S)+1):
            u = g*6.5; th = 2*np.arctan(np.exp(u)); w = gw*6.5*np.sin(th)**2    # dcos(th); rapidity variable resolves the small-angle region
            r, tau, ups = dF(s, N, th); k2 = tau*ups/s; dt = w*(s-2*N)/2*r/s; mn = min(mn, (r/abs(r).max()).min())
            tot += [(dt*(k2/2)**n).sum() for n in (2, 3, 4)]; big += (dt*(k2/2)**4*(k2/2 > S/8)).sum()
        e = '' if prev is None else ' local exponents %s' % np.round(np.log(tot/prev[1])/np.log(S/prev[0]), 3)
        print(f'S={S}: F_2,F_3,F_4 (gluon + any Y) = {tot},{e} share of F_4 from k^2 > S/8: {big/tot[2]:.1e}, min/max |A|^2 {mn:.0e}', flush=True); prev = (S, tot)
