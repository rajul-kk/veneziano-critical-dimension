"""Exact kept part of pairs in the bosonic loop (tendim/shortcut.py) against the product g_n(q^2) g_m(q^2) of the leading-Regge state. Usage: python -X utf8 toy_loop.py d M2 S [largest lower level]"""
import sys, os, numpy as np, mpmath as mp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tendim'))
import shortcut as sc
from scipy.special import roots_jacobi
from scipy.interpolate import CubicSpline
d, M2, S = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]); sc.M2 = M2; mmax = int(sys.argv[4]) if len(sys.argv) > 4 else 99
sys.argv = ['', str(d), '', 'lam', '1']
import toy_g as t; import gmpy2
R = t.R
def g(n, qs):
    """as toy_g.run, with the sheet distance: c = aa string, d = ab string, 1 next to c"""
    t.setp(140+12*n); m2 = R(repr(M2)); M = gmpy2.sqrt(n-1+m2); Ec = (n-1)/(2*M); kap = gmpy2.sqrt(Ec*Ec+1); a = d/2-1
    x, wx = t.quad(n+2, a); y, wy = t.quad(n+2, a-.5); G = x*0+1; E = 2*(Ec*Ec-kap*kap*x)
    for k in range(n): G = G*(k-E)/(k+1)
    # residue sign (-1)^n fixed by positivity of c_n
    C = t.geg(n, R(a), x); C1 = t.geg(n, R(a), R(1)); c = [(wx*G*C[l]).sum()/C1[l] for l in range(n+1)]
    if c[n] < 0: c = [-u for u in c]
    cm = max(c); sx = np.array([gmpy2.sqrt(1-u*u) for u in x], dtype=object); H = [[h*sx**k for h in t.geg(n-k, R(a+k), x)] for k in range(n+1)]
    Cy = t.geg(n, R(a-.5), y); ny = [(wy*u*u).sum() for u in Cy]; out = []
    for q2 in qs:
        q2 = R(repr(float(q2))); q = gmpy2.sqrt(q2); J = 1-q2-m2; a0 = (n+m2-q2)/(2*M)
        F = 2*(-(M-a0)*Ec-kap*(a0*x[:, None]+q*np.outer(sx, y))); Kc = ((Ec-kap*x)/M)[:, None]*np.ones_like(y)[None, :]
        A = [F*0+1]; B = [F*0+1]
        for k in range(1, n+1): A.append(-A[-1]*(-F-k+1)/k); B.append(-B[-1]*Kc*(J-k+1)/k)
        f = sum(A[k]*B[n-k] for k in range(n+1)); fl = [R(0)]*(n+1)
        for k in range(n+1):
            fk = f@(wy*Cy[k])
            for i, h in enumerate(H[k]): fl[k+i] += (wx*h*fk).sum()**2/((wx*h*h).sum()*ny[k])
        N = R(1)
        for k in range(n): N = N*(2*(q2+m2)+k)/(k+1)
        out.append(float(sum(u/v for u, v in zip(fl, c) if abs(v) > cm*R(2)**(-60-6*n))/N))
    return out
if __name__ == '__main__':
    pairs = [(n, m) for n in range(200) for m in range(min(n, mmax)+1) if (n-1+M2)**.5+(m-1+M2)**.5 < S**.5]
    N, M = max(p[0] for p in pairs), max(p[1] for p in pairs); K = N+M+3; mp.mp.prec = sc.BITS
    print('pairs', len(pairs), 'N', N, 'M', M, flush=True)
    grid = np.concatenate([[1e-3], np.geomspace(.03, 60, 14)]); spl = {n: CubicSpline(np.log(grid), g(n, grid)) for n in range(1, N+1)}; spl[0] = lambda x: x*0+1
    print('g at q2=1:', ' '.join('%d:%.4f' % (n, spl[n](0.)) for n in range(1, N+1)), flush=True); mp.mp.prec = sc.BITS
    L, tr = sc.lagrange(K), sc.trace(int(S), N, M, K); x, w = roots_jacobi(24, (d-4)/2, (d-4)/2); x, w = x[12:], w[12:]; H = {}; tot = np.zeros(3)
    print(' n m  nm/S  <q2>  exact  Regge product')
    for n, m in pairs:
        for q in (n, m): H.setdefault(q, sc.harmonics(q, d))
        r = np.zeros(4); k = sc.kin(S, n, m, 0.)[-1]
        for c, wt in zip(x, w):
            p1, p4, X, Y, _ = sc.kin(S, n, m, c); q2 = min(1-(n-1+M2)+2*sc.dot(p, X) for p in (p1, p4)); e = sc.every(S, n, m, c, tr, L)
            l = np.log(max(q2, 1e-3)); r += wt*np.array([e, sc.two(S, n, m, c, d, H), e*spl[n](l)*spl[m](l), e*q2])
        ph = (1+(n > m))*k**(d-3)/S**.5; tot += ph*r[:3]
        print('%2d %2d %6.2f %6.2f  %.4f  %.4f  share %.4g' % (n, m, n*m/S, r[3]/r[0], r[1]/r[0], r[2]/r[0], ph*r[0]/S**2), flush=True)
    print('S', S, 'share two exact %.4f Regge product %.4f' % (tot[1]/tot[0], tot[2]/tot[0]))
