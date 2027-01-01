"""Inclusive density R of a gluon X at 90 degrees and fixed k^2 (summed over all recoiling strings Y) against s: open-string exchange predicts R ~ s f(k^2). Usage: python central.py"""
import numpy as np
from scipy.special import gammaln, gammasgn
from incl import terms, kin, dot, binom
def level(T, N, a0, b0):
    tot = 0; ca = {}
    def H(a, b, c):
        if (a, b, c) not in ca:
            A = a0+a+1+np.arange(0, N+4); B = b0+b+1
            ca[a, b, c] = gammasgn(A)*gammasgn(B)*gammasgn(A+B)*np.exp(gammaln(A)+gammaln(B)-gammaln(A+B)), binom(-b0+c, N+4)
        return ca[a, b, c]
    grp = {}
    for (xa, xb, xc, ya, yb, yc, g, h, f), c in T.items(): grp.setdefault((g, h, f), []).append(((xa, xb, xc), (ya-2, yb, yc), c))
    for (g, h, f), L in grp.items():
        M = N-f-2
        if M < 0: continue
        G, W = binom(float(g), M), binom(float(h), M)
        for m in range(M+1):
            if G[m] == 0: continue
            R = M-m; z = np.zeros(R+1)
            for x, y, c in L:
                bx, gx = H(*x); by, gy = H(*y); z += c*np.convolve(gx[:R+1]*bx[m:m+R+1], gy[:R+1]*by[m:m+R+1])[:R+1]
            tot += G[m]*(W[:R+1]*z[::-1]).sum()
    return tot
def R(s, N):
    k1, kX, k3, x, y, xX = kin(s, N, np.array([np.pi/2])); a, b = dot(k1, kX)[0], dot(k3, kX)[0]
    return sum(level(terms(k1, kX, k3, e1, eX, e3), N, a, b) for e1 in (x, y) for e3 in (x, y) for eX in (xX, y))/4
if __name__ == '__main__':
    from incl import dF
    assert abs(R(20., 6)/dF(20., 6, np.array([np.pi/2]))[0][0]-1) < 1e-8
    for K in (.05, .25, 1.):                  # alpha' k^2; q = sqrt(2K), s - 2N = 2 q sqrt(s)
        prev = None
        for N in (3, 6, 12, 24, 48, 90):
            q = np.sqrt(2*K); rs = q+np.sqrt(q*q+2*N); s = rs*rs; r = R(s, N); S = s/2
            print(f"alpha'k^2={K}: alpha's={S:.1f} R/S={r/S:.4g}", '' if prev is None else 'local exponent of R %.3f' % (np.log(r/prev[1])/np.log(S/prev[0])), flush=True); prev = (S, r)
