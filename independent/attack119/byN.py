"""Which recoil levels N dominate F_2 (gluon + any Y); large-S growth from a sparse level sum. Usage: python byN.py"""
import numpy as np
from incl import terms, kin, dot
from central import level
g, gw = np.polynomial.legendre.leggauss(24)
def F2N(S, N):
    s = 2*S; U = np.log(s)/2+3; u = g*U; tot = 0
    for ui, wi in zip(u, gw*U):
        if ui < 0: continue                    # helicity-summed result is symmetric in t <-> u
        th = 2*np.arctan(np.exp(-ui)); k1, kX, k3, x, y, xX = kin(s, N, np.array([th])); a, b = dot(k1, kX)[0], dot(k3, kX)[0]
        r = sum(level(terms(k1, kX, k3, e1, eX, e3), N, a, b) for e1 in (x, y) for e3 in (x, y) for eX in (xX, y))/4
        tot += 2*wi*np.sin(th)**2*(s-2*N)/2*r/s*(2*a*b/s)**2     # alpha'k^2 = tau ups/(2s), tau = 2a, ups = 2b
    return tot
for S in (100.5,):
    Ns = sorted(set([0, 1, 2, 3, 4, 6, 8, 11, 15, 20, 27, 36, 48, 64, 85]+[int(S*f) for f in (.6, .7, .75, .8, .88, .92, .96)]+[int(S)])); Ns = [n for n in Ns if n <= S]
    f = np.array([F2N(S, n) for n in Ns]); full = np.interp(np.arange(Ns[-1]+1), Ns, f).sum()
    print(f'S={S}: F_2/S = {full/S:.4g} (levels <= {Ns[-1]});  F_2N/S:', [(n, float('%.3g' % (v/S))) for n, v in zip(Ns, f)], flush=True)
