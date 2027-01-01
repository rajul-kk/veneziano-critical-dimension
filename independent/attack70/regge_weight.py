"""Exact weight of a pair (n, m) in the loop against the leading-Regge weight that v_q implies. Usage: python -X utf8 regge_weight.py profile S"""
import sys, pickle, numpy as np
from math import lgamma, log, exp, sqrt
P, prof = pickle.load(open(sys.argv[1], 'rb')); S = float(sys.argv[2])
cx, cw = np.polynomial.legendre.leggauss(40); cx, cw = cx[20:], cw[20:]
T = sum(P.values())
def N(n, q): return lgamma(n+2*q)-lgamma(n+1)-lgamma(2*q)
def ratio(n, m):
    """nodes: q2, exact / (S^2 S^(-2q2) Gamma(q2)^2 N_n N_m), weight of the node"""
    a = np.array(prof[n, m]); g = a[:, 1]/cw/(1-cx**2)**3
    r = [log(y)-2*log(S)+2*q*log(S)-2*lgamma(q)-N(n, q)-N(m, q) for q, y in zip(a[:, 0], g)]
    return a[:, 0], np.exp(r), a[:, 1]/a[:, 1].sum()
C = ratio(0, 0)[1][-1]
print('q2_00', ratio(0,0)[0][-3:], 'norm', C)
bad = [0]*4; qm = 0
print(' n m  u=nm/S  q2min  median q2  weighted ln(exact/Regge)  range')
for (n, m), v in sorted(P.items(), key=lambda t: t[0][::-1]):
    q, r, w = ratio(n, m); l = np.log(r/C); o = np.argsort(q); med = q[o][np.searchsorted(np.cumsum(w[o]), .5)]
    d = (w*l).sum()
    for i, t in enumerate((.5, 1, 2, 4)): bad[i] += (w*(l > log(t if t > 1 else 1.5) )).sum()*v if i else (w*(np.abs(l) < log(1.5))).sum()*v
    if m in (0, 1, 2, 3, 4, 5, 6) and (n-m) % 3 == 0: print('%2d %d %6.2f %6.2f %6.2f   %+6.2f   [%+.2f, %+.2f]  share %.4f' % (n, m, n*m/S, q.min(), med, d, l[o][0], l[o][-1], v/T))
print('part of the loop where exact/Regge is within a factor 1.5: %.3f; above 1.5: %.3f, above 2: %.3f, above 4: %.3f' % tuple(b/T for b in bad))
