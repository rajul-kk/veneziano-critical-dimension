"""Is the five-point code behind lift.py reliable at large z? Direct quadrature against it, positive axis, kinematics of lift.py. Usage: python -X utf8 check5.py"""
import os, sys
import mpmath as mp
import numpy as np
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path[:0] = [os.path.join(B, 'attack110'), os.path.join(B, '..', 'multiparticle')]
from five import Z, FIX, pairs, k
from lift import kin
from fall6 import X, Xc, WX
mp.mp.dps = 25


def quad(o, s):
    """|Z(o)| with the factor PT(12345), valid when the shifted planar invariants are positive"""
    s = {a: float(mp.re(b)) for a, b in s.items()}
    for p in pairs(FIX): s[k(*p)] -= 1
    for p in pairs(o): s[k(*p)] += 1
    a, b, c, d, e = p = [s[k(*q)] for q in pairs(o)]
    if min(p) <= 0: return p, float('nan')
    f = np.exp((a - 1) * np.log(X)[:, None] + (d - 1) * np.log(X)[None, :] + (b - 1) * np.log(Xc)[:, None] + (c - 1) * np.log(Xc)[None, :]
               + (e - b - c) * np.log(Xc[:, None] + X[:, None] * Xc[None, :]))
    return p, (f * WX[:, None] * WX[None, :]).sum()


R = (8.82, 17.82, 40.37, 80.37, 160.37)
for o, s14 in (((1, 2, 3, 4, 5), -1.2), ((2, 1, 3, 4, 5), -.29), ((2, 3, 1, 4, 5), -.29), ((2, 3, 4, 1, 5), .4)):
    L = []
    print(o, 's14 =', s14)
    for z in R:
        s = kin(z, s14=s14)
        p, q = quad(o, s); L.append(q)
        print('   z=%6.2f quadrature %.6e  five.Z %.6e' % (z, q, abs(Z(o, s))))
    print('   local powers from quadrature', np.round(np.diff(np.log(L)) / np.diff(np.log(R)), 2))
