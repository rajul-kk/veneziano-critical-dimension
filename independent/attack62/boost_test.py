"""Does the tree four-gluon operator commute with the free conformal generators? python boost_test.py"""
import sys, itertools
from math import sqrt
sys.argv = ['x', '6']
import numpy as np
import ym_pairs as y

deg1 = np.where(y.sk == 3)[0]
def P1(a):
    """Free P_mu = a^+ b^+ on one gluon, level a -> a + sign(a); normalised, sign left free."""
    b = a + np.sign(a); k = abs(a); h = np.sign(a)
    X = np.array([(y.modes[y.lab == b].conj().reshape(-1, 3 * len(y.W)) * y.W3) @ (y.modes[y.lab == a] * y.scal[m]).reshape(-1, 3 * len(y.W)).T for m in deg1])
    return X * sqrt((k * k - 1) * k * (k + 2) / (abs(X) ** 2).sum())        # (2j+1)(2j'+1)(2j+2)(2j'+2), 2j=k-2, 2j'=k

def P2(E, h, sg):
    """P_mu on pairs of helicities h: block E -> block E+1."""
    ins = [(h[0] * k, h[1] * (E - k)) for k in range(2, E - 1)]; outs = [(h[0] * k, h[1] * (E + 1 - k)) for k in range(2, E)]
    n = lambda a: a * a - 1
    R = []
    for m in range(4):
        R.append(np.block([[np.kron(sg[a] * PP[a][m], np.eye(n(b))) if (c, d) == (a + np.sign(a), b) else
                            np.kron(np.eye(n(a)), sg[b] * PP[b][m]) if (c, d) == (a, b + np.sign(b)) else np.zeros((n(c) * n(d), n(a) * n(b)))
                            for a, b in ins] for c, d in outs]))
    return R

PP = {h * k: P1(h * k) for h in (1, -1) for k in (2, 3)}
one = lambda ins: np.diag(np.concatenate([np.full((a * a - 1) * (b * b - 1), y.c1(abs(a)) + y.c1(abs(b))) for a, b in ins]))
for h in ((1, 1), (1, -1)):
    B = {E: y.block(E, h, h)[:2] for E in (4, 5, 6)}
    best = None
    for s in itertools.product((1, -1), repeat=4):
        sg = dict(zip((2, 3, -2, -3), s)); d0 = d1 = nrm = 0
        for E in (4, 5):
            for P in P2(E, h, sg):
                M0, i0 = B[E]; M1, i1 = B[E + 1]
                d0 = max(d0, abs((M1 - one(i1)) @ P - P @ (M0 - one(i0))).max()); d1 = max(d1, abs(M1 @ P - P @ M0).max())
        if best is None or d0 < best[0]: best = (d0, d1)
    print("helicities", h, "max |[E, P]| = %.1e (one-body terms removed);  max |[E + c + c, P]| = %.3f (the tree amplitude itself)" % best)
    M4, M5 = B[4][0], B[5][0]
    if h == (1, 1): print("  tree value on tr F+F+ (E=4, spin 0):", np.linalg.eigvalsh(M4)[0], " on its descendants d_mu tr F+F+ (E=5):", np.linalg.eigvalsh(M5)[:4])
