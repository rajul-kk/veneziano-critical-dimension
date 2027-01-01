"""Pair contributions at one S, 'two' only (and optional every). Usage: python -X utf8 two_only.py d M2 S na nx full(0/1)"""
import sys, time
import numpy as np
from math import sqrt
from scipy.special import roots_jacobi
sys.path.insert(0, '../../tendim')
import shortcut as sc
d, sc.M2, S, na, nx, full = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
t0 = time.time()
if not full: sc.every = lambda *a: 0.
r = sc.loop(S, d, na, nx, bool(full))
P = np.array(list(r)); V = np.array(list(r.values()))
for i, name in ((0, 'every'), (1, 'two')):
    if V[:, i].sum() == 0: continue
    p = V[:, i] / V[:, i].sum(); s = P.sum(1)
    q = np.array([V[s == k, i].sum() for k in range(s.max() + 1)])
    print('d %d M2 %.1f S %.0f %s/S^2 %.6e  mean n %.2f m %.2f n+m %.2f  max n %d; share by n+m:' % (d, sc.M2, S, name, V[:, i].sum() / S ** 2, p @ P[:, 0], p @ P[:, 1], p @ s, P.max()), *('%.3f' % x for x in (q / q.sum())[:12]))
print('time %.0f' % (time.time() - t0))
