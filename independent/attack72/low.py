"""c(0) in units alpha' kappa_min^2 from S = 0 up, whole bosonic tower and the two-gluon cut alone (levels of attack66/disc.py). Usage: python -B -X utf8 low.py"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parents[1] / 'attack66'))
import disc
V = disc.pieces('v')
S = [.02, .05, .1, .2, .35, .5, .75, .99, 1.01, 1.25, 1.5, 2, 2.5, 3, 3.5, 4.1, 5, 6, 7, 8, 9.5, 11, 12.5]
f = []
for s in S:
    t, lv, _ = disc.disc(s, V)
    f.append((t / s ** 2, lv[0, 0][0] / s ** 2))
f = np.array(f)
x = np.log(S)
c = f[0] + np.r_[np.zeros((1, 2)), np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(x)[:, None], 0)]     # Im A/S^2 is linear below .02
for a, b, d in zip(S, f, c * 4 * np.pi):
    print('S %6.2f  Im A/S^2 all %.5f, two gluons %.5f;  c(0) all %.3f, two gluons %.3f' % (a, *b, *d))
