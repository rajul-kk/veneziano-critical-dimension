"""Tail of the level sums: Im A/S^2 fitted by c/(ln S + b)^3, the cut from six transverse directions. Usage: python -X utf8 tail4.py"""
import numpy as np
from math import pi
from scipy.optimize import curve_fit
import levels4 as L
from share import closed
from scipy.integrate import quad

V, VS, m2 = L.D.pieces('v'), L.D.pieces('vs'), .15
S = np.array([4, 5, 6, 7, 8, 9, 10, 11, 12.]) + .3
im = np.array([[sum(L.cut(s, I, m2).values()) / s ** 2 for I in (V, VS)] for s in S]) * 32 * pi * m2 ** 2
r = quad(lambda v: v * np.exp(-v) * (1 - closed(2 * pi * m2 / v)[0]), 1e-9, 40, limit=300)[0]
for name, y, part, want in zip(('v', 'v+s'), im.T, (.4505, .7164), (r, 1)):
    for lo in (0, 3):
        p, _ = curve_fit(lambda s, c, b: c / (np.log(s) + b) ** 3, S[lo:], y[lo:], p0=(1, 1), maxfev=20000)
        print('%-4s fit from S = %.1f: b %.2f  part + tail = %.3f  expected %.3f' % (name, S[lo], p[1], part + p[0] / 2 / (np.log(12) + p[1]) ** 2, want))
print('ratio v/(v+s):', np.round(im[:, 0] / im[:, 1], 3))
