"""Does S^2 exp(-2 pi^2 M2/L)/L^((26-d)/2), L = ln S + c0, describe 'every'? One c0 and one constant per (d, M2), S <= 40; and local slopes. Usage: python -X utf8 asym.py"""
import numpy as np
from scipy.optimize import minimize
T = {(25, 2): ([9, 14, 20, 28, 38], [2.6445e-8, 3.2138e-7, 1.2932e-6, 3.6589e-6, 8.0388e-6], [2.6445e-8, 3.1938e-7, 1.1936e-6, 2.7050e-6, 3.9432e-6]),
     (25, 1.2): ([9, 14, 20, 28, 40], [3.7678e-5, 1.0201e-4, 1.9633e-4, 3.3263e-4, 5.3899e-4], [3.7642e-5, 9.8696e-5, 1.7044e-4, 2.3089e-4, 2.5354e-4]),
     (10, 2): ([9, 14, 20, 28, 38], [2.0898e-7, 4.0530e-7, 5.8406e-7, 7.4889e-7, 8.8355e-7], [2.0869e-7, 3.6498e-7, 4.0514e-7, 3.4808e-7, 2.6139e-7]),
     (10, 1.2): ([9, 14, 20, 28, 40], [9.1451e-5, 8.5950e-5, 7.9772e-5, 7.3131e-5, 6.5557e-5], [8.7481e-5, 7.2932e-5, 5.7879e-5, 4.4053e-5, 3.1655e-5])}
for (d, M2), (S, a, t) in T.items():
    l, a, t = np.log(S), np.log(a), np.log(t)
    def res(c, e=1):
        f = -e * 2 * np.pi ** 2 * M2 / (l + c) - (26 - d) / 2 * np.log(l + c)
        r = (a - f)[1:]; return r - r.mean()
    c = min(np.linspace(-1.5, 3, 4501), key=lambda c: (res(c) ** 2).sum())
    c2 = min(np.linspace(-1.5, 9, 4501), key=lambda c: (res(c, 0) ** 2).sum())
    sl = lambda y: np.round(np.diff(y) / np.diff(l), 2)
    print((d, M2), 'with exponential: c0 %.2f max dev %.3f | without: c0 %.2f max dev %.3f' % (c, abs(res(c)).max(), c2, abs(res(c2, 0)).max()),
          '| slopes d ln/d ln S: every/S^2', sl(a), 'two/S^2', sl(t), 'share', sl(t - a), '| exp factor at S=40: %.1e' % np.exp(-2 * np.pi ** 2 * M2 / (np.log(40) + c)))
