"""Share of the towers at fixed loop length: background-field series against the closed form in K(k). Usage: python -X utf8 share.py"""
import numpy as np
from math import pi
from scipy.special import ellipk
from scipy.integrate import quad

n = np.arange(1, 400)


def series(w, nu):
    """(perpendicular, parallel) t^2 share of theta_nu sector, nu = 3, 4, from the twisted annulus, closed nome q."""
    q, sg = np.exp(-pi * w), 1 if nu == 4 else -1
    o, e = q ** (2 * n - 1.), q ** (2. * n)
    a, b = 4 * o / (1 - sg * o) ** 2 * sg, 4 * e / (1 - e) ** 2       # ln h = sum ln(1 + a s^2) - sum ln(1 + b s^2), s = sin(pi eps)
    L1, L2 = a.sum() - b.sum(), (b * b - a * a).sum() / 2
    pref = np.prod(((1 - sg * o) / (1 - e)) ** 8) / q
    return sg * pref * (L1 - 2 * L2) / 8, sg * pref * (L1 - 2 * L1 ** 2 - 4 * L2) / 8


def closed(w):
    """Fermion share (perpendicular, parallel): x = k^2 at closed nome q = exp(-pi w), y = (pi/2K)^2."""
    if w > 6:
        return .5, .5
    q = np.exp(-pi * w)
    th2, th3 = 2 * (q ** ((n - .5) ** 2)).sum(), 1 + 2 * (q ** (n ** 2.)).sum()
    x, y = (th2 / th3) ** 4, th3 ** -4
    assert w < .3 or abs(y - (pi / 2 / ellipk(x)) ** 2) < 1e-9
    return ((-1 + 16 * x - x * x + 5 * (1 + x) * y - 4 * y * y) / 45 / x,
            (-7 + 22 * x - 7 * x * x + 5 * (1 + x) * y + 2 * y * y) / 45 / x)


if __name__ == '__main__':
    print('  w     f_v perp (closed form)  f_s series-closed (perp, par)   f_v par')
    for w in (.11, .206, .449, .98, 1.566, 2.503, 4):
        s, c = series(w, 4), closed(w)
        print('%6.3f   %.5f   %.0e %.0e   %.5f' % (w, 1 - c[0], abs(s[0] - c[0]), abs(s[1] - c[1]), 1 - c[1]))
    x = np.concatenate([np.geomspace(1e-3, .5, 4000), 1 - np.geomspace(1e-14, .5, 4000)])
    y = (pi / 2 / ellipk(x)) ** 2
    perp, par = (-1 + 16 * x - x * x + 5 * (1 + x) * y - 4 * y * y) / 45 / x, (-7 + 22 * x - 7 * x * x + 5 * (1 + x) * y + 2 * y * y) / 45 / x
    print('f_s perp in (%.5f, %.5f), 14/45 = %.5f;  par in (%.5f, %.5f), 8/45 = %.5f' % (perp.min(), perp.max(), 14 / 45, par.min(), par.max(), 8 / 45))
    for y2 in (.01, .1, 1, 5.92, 10, 100):
        r = [quad(lambda v: v * np.exp(-v) * (1 - (closed(max(y2 / (2 * pi * v), .02))[i])), 1e-9, 40, limit=300, epsrel=1e-6)[0] for i in (0, 1)]
        print("y^2/alpha' %6g   r perp %.4f  par %.4f" % (y2, *r))
