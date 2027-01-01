"""Checks for SHEET.md: gluons on separated four-dimensional sheets. Usage: python -X utf8 sheet.py"""
import numpy as np
from math import pi
from scipy.integrate import quad
from scipy.special import betaln, ellipk, gamma as G


def theta(n, z, q):
    """Jacobi theta functions, z in units of pi, nome q."""
    k = np.arange(16)
    if n < 3:
        return sum(2 * q ** ((j + .5) ** 2) * ((-1) ** j * np.sin((2 * j + 1) * pi * z) if n == 1 else np.cos((2 * j + 1) * pi * z)) for j in k)
    return 1 + sum(2 * (-1) ** (j * (n == 4)) * q ** (j * j) * np.cos(2 * j * pi * z) for j in k[1:])


def towers(w, N=48):
    """Coefficient of t^2 at P = 0 from the boson tower and from one fermion tower; loop length T = 2 pi alpha'/w; their sum should be 1."""
    q, n = np.exp(-pi * w), np.arange(1, 200)
    i12, i34, i = np.ix_(*3 * [2 * np.arange(N) + 1])            # positions in units of 1/(2N); all functions tabulated once
    pos = [i + i12 - i34, i, i + i12, i - i34]                   # 13, 24, 14, 23
    grid = np.arange(4 * N) / (2 * N)
    on = lambda table, p: table[p % (4 * N)]
    th = {n: theta(n, grid, q) for n in (1, 2, 3, 4)}
    t4 = [on(th[4], p) for p in pos]
    L = np.log(t4[0] * t4[1] / (t4[2] * t4[3]))
    t1p = 2 * q ** .25 * np.prod((1 - q ** (2 * n)) ** 3)
    x = grid[1:2 * N:2]
    P = 1 / np.sin(pi * x) ** 2 - 8 * sum(k * q ** (2 * k) / (1 - q ** (2 * k)) * np.cos(2 * pi * k * x) for k in range(1, 100))
    PP, t1 = P[:, None, None] * P[:, None] * L ** 2 / 2, on(th[1], i12) * on(th[1], i34)
    eta12 = q * np.prod((1 - q ** (2 * n)) ** 12)

    def structure(nu):
        zero, top = theta(nu, 0., q), [on(th[{2: 3, 3: 2, 4: 1}[nu]], p) / t for p, t in zip(pos, t4)]
        same = on(th[nu], i12) * on(th[nu], i34) / t1
        cross = (1 if nu == 4 else -1) * (top[2] * top[3] - top[0] * top[1])
        return zero ** 4 / eta12 * (PP + same * cross * (t1p / zero) ** 4).mean()
    g = {nu: structure(nu) for nu in (2, 3, 4)}
    return (g[3] - g[2]) / 32, -g[4] / 32


def closed_form(w):
    """Share of the fermion tower from elliptic integrals (independent/attack67)."""
    q = np.exp(-pi * w)
    x = (theta(2, 0., q) / theta(3, 0., q)) ** 4
    Y = (pi / 2 / ellipk(x)) ** 2
    return (-1 + 16 * x - x * x + 5 * (1 + x) * Y - 4 * Y * Y) / (45 * x)


def lightest(m2):
    """Share of the lightest pair of stretched multiplets in the full 1/(16 pi^2 m^4), with the string trees; m2 = alpha' m^2."""
    def im(t):
        b = (1 - 4 * m2 / t) ** .5
        return b * t * t / (32 * pi) * quad(lambda c: np.exp(2 * betaln(t / 2 * (1 - b * c), t / 2 * (1 + b * c))), -1, 1)[0]
    return 2 / pi * quad(lambda v: im(4 * m2 / v) * v / (16 * m2 * m2), 0, 1)[0] * 16 * pi ** 2 * m2 ** 2


def forward_sum_rule():
    """(2/pi) int Im A/t^3 from pairs of massive multiplets, times 16 pi^2 m^4/g^4; should be 1."""
    def im(t):
        b2 = 1 - 4 / t
        return b2 ** .5 / (32 * pi) * quad(lambda c: 16 / (1 - b2 * c * c) ** 2, -1, 1)[0]
    return 2 / pi * quad(lambda v: im(4 / v) * v / 16, 0, 1)[0] * 16 * pi ** 2


def tree(e=.01):
    """t^2 coefficient of the tree amplitude of four gluons on one sheet, over g^2 alpha'^2, forward limit; should be pi^2."""
    s, t = e, 1e-4 * e
    u = -s - t
    A = lambda a, b: G(-a) * G(-b) / G(1 - a - b)
    return -2 * (A(s, t) + A(t, u) + A(u, s))


if __name__ == '__main__':
    ws = np.geomspace(.11, 4, 24)
    f = np.array([towers(w) for w in ws])
    print('w, boson tower, fermion tower, sum')
    for w, (v, s) in zip(ws, f):
        print('  %.3f  %.5f  %.5f  %.6f' % (w, v, s, v + s))
    print('finer grid at w = .11, .2:', *('%.5f' % towers(w, 72)[0] for w in (.11, .2)), ' field theory limit 248/360 = %.5f' % (248 / 360))
    print('closed form against the averages, largest difference: %.1e' % max(abs(closed_form(w) - s) for w, (v, s) in zip(ws, f)))
    print('share of the lightest pair at y^2 = .04, 4, 20, 79 alpha:', *('%.2e' % lightest(y2 / 4 / pi ** 2) for y2 in (.04, 4, 20, 79)))
    print('forward sum rule with massive multiplets: %.6f' % forward_sum_rule())
    print('tree on one sheet / pi^2: %.6f' % (tree() / pi ** 2))
    share = lambda x: np.interp(np.log(x), np.log(ws), f[:, 0], left=248 / 360)
    for y2 in (.01, .1, 1, 10, 100, 1000):                       # y^2 / alpha'
        r = quad(lambda x: x * np.exp(-x) * share(y2 / (2 * pi * x)), 1e-9, 40, limit=400, epsrel=1e-6)[0]
        print('y^2/alpha\' = %6g  bound / value of the full multiplet: %.4f' % (y2, r))
