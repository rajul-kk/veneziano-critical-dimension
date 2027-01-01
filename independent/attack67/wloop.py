"""27/40, 5/360, 29/40 from Feynman trees: gluon + gluon -> massive pairs, forward sum rule in d = 4. Usage: python -X utf8 wloop.py"""
import numpy as np
from math import pi
eta = np.diag([-1.] + [1.] * 9)
dot = lambda a, b: a @ eta @ b


def bracket(k1, a, k2, b):                      # cubic vertex, two legs in, current out
    return dot(k2, a) * b - dot(k1, b) * a + .5 * dot(a, b) * (k1 - k2)


def tree(legs):                                 # colour-ordered four-point amplitude, Berends-Giele
    (k1, a), (k2, b), (k3, c), (k4, d) = legs
    J = lambda p, x, q, y: bracket(p, x, q, y) / (dot(p + q, p + q) / 2)
    quart = dot(a, c) * b - .5 * dot(a, b) * c - .5 * dot(b, c) * a
    return dot(d, bracket(k1 + k2, J(k1, a, k2, b), k3, c) + bracket(k1, a, k2 + k3, J(k2, b, k3, c)) + quart)


def im(t, e4, pols, m=1.):
    """Im A for unit-charge loop; momentum m along direction 4."""
    E = t ** .5 / 2
    p = (E * E - m * m) ** .5
    vec = lambda *x: np.array(list(x) + [0.] * (10 - len(x)))
    k1, k4, e1 = vec(E, 0, 0, E), vec(E, 0, 0, -E), vec(0, 1.)
    x, w = np.polynomial.legendre.leggauss(16)
    tot, beta = 0, p / E
    top = np.arctanh(beta)                      # beta cos = tanh(eta) resolves the forward peak
    for c, wc in zip(np.tanh(top * x) / beta, w * top / beta / np.cosh(top * x) ** 2):
        for phi in np.arange(6) * pi / 3:
            s = (1 - c * c) ** .5
            nh = np.array([s * np.cos(phi), s * np.sin(phi), c])
            X, Y = -vec(E, *(p * nh), m), -vec(E, *(-p * nh), -m)
            u = np.array([c * np.cos(phi), c * np.sin(phi), -s]); v = np.array([-np.sin(phi), np.cos(phi), 0])
            def basis(sg):
                out = [vec(0, *u), vec(0, *v), vec(p, *(sg * E * nh), 0) / m]
                # massive vector: polarisation orthogonal to the five-momentum, gauge equivalent to the 4d longitudinal one
                out[2] = vec(p / m, *(sg * E * nh / m), 0)
                return out
            if pols == 'W':
                bx, by = basis(1), basis(-1)
            else:
                bx = by = [np.eye(10)[i] for i in range(5, 10)]
            tot += wc / 6 * sum(tree([(k1, e1), (X, ex), (k4, e4), (Y, ey)]) ** 2 for ex in bx for ey in by)
    return (p / E) / (32 * pi) * tot


if __name__ == '__main__':
    e = {'perpendicular': np.eye(10)[2], 'parallel': np.eye(10)[1]}
    x, w = np.polynomial.legendre.leggauss(24)
    for name, e4 in e.items():
        for pols in ('W', 'scalars'):
            r = 0
            for b, wb in zip((x + 1) / 2, w / 2):
                t = 4 / (1 - b * b)
                r += wb * 8 * b / (1 - b * b) ** 2 * im(t, e4, pols) / t ** 3
            print('%-14s %-8s 360 x share = %.3f' % (name, pols, 360 * r * 2 / pi * 16 * pi ** 2))
