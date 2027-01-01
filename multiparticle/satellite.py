"""Checks behind Proposition 45: dressed contact terms beat the growth bound."""
import math

import numpy as np
from mpmath import exp, log, loggamma, mp, mpc, mpf

mp.dps = 25


def J4(s, t, N):
    """Four-point dressing: integral of u^(s+N-1) (1-u)^(t+N-1)."""
    return exp(loggamma(s + N) + loggamma(t + N) - loggamma(s + t + 2 * N))


def J5(X, N):
    """Five-point dressing, X = (X13, X14, X24, X25, X35): the disk integral with every planar X raised by N (real X)."""
    a, b, c, d, e = (x + N for x in X)
    x, w = np.polynomial.legendre.leggauss(400)
    x, w = (x + 1) / 2, w / 2
    u = x ** 4
    wu = 4 * x ** 3 * w
    U, Y = np.meshgrid(u, x, indexing="ij")
    f = (a - 1) * np.log(U) + (c - 1) * np.log1p(-U) + (b - 1) * np.log(Y) + (e - 1) * np.log1p(-Y) + (d - c - e) * np.log1p(-U * Y)
    return wu @ np.exp(f) @ w


def slope(f, phase):
    """Measured power of z on the ray with the given phase."""
    w = exp(mpc(0, phase))
    return float(log(abs(f(2e4 * w) / f(1e4 * w)), 2))


if __name__ == "__main__":
    for N in (2, 6):
        s, t = mpf("0.37"), mpf("0.81")
        p4 = [slope(lambda z: J4(s, t + z, N), phase) for phase in (0, 1.2, -1.5)]
        five = [J5((0.37, 0.3, 0.81 + z, 0.7 + 1.9 * z, 0.45), N) for z in (2e3, 4e3)]
        p5 = math.log2(five[1] / five[0])
        assert max(abs(p + 0.37 + N) for p in p4 + [p5]) < 2e-2, (p4, p5)
        print(f"N = {N}: the dressing falls like z^(-s12-N) at four points (rays up to 1.5 rad) and five points (real z)")
