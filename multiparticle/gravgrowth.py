"""Growth of N=8 supergravity MHV trees (Hodges' formula) under the boost of legs 1 and 2 at fixed total momentum."""
import itertools

import numpy as np
from mpmath import det, inverse, log, matrix, mp, mpc

mp.dps = 60
rng = np.random.default_rng(3)


def rand(r, c):
    """Random complex matrix."""
    return matrix([[mpc(*rng.integers(-99, 99, 2).tolist()) / 37 for _ in range(c)] for _ in range(r)])


def kin(n):
    """Spinors (n x 2 each) with total momentum zero."""
    l, t = rand(n, 2), rand(n, 2)
    rest = l[:n - 2, :].T * t[:n - 2, :]
    t[n - 2:n, :] = -inverse(l[n - 2:n, :].T) * rest
    return l, t


def boost(l, t, w):
    """Rotate legs 1 and 2 by diag(w, 1/w), keeping their total momentum."""
    l, t = l.copy(), t.copy()
    Q = l[:2, :].T * t[:2, :]
    L = matrix([[w, 0], [0, 1 / w]])
    l[:2, :] = l[:2, :] * L
    t[:2, :] = t[:2, :] * (inverse(Q) * inverse(L) * Q)
    assert max(abs(x) for x in l.T * t) < 1e-30
    return l, t


def br(x, i, j):
    """Spinor bracket."""
    return x[i, 0] * x[j, 1] - x[i, 1] * x[j, 0]


def mhv(l, t, neg):
    """Hodges' formula with negative-helicity gravitons neg."""
    n = l.rows
    F = matrix(n, n)
    for i, j in itertools.permutations(range(n), 2):
        F[i, j] = br(t, i, j) / br(l, i, j)
    for i in range(n):
        x, y = [k for k in range(n) if k != i][-2:]
        F[i, i] = -sum(F[i, j] * br(l, j, x) * br(l, j, y) / (br(l, i, x) * br(l, i, y)) for j in range(n) if j != i)
    keep = range(3, n)
    minor = matrix([[F[i, j] for j in keep] for i in keep])
    c = br(l, 0, 1) * br(l, 1, 2) * br(l, 2, 0)
    return br(l, *neg) ** 8 * det(minor) / c ** 2


if __name__ == "__main__":
    for n in (4, 5, 6, 7):
        l, t = kin(n)
        P = []
        for neg in ((0, 1), (0, 2), (1, 2), (2, 3)):
            a, b = (abs(mhv(*boost(l, t, mpc(w)), neg)) for w in (1e6, 1e7))
            P.append(round(float(log(b / a, 100)), 3))
        print(f"n = {n}: powers of z for negative helicities 12, 13, 23, 34: {P}")
        assert max(P) <= 2.001
