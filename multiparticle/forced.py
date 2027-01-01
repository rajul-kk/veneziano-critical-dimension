"""Checks behind Theorem 48: colour positivity of heterotic four-gluon residues, with and without the double traces. Usage: forced.py [levels]"""
import sys
from math import factorial

import numpy as np
from scipy.special import eval_gegenbauer, roots_gegenbauer


def su(n):
    """Hermitian generators of SU(n), Tr T^a T^b = delta^ab."""
    out = []
    for i in range(n):
        for j in range(i):
            for x in (1, 1j):
                m = np.zeros((n, n), complex)
                m[i, j], m[j, i] = x, np.conj(x)
                out.append(m / 2 ** 0.5)
    for k in range(1, n):
        out.append(np.diag([1.0] * k + [-k] + [0] * (n - k - 1)).astype(complex) / (k * (k + 1)) ** 0.5)
    return np.array(out)


def so(n):
    """Hermitian generators of SO(n), Tr T^a T^b = delta^ab."""
    return np.array([m for m in su(n) if abs(m + m.T).max() < 1e-12])


def colour(T):
    """Matrices (12) -> (43): single traces 1234, 1243, 1324 (both orientations) and double traces 12|34, 14|23, 13|24."""
    d, TT = len(T), np.einsum("aij,bjk->abik", T, T)
    tr = np.einsum("abij,cdji->abcd", TT, TT)
    both = lambda x: x + x.transpose(3, 2, 1, 0)
    one = np.eye(d)
    raw = [both(tr), both(tr).transpose(0, 1, 3, 2), both(tr).transpose(0, 2, 1, 3)]
    raw += [np.einsum(f"{x},{y}->abcd", one, one) for x, y in (("ab", "cd"), ("ad", "bc"), ("ac", "bd"))]
    return [r.transpose(0, 1, 3, 2).reshape(d * d, d * d).real for r in raw]


def residues(m, t):
    """Residues at s = m, as r/(m - s), of the coefficients of the six structures, from f = -G [sum Tr/(st) + sum TrTr/(s(s+1))]."""
    u = -m - t
    poch = np.prod([t + k for k in range(1, m)], axis=0) if m > 1 else np.ones_like(t)
    g = (poch / factorial(m - 1)) ** 2 * t * u / m
    return [-g / (m * t), -g / (m * u), -g / (t * u), -g / (m * (m + 1)), -g / (t * (t + 1)), -g / (u * (u + 1))]


def worst(C, m, weights, D=10):
    """Smallest eigenvalue over spins of the colour matrix of partial-wave coefficients at level m."""
    al = (D - 3) / 2
    x, w = roots_gegenbauer(2 * m + 4, al)
    r = residues(m, m * (x - 1) / 2)
    low = []
    for l in range(2 * m + 1):
        p = eval_gegenbauer(l, al, x)
        c = [k * (w * p * y).sum() / (w * p * p).sum() for k, y in zip(weights, r)]
        M = sum(a * b for a, b in zip(c, C))
        low.append(np.linalg.eigvalsh((M + M.T) / 2)[0] / max(1e-300, max(map(abs, c))) if max(map(abs, c)) > 1e-13 else 0)
    return min(low)


if __name__ == "__main__":
    levels = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    for name, T, single, double in (("SU(3)", su(3), 1, 1), ("SU(4)", su(4), 1, 1), ("SO(7)", so(7), 0.5, 0.25)):
        C = colour(T)
        full = [worst(C, m, [single] * 3 + [double] * 3) for m in range(1, levels + 1)]
        alone = [worst(C, m, [single] * 3 + [0] * 3) for m in range(1, levels + 1)]
        less = worst(C, 1, [single] * 3 + [0.99 * double] * 3)
        print(name, "full %.1e" % min(full), "| single traces alone", np.round(alone, 3), "| double traces 1%% weaker, level 1: %.1e" % less)
        assert min(full) > -1e-9
        if name != "SU(3)":
            assert max(alone) < -1e-3 and less < -1e-4
