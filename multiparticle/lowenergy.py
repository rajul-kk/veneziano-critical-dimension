"""Check of Proposition 23 (GRH_NOTE.md): low-energy coefficients and the hidden zero. Usage: python lowenergy.py"""
import numpy as np
from scipy.special import digamma, gamma, zeta


def amp(X, Y, r):
    """Eq. (13) of arXiv:2302.12263 with X = m^2 - s, Y = m^2 - t: partial sums, extrapolated in 1/N."""
    first = gamma(1 + X) * gamma(1 + Y) / gamma(1 + X + Y)
    n = np.arange(1, 2**11)
    ratios = (X + n) * (Y + n) / ((n + 1) * (X + Y + n))
    w = first * np.concatenate(([1], np.cumprod(ratios)))
    sums = np.cumsum(w * r / (r + np.arange(1, 2**11 + 1)))
    T = [sums[2**k - 1] for k in range(4, 12)]
    for p in range(1, len(T)):
        T = [(2**p * b - a) / (2**p - 1) for a, b in zip(T, T[1:])]
    return first * (X + Y) / (X * Y) + T[0]


def coeffs(r, R=0.3, N=24):
    """Coefficients of 1, X and XY in A - 1/X - 1/Y, by averages over two circles."""
    pts = R * np.exp(2j * np.pi * np.arange(N) / N)
    v = [(X, Y, amp(X, Y, r) - 1 / X - 1 / Y) for X in pts for Y in pts]
    return [sum(f / (X**j * Y**k) for X, Y, f in v) / N**2 for j, k in ((0, 0), (1, 0), (1, 1))]


def main():
    """Print the errors for several r and stop on a mismatch."""
    for r in (-0.5, 0, 0.5, 1, 2):
        H = digamma(1 + r) + np.euler_gamma
        c00, c10, c11 = coeffs(r)
        errs = [abs(c00 - H), abs(c10 + np.pi**2 / 6), abs(amp(1e-5, -1e-5, r) - H)]
        if r in (0, 1, 2):
            errs.append(abs(c11 - 2 * zeta(3) + {0: 0, 1: 1, 2: 1 + 3 / 8}[r]))
        print(f"r = {r}: H_r = {H:.10f}, A(0.2, -0.2) = {amp(0.2, -0.2, r):.10f}, errors", *(f"{e:.0e}" for e in errs))
        assert max(errs) < 1e-7
    print("pass")


if __name__ == "__main__":
    main()
