"""Checks for the attack on Theorem MM. Usage: python -B check.py (seconds)."""
import numpy as np
from math import gamma, pi
from scipy.special import eval_gegenbauer

GX, GW = np.polynomial.legendre.leggauss(400)


def area(n):
    """Area of the unit sphere in n dimensions."""
    return 2 * pi ** (n / 2) / gamma(n / 2)


def absorption(d, beta):
    """Im A(P=0) / (g^4 t^((d-4)/2)) for m-multiplet pairs, |A|^2 = 64 g^4/(1-beta^2 cos^2)^2 / 4."""
    y = pi / 2 * GX  # cos(theta) = sin(y)
    ang = pi / 2 * (GW * np.cos(y) ** (d - 3) / (1 - beta**2 * np.sin(y) ** 2) ** 2).sum()
    return 0.5 * 16 * beta ** (d - 3) * area(d - 2) * ang / (2 ** (d - 3) * 4 * (2 * pi) ** (d - 2))


def window(d, C):
    """gamma_d(C) at m = 1: (2/pi) int dt Im A / t^3 over 4 < t < 4C."""
    bmax = np.sqrt(1 - 1 / C)
    b = bmax * (GX + 1) / 2
    t = 4 / (1 - b**2)
    f = np.array([absorption(d, x) for x in b])
    return 2 / pi * (bmax / 2 * GW * 8 * b / (1 - b**2) ** 2 * f * t ** ((d - 4) / 2 - 3)).sum()


print("1. gamma_d(C) and the whole integral against Gamma(4-d/2)/(4 pi)^(d/2)")
for d in range(4, 10):
    full = gamma(4 - d / 2) / (4 * pi) ** (d / 2) if d < 8 else float("nan")
    print(d, *(f"{window(d, C):.4e}" for C in (1.5, 3, 30, 1e3, 1e5)), f"exact {full:.4e}")

print("2. least averaged partial wave / l=0 weight; t/lam^2 in [1,1e4], l<=40, z=-(.3,.7)lam^4")
p = (GX + 1) / 2
wend = (1 - p) ** 7 * (1 + 7 * p) * GW
for d, gluon in [(5, 0), (6, 0), (7, 0), (8, 0), (9, 0), (9, 1)]:
    a = (d - 5) / 2 if gluon else (d - 3) / 2
    w = wend * p ** (d - 5 if gluon else d - 3)
    low = 1.0
    for t in np.geomspace(1.0001, 1e4, 60):
        x2 = (t - p**2 / 2) ** 2
        ker = w / ((x2 + 0.3) * (x2 + 0.7))
        for l in range(41):
            r = (ker * eval_gegenbauer(l, a, 1 - 2 * p**2 / t)).sum() / eval_gegenbauer(l, a, 1.0) / ker.sum()
            low = min(low, r)
    print(d, "gluon" if gluon else "scalar", f"min {low:.2e}")

print("3. string sector K0 G_k(l;0) / Yang-Mills sector, l = 2 pi a' m (a'=.37, m=1.9)")
ap, m = 0.37, 1.9
for d in range(4, 8):
    k = 10 - d
    K0 = (4 * pi**2 * ap) ** k / (2**10 * pi**7 * ap**2)
    G = gamma(k / 2 - 1) / (4 * pi ** (k / 2) * (2 * pi * ap * m) ** (k - 2))
    print(d, K0 * G / (gamma(4 - d / 2) / (4 * pi) ** (d / 2) * m ** (d - 8)))

print("4. Laplacian of the image sum cut off at T > 1/L^2, away from images / (4 pi^(k/2)/V'); torus side 1")
# f = sum_n int_{1/L^2}^inf dT T^(k/2-2) exp(-T|y+n|^2), so Lap f = 4 L^-k sum_n exp(-|y+n|^2/L^2)
for k in (1, 2, 3):
    n = np.stack(np.meshgrid(*[np.arange(-20, 21)] * k), -1).reshape(-1, k)
    r2 = ((np.array([0.31, 0.22, 0.43])[:k] + n) ** 2).sum(1)
    print(k, *(f"{4 * L**-k * np.exp(-r2 / L**2).sum() / (4 * pi ** (k / 2)):.6f}" for L in (0.5, 1.0, 3.0)))

print("5. sum of images to mass L / [g^4 L^2 2 pi^(5-d/2) / ((8-d)(4 pi)^(d/2) V')], torus side 1")
for d, L in ((7, 2), (7, 4), (7, 8), (7, 60), (6, 16)):
    k = 10 - d
    n = np.stack(np.meshgrid(*[np.arange(-L - 1, L + 2, dtype=np.int32)] * k), -1).reshape(-1, k)
    r = np.sqrt(((n + 0.3) ** 2).sum(1))
    s = (r[r < L] ** (d - 8.0)).sum() * gamma(4 - d / 2) / (4 * pi) ** (d / 2)
    print(d, L, s / (L**2 * 2 * pi ** (5 - d / 2) / ((8 - d) * (4 * pi) ** (d / 2))))
