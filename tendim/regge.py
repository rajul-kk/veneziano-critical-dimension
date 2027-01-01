"""Checks for REGGE.md: d = 4 averages, the counterexample to M5, and the logarithm that fixes the graviton. Usage: python -B -X utf8 regge.py (seconds)"""
import numpy as np
from scipy.special import eval_legendre, j0

x, wx = np.polynomial.legendre.leggauss(400)
p, wp = (x + 1) / 2, wx / 2
w = p * (1 - p) ** 7 * (1 + 7 * p)                         # d = 4: measure of two transverse dimensions times the profile

low = np.inf
for ratio in np.r_[1.0001, 1.01, 1.1, np.geomspace(1.3, 1e4, 60)]:           # t'/lambda^2
    for z1, z2 in ((0, 0), (.01, 1), (1, 1), (0, 25)):     # -z1, -z2 in units of lambda^4
        z = (ratio - p * p / 2) ** 2
        ker = (1 - p * p / (2 * ratio)) / (z + z1) / (z + z2) * ratio ** 4
        for l in np.unique(np.r_[0:40, np.geomspace(40, 400, 20).astype(int)]):
            f = wp * w * ker * eval_legendre(l, 1 - 2 * p * p / ratio)
            low = min(low, f.sum())
print('smallest averaged partial wave, d = 4: %.2e' % low)

# counterexample: O_u(b) = (1/pi)(ln u/u)(b/u)^2 exp(-b^2/u^2) >= 0 for u > 1, transform O_u(P) = u ln u (1 - s) exp(-s), s = u^2 P^2/4
b = np.linspace(0, 60, 200001)
u, P = 3., .7
num = 2 * np.pi * np.trapezoid(b * j0(b * P) * np.log(u) / u / np.pi * (b / u) ** 2 * np.exp(-(b / u) ** 2), b)
s = u * u * P * P / 4
print('transform of the ring: %.8f = %.8f' % (num, u * np.log(u) * (1 - s) * np.exp(-s)))
for P in (.3, .1, .01, .001):
    lu = np.linspace(0, np.log(40 / P), 400001)
    u = np.exp(lu)
    s = u * u * P * P / 4
    O = np.trapezoid(u * u * lu * (1 - s) * np.exp(-s), lu)
    T = np.exp(-P * P) / P ** 2                            # graviton trajectory, u > 1
    print('P = %.3f: P^2 T = %.6f, P^2 O = %.6f, T + O = %.4f' % (P, P * P * T, P * P * O, T + O))

# example 3: total k/(P^2 + 1) at x = 0, but P^2 F is not monotone at x > 0
ls = np.linspace(np.log(1e-6), np.log(1e9), 60001)
s = np.exp(ls)
sw = sum(1 - np.exp(-s / 2. ** m) for m in range(60))
F3 = lambda x, q: np.trapezoid(s * np.exp(-x * s) * (np.exp(-s * q) + sw * (2 * np.exp(-2 * s * q) - np.exp(-s * q))), ls)
print('example 3, P^2 F at P^2 = 1e-6, 1e-4, 1e-2, .1:', *('x = %g: %s;' % (x, ['%.3f' % (q * F3(x, q)) for q in (1e-6, 1e-4, 1e-2, .1)]) for x in (0, 1e-4)))

# averages in x: the images against F = (1/q)/(P^2 + x^q), and a spread-out positive spectrum without an atom at zero (k = alpha'/2 = 1)
lp = np.linspace(-60, 0, 300001)
W = np.exp(2 * lp) * (1 - np.exp(lp)) ** 7 * (1 + 7 * np.exp(lp))
P2 = np.exp(2 * lp)
slope = lambda F: 2 * (np.trapezoid(W * F(1e-10), lp) - np.trapezoid(W * F(1e-8), lp)) / np.log(100)
print('coefficient of ln(1/x)/2: images %.5f' % slope(lambda x: 1 / (P2 + x)), end='')
for q in (1, 2, 3):
    print('; q = %d: %.5f' % (q, slope(lambda x: 1 / q / (P2 + x ** q))), end='')
print('; continuum: %.5f' % slope(lambda x: np.log(1 + 1 / (P2 + x))))
# Theorem LL, step 4: upper bound on the average from kappa^2 = 1/q and F(x, 0)
for q in (1, 2, 3):
    F0 = 1e-8 ** -q / q
    print('q = %d: average %.4f <= bound %.4f' % (q, np.trapezoid(W / q / (P2 + 1e-8 ** q), lp), np.trapezoid(W * np.minimum(1 / q / P2, F0), lp)))
# q = 2: the disc 1/(4 pi sqrt(u^2 - b^2)) dominates the images exp(-b^2/4u)/(4 pi u) for b < u
u, r = np.meshgrid(np.geomspace(1, 1e3, 200), np.linspace(0, .999, 200))
print('q = 2: smallest ratio disc/images %.4f' % (1 / np.sqrt(1 - r * r) * np.exp(r * r * u / 4)).min())
