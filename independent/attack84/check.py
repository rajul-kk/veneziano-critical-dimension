"""Checks for the review of Theorem LL. Units alpha' = 2, k = 1, u = ln t'. Usage: python -B check.py (seconds)"""
import numpy as np
from scipy.integrate import quad
from scipy.special import dawsn, eval_legendre, i0e, k0


def light(terms):
    """Light poles of a sum of r/(P^2 + m2) as text."""
    return ', '.join('%+.3f at mu^2 = %.4f' % t for t in terms)


def pair(x):
    """Residues and positions of 1/((x + P^2)^2 + P^2) as poles in P^2."""
    d = np.sqrt(1 + 4 * x)
    return (1 / d, 2 * x * x / (1 + 2 * x + d)), (-1 / d, (1 + 2 * x + d) / 2)


print('A. images + example 2 of REGGE.md with a = 1.1: no negative pole below mu^2 = 0.8 at x = 0, 2, 4, but one at small x')
for x in (0, 2, 4, .1, .01):
    a = 1.1                                                # rescale P^2 = p/a^2, x = X/a so that pair() applies
    light_, heavy = pair(a * x)
    print('  x = %.2f: %s' % (x, light([(1., x), (light_[0], light_[1] / a ** 2), (heavy[0], heavy[1] / a ** 2), (-2., x / a)])))

print('B. F = 1/(P^2 + x^q): largest Re(pole in x) at P = 0.1 (I2 needs <= 0), and log-convexity in x at large b (positivity needs >= 0)')
for q in (1, 1.5, 2, 2.1, 2.5, 3):
    x = np.array([.09, .1, .11])
    g = np.log(k0(100 * (10 * x) ** (q / 2)))
    print('  q = %.1f: Re = %+.4f, second difference of ln = %+.2e' % (q, .1 ** (2 / q) * np.cos(np.pi / q), g[0] + g[2] - 2 * g[1]))

print('C. F = (1/2)/((x + P^2)^2 + P^2) against the images: ratio in impact parameter (images = 1)')
for u in (3.42, 5, 20, 100):
    r = []
    for b in (0, .3 * u, u, 2 * u):
        f = lambda v: .5 * i0e(np.sqrt(u * u - v * v) * b / 2 / u) * np.exp((v * v - u * u) / 4 / u + np.sqrt(u * u - v * v) * b / 2 / u)
        r.append(quad(f, 0, u, limit=200)[0])
    print('  u = %6.2f: b = 0, .3u, u, 2u: ' % u + ', '.join('%.4g' % v for v in r) + '; formula at b = 0: %.4f' % (np.sqrt(u) * dawsn(np.sqrt(u) / 2)))

print('D. averaged partial waves with t\' below lambda^2 = 1 (light W pairs): smallest over l <= 20, relative to l = 0')
p, w = np.polynomial.legendre.leggauss(300)
p, w = (p + 1) / 2, w / 2 * (p + 1) / 2 * (1 - (p + 1) / 2) ** 7 * (1 + 7 * (p + 1) / 2)
for t in (.05, .2, .5, 1):
    a = [(w * eval_legendre(l, 1 - 2 * p * p / t)).sum() for l in range(21)]
    print('  t\' = %.2f: %+.3e' % (t, min(a) / a[0]))

print('E. forward W loop, by-hand integrand Im A ~ 2 beta t/m^2, at fixed z1 = z2 = -1: m^2 c and m^4 c')
for m in (1e-3, 1e-2, .1, 1, 10, 100):
    f = lambda y: (lambda t: 4 * t ** 2 * np.sqrt(1 - 4 * m * m / t) / m ** 2 / (t * t + 1) ** 2)(4 * m * m + np.exp(y)) * np.exp(y)
    c = quad(f, -30, 30, limit=500, points=[0, np.log(4 * m * m)])[0]
    print('  m = %7.3f: m^2 c = %.4g, m^4 c = %.4g' % (m, m * m * c, m ** 4 * c))
