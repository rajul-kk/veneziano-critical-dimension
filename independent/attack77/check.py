"""Independent checks of Theorem EE. Usage: python -B -X utf8 check.py (a few seconds)"""
import numpy as np
from scipy.integrate import quad
from scipy.special import eval_gegenbauer

x, w = np.polynomial.legendre.leggauss(800)
x, w = (x + 1) / 2, w / 2
phi = (1 - x) ** 7 * (1 + 7 * x)


def low(nu, p, ratio, lmax=150):
    """Smallest averaged partial wave and its l; the sphere has dimension 2 nu + 1, t'/lambda^2 = ratio."""
    W = w * phi * x ** p
    v = [(W * eval_gegenbauer(l, nu, 1 - 2 * x * x / ratio)).sum() / eval_gegenbauer(l, nu, 1.) / W.sum() for l in range(lmax)]
    return min(v), int(np.argmin(v))


print('1. smallest averaged partial wave (value, l)')
for name, nu, p in (('d=10, P^5', 2.5, 5), ('d=9,  P^5', 2, 5), ('d=9,  P^4', 2, 4)):
    print('  ', name, ['%.1e, %d' % low(nu, p, r) for r in (1, 4, 25, 400)])

print('2. constants: power, a1, a2, a1^2/a2, lambda_min * (2C/kappa^2), bound/L^2 at C = kappa^2 L/2')
for p in (5, 4):
    W = w * phi * x ** p
    a1, a2 = (W / x).sum() / W.sum(), (W / x ** 2).sum() / W.sum()
    print('   %d %.4f %.4f %.4f %.3f %.5f' % (p, a1, a2, a1 ** 2 / a2, 4 * a2 / a1, a1 ** 2 / a2 / 16))

print('3. C from the D8 relation: g^4 = 4 g_D^4, g_D^2 = (2 pi)^6 gs a^(5/2), 2 kappa10^2 = (2 pi)^7 gs^2 a^4')
print('   two towers: 2C = %.6e, kappa10^2/2 = %.6e' % (
    2 * 4 * (2 * np.pi) ** 12 / (2 ** 10 * np.pi ** 5), (2 * np.pi) ** 7 / 4))


def fv(u):
    """Share of the bosonic tower in the t^2 coefficient, SHEET.md, closed nome exp(-pi u)."""
    q = np.exp(-np.pi * u)
    n = np.arange(200)
    t3 = 2 * (q ** (n ** 2)).sum() - 1
    X = (2 * (q ** ((n + .5) ** 2)).sum() / t3) ** 4
    Y = 1 / t3 ** 4
    return 1 - (-1 + 16 * X - X * X + 5 * (1 + X) * Y - 4 * Y * Y) / (45 * X)


# c_v = C [1/P + rho sqrt(alpha')], z -> 0; w = v^2; below v = .15 the share is 31/45
rho = np.sqrt(2) * (quad(lambda v: 2 * fv(v * v) - 1, .15, 2.2)[0] + .15 * 17 / 45)
print('4. finite remainder of the bosonic tower at z -> 0: rho = %.4f (positive)' % rho)

print('5. exact exchange with a wall at y0 on circle / interval of length L = 1 (kappa10 = 1): min over P of c/(1/(2P)), and K/(kappa^2 L^2)')
P = np.geomspace(1e-2, 60, 4000)
print('   circle   %.4f  %.4f' % (np.min(1 / np.tanh(P / 2)), 1 / 12))
for y in (0, .1, .25, .5):
    c = (np.cosh(P) + np.cosh(P * (1 - 2 * y))) / (2 * np.sinh(P))
    n = np.arange(1, 200001)
    print('   interval y0=%.2f %.4f  %.4f' % (y, np.min(2 * c), (2 * np.cos(np.pi * n * y) ** 2 / (np.pi * n) ** 2).sum()))

ell, mu = 100., 1.                               # 2C/kappa^2 and one heavy state, string units
P = np.geomspace(1e-4, 1, 200000)
r = np.max((ell / 2 / P - 1 / P ** 2) * (P ** 2 + mu ** 2))
print('6. one spin-2 state at the string mass, 2C/kappa^2 = 100: c >= C/P for all P < 1 once r >= %.1f' % r)

print('7. with the kernel factor of force.py, l up to 300: smallest scaled partial wave (lambda = .03, .3, 1)')
for name, nu, p in (('d=9, P^5', 2, 5), ('d=9, P^4', 2, 4), ('d=8, P^3', 1.5, 3)):
    v = []
    for lam in (.03, .3, 1.):
        for ratio in (1.01, 1.5, 4, 25, 400, 1e4):
            t, P2 = ratio * lam ** 2, (lam * x) ** 2
            z = (t - P2 / 2) ** 2
            kernel = (1 - P2 / 2 / t) * (t * t + 1) * (t * t + 2) / ((z + 1) * (z + 2))
            W = w * phi * x ** p * kernel
            v += [(W * eval_gegenbauer(l, nu, 1 - 2 * P2 / t)).sum() / eval_gegenbauer(l, nu, 1.) / W.sum()
                  * (1 + 2 * (l + nu) / ratio ** .5) ** (2 * nu + 4) for l in range(0, 301, 3)]
    print('  ', name, '%.2e' % min(v))

print('8. d = 8 massless box at fixed t = -1: change from P = 0, average of ln(1 + x1 x3 P^2/(x2 x4))')
e = -np.log(np.random.default_rng(1).random((4, 2000000)))
for P in (.3, .1, .03, .01):
    print('   P = %.2f  %.5f' % (P, np.log1p(e[0] * e[2] * P * P / (e[1] * e[3])).mean()))
