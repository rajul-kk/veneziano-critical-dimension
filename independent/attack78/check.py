"""Independent checks of Theorem FF. Usage: python -B -X utf8 check.py (under a minute)"""
import numpy as np
from scipy.special import eval_gegenbauer

x, w = np.polynomial.legendre.leggauss(600)
x, w = (x + 1) / 2, w / 2
phi = (1 - x) ** 7 * (1 + 7 * x)
W = w * x ** 4 * phi
W /= W.sum()
a1, a2, m2 = (W / x).sum(), (W / x ** 2).sum(), (W * x * x).sum()
Ap = a1 * m2 ** .5


def K(lam, mu):
    """<1/(P^2 + mu^2)>, arrays lam by mu."""
    lam, mu = np.atleast_1d(lam).astype(float), np.atleast_1d(mu).astype(float)
    return np.array([(W / ((l * x) ** 2 + mu[:, None] ** 2)).sum(1) for l in lam])


print('1. a1 sqrt(m2) = %.4f; FF lower %.5f/A; threshold %.1f A' % (Ap, a1 ** 2 / a2 / 32 / Ap, 32 * a2 * Ap / a1 ** 2))
print('   EE part 4: %.4f L^2, lambda = %.2f/L, h threshold %.2f' % (a1 ** 2 / a2 / 16, 4 * a2 / a1, 8 * a2 / a1 ** 2))
print('   one-scale version: lower %.5f/A, threshold %.1f A, lambda = %.3f M/A' % (a1 ** 2 / a2 / 16 / Ap, 16 * a2 * Ap / a1 ** 2, a1 / 4 / Ap))

print('2. positivity with the kernel, z_i = -eta lambda^4: smallest partial wave / value at l = 0 (scaled as in force.py)')
for name, nu, p in (('d=9', 2, 4), ('d=8', 1.5, 3)):
    for eta in (0, .01, 1, 100, 1e6):
        v = []
        for ratio in (1.0001, 1.2, 1.5, 2, 4, 25, 400, 1e4):
            X = ratio - x * x / 2
            ww = w * phi * x ** p * X / (X * X + eta) / (X * X + 2 * eta)
            v += [((ww * eval_gegenbauer(l, nu, 1 - 2 * x * x / ratio)).sum() / eval_gegenbauer(l, nu, 1.) / ww.sum()
                   * (1 + 2 * (l + nu) / ratio ** .5) ** (2 * nu + 4), ratio, l) for l in range(0, 301)]
        print('   %s eta = %-8g %.2e at t/lambda^2 = %g, l = %d' % ((name, eta) + min(v)))

print('3. circle, C = f kappa10^2/2 (f = 1, or 1/2 for the bosonic tower alone); states above lambda0/3 in H')
print('   f, L_circle lambda0, smallest A over lambda < lambda0, h sqrt(alpha\') lambda0 without the finite term, analytic 6/(pi f)')
for f in (1, .5):
    for ends, name in ((0, 'circle'), (1, 'interval, end')):
        for Q in (100, 1000, 10000):
            n = np.arange(1, 400001)
            mu = (np.pi if ends else 2 * np.pi) * n
            light, heavy = mu[mu < Q / 3], mu[mu >= Q / 3]
            lam = np.geomspace(1, Q, 60)
            A = max(2 * K(lam, light).sum(1) * 2 * lam / a1 / f)
            h = 2 * ((1 / heavy ** 2).sum() + 2 / (heavy[-1] * (np.pi if ends else 2 * np.pi)) / 2) * 2 / f * Q
            print('   %.1f %-14s %6d  A = %.3f  h = %.3f (%.3f)' % (f, name, Q, A, h, 6 / np.pi / f * (2 if ends else 1)))

print('4. sparse towers: masses m q^j, strengths proportional to the mass; EE part 3 holds for 0 < lambda < lambda0, L = 1')
for q in (2, 10, 30, 50, 100):
    for m in (4.,):
        mu = m * q ** np.arange(0, np.ceil(np.log(1e14) / np.log(q)))
        lam = np.geomspace(.05, 1e6, 1500)              # tower continues far above, so no H is needed
        S = (K(lam, mu) * mu).sum(1)
        s = max((a1 / (2 * lam) - a2 / lam ** 2) / S)   # smallest strength that satisfies EE at every scale
        A = max(s * S * 2 * lam / a1)
        print('   q = %-4d first strengths %s  smallest A = %.3f, lambda0 h sqrt(alpha\') from %.2f to %.1f by the place of lambda0' % (
            q, np.round(s * mu[:3], 1), A, 6 * s / (q - 1), 6 * s * q / (q - 1)))

print('5. smooth law N ~ M^2 between m and F m, N ~ M below and above: smallest A (density 1, rising to F, then F times a fall back)')
for F in (3, 10, 30):
    # density in blocks periodic in ln(mu): rho = mu/m on (m, F m), then a jump down by 1/F
    j = np.arange(-6, 7)
    edges = np.concatenate([np.geomspace(1, F, 60, endpoint=False) * float(F) ** k for k in j])
    rho = np.concatenate([np.geomspace(1, F, 60, endpoint=False)] * len(j))
    S = K(np.geomspace(1, F, 30), edges) @ (rho * edges)
    y = S * np.geomspace(1, F, 30)
    print('   F = %-3d A = %.3f' % (F, y.max() / y.min()))

print('6. two circles L1 = 1 and L2 = 1/s: smallest A over lambda < lambda0 = 3 mu_max, states below mu_max')
for top in (.5, 2, 5, 10):                              # mu_max in units of 2 pi/L2
    s = 50
    n1, n2 = np.meshgrid(np.arange(-int(top * s) - 1, int(top * s) + 2), np.arange(-int(top) - 1, int(top) + 2))
    mu = 2 * np.pi * np.sqrt(n1 ** 2. + (s * n2) ** 2).ravel()
    mu = mu[(mu > 0) & (mu < 2 * np.pi * s * top)]
    lam = np.geomspace(1, 6 * np.pi * s * top, 40)
    print('   mu_max = %-4g A = %.2f   N/(L1 M) at the top %.2f' % (top, max(K(lam, mu).sum(1) * 2 * lam / a1), len(mu) / (2 * np.pi * s * top)))

print('7. FF inequality on test spectra, both versions, h from 3')
for name, mu, r, f in (('circle', 2 * np.pi, 2, 1), ('circle, half', 2 * np.pi, 2, .5), ('interval end, half', np.pi, 2, .5)):
    Q = 3000.
    lev = mu * np.arange(1, int(Q / 3 / mu) + 1)
    lam = np.geomspace(1, Q, 60)
    A = max(1, max(r * K(lam, lev).sum(1) * 2 * lam / a1 / f))
    M = np.linspace(1, Q / 3, 3000)
    N = r * np.floor(M / mu)
    print('   %-20s L = %.1f circle; A = %.2f; N/(LM) <= %.3f (bound %.2f); (1+N)/(LM) >= %.3f (bounds %.4f, one-scale %.4f)' % (
        name, f, A, (N / M / f).max(), Ap * A, ((1 + N) / M / f).min(), a1 ** 2 / a2 / 32 / Ap / A, a1 ** 2 / a2 / 16 / Ap / A))
print('8. power 1 and power 2 can both fit while M_max/M_min < A\'^2/lower: FF %.0f A^2, one-scale %.0f A^2' % (
    Ap ** 2 / (a1 ** 2 / a2 / 32), Ap ** 2 / (a1 ** 2 / a2 / 16)))
