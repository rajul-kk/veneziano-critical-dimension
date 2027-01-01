"""Falloff of the integrals in the appendix on the tower, for five-point integrals that are finite sums of Beta functions. Usage: python -X utf8 falloff.py (seconds)"""
import mpmath as mp
import numpy as np
mp.mp.dps = 60
B = lambda x, y: mp.gammaprod([x, y], [x + y])
C1, C2, B1, B2, D1, D2 = map(mp.mpf, ('0.7', '1.3', '0.31', '-0.42', '0.5', '0.2'))


def I(S1, S2, a, c, k=4):
    """Integral over w1, w2 > 0 of exp(-S1 w1 - S2 w2) (1-e^-w1)^a (1-e^-w2)^c (1-e^(-w1-w2))^k, continued."""
    return mp.fsum((-1) ** j * mp.binomial(k, j) * B(S1 + j, a + 1) * B(S2 + j, c + 1) for j in range(k + 1))


z = lambda r, deg: r * mp.expjpi(mp.mpf(deg) / 180)
print('R: I z^L / predicted coefficient, should tend to 1 (second row: a < -1, continued)')
for a, c in ((mp.mpf('0.3'), mp.mpf('0.6')), (mp.mpf('-2.4'), mp.mpf('0.6'))):
    L = a + c + 6
    co = mp.gamma(L) * B(a + 1, c + 1) * C2 ** -L * mp.hyp2f1(L, a + 1, a + c + 2, 1 - C1 / C2)
    for deg in (0, 90, 150, 170):
        v = [I(C1 * x + B1 + D1 / x, C2 * x + B2 + D2 / x, a, c) * mp.exp(L * mp.log(x)) / co for x in (z(1e3, deg), z(1e4, deg))]
        print('  a = %5.1f  L = %.1f  arg z = %3d' % (a, L, deg), *[mp.nstr(x, 6) for x in v])
print('R1, leg 1 next to the pair (S1 fixed, exponent 4.5 so that no coefficient vanishes): fitted power, and min(L, L1)')


def I1(S2, a, c, k=4.5, S1=0.37, N=2 ** 21):
    """The same integral at any k, as Beta functions times 3F2(1): plain sum with an extrapolated tail."""
    j = np.arange(N, dtype=float)
    t = np.cumsum(np.cumprod(np.r_[1, (j - k) * (j + S1) * (j + S2) / ((j + S1 + a + 1) * (j + S2 + c + 1) * (j + 1))]))
    q = 2.0 ** -(a + c + k + 2)
    return complex(B(S1, a + 1) * B(mp.mpmathify(S2), c + 1)) * (t[N] - q * t[N // 2]) / (1 - q)


for a, c in ((0.3, 2.6), (-7.4, 3.6)):
    for deg in (0, 60, 90, 120):
        v = [abs(I1(complex(C2 * x + B2 + D2 / x), a, c)) for x in (z(400, deg), z(1600, deg))]
        print('  a = %5.1f  arg z = %3d  %.3f  %.3f' % (a, deg, np.log(v[0] / v[1]) / np.log(4), min(a + c + 6.5, c + 1)))
print('finite order: log|I| / |z| between the poles near the negative axis')
for r in (50, 100, 200, 400):
    x = z(r, 180) + mp.mpc(0, '0.3')
    print('  |z| = %d  %.4f' % (r, mp.log(abs(I(C1 * x + B1 + D1 / x, C2 * x + B2 + D2 / x, mp.mpf('0.3'), mp.mpf('0.6')))) / r))
