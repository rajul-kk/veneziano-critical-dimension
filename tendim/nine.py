"""Constants for NINE.md. Usage: python -X utf8 nine.py"""
import numpy as np
from scipy.integrate import quad
from scipy.special import eval_gegenbauer


def weight(p):
    """Averaging profile times the measure of five transverse dimensions, 0 < p < 1."""
    return p ** 4 * (1 - p) ** 7 * (1 + 7 * p)


def mean(f):
    return quad(lambda p: weight(p) * f(p), 0, 1, limit=400)[0] / quad(weight, 0, 1)[0]


a1, a2, m2 = mean(lambda p: 1 / p), mean(lambda p: p ** -2), mean(lambda p: p * p)
print('a1 = %.4f, a2 = %.4f, a1^2/a2 = %.4f, <p^2> = %.4f' % (a1, a2, a1 ** 2 / a2, m2))

# averaged partial waves on S^5 (Gegenbauer index 2); ratio = t'/lambda^2
low = min(mean(lambda p: eval_gegenbauer(l, 2, 1 - 2 * p * p / ratio)) / eval_gegenbauer(l, 2, 1.)
          for ratio in (1, 4, 25) for l in range(60))
print('smallest averaged partial wave: %.1e' % low)

# loop of the tower in nine dimensions, units R = alpha' = 1
for P in (.1, .3):
    val = np.pi / 2 * quad(lambda v: 2 * np.sqrt(8 * np.pi ** 2) * np.exp(-np.pi * v * v * P * P / 2), 0, np.inf)[0]
    print('P = %.1f: loop %.6f, 2 pi^2/P %.6f' % (P, val, 2 * np.pi ** 2 / P))

# Theorem EE on a circle and an interval of length L = 1, where 2C/kappa^2 = 1
print('EE: bound %.4f; circle %.4f, interval %.4f to %.4f' % (a1 ** 2 / a2 / 16, 1 / 12, 1 / 12, 1 / 3))

# Theorem FF: lo * L M <= 1 + N(M), N(M) <= up * L M, for A = 2 and M far below the string scale
up = 2 * a1 * m2 ** .5
lo = a1 ** 2 / a2 / (16 * up)
M = np.linspace(.01, 400, 40000)
n = np.arange(1, 200)
for name, mu, r in [('circle', 2 * np.pi * n, 2 + 0 * n)] + [
        ('interval, wall at %.2f' % y, np.pi * n, 2 * np.cos(np.pi * n * y) ** 2) for y in (0, .3, .5)]:
    N = np.array([r[mu < m].sum() for m in M])
    print('FF %-24s max N/LM = %.3f <= %.3f; min (1+N)/LM = %.3f >= %.4f' % (
        name, (N / M).max(), up, ((1 + N) / M).min(), lo))
    lam = np.geomspace(.3, 60, 12)
    worst = max(sum(ri * mean(lambda p: 1 / ((l * p) ** 2 + m * m)) for m, ri in zip(mu, r)) * 2 * l / a1 for l in lam)
    print('   needs A >= %.3f' % worst)
