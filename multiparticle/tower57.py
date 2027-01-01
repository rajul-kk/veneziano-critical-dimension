"""Theorem 57: interpolation inequality P_l(t) <= P_l(T)^r, r = theta(t)/theta(T), on random spins, dimensions and masses, the same with r = sqrt(t/T) (must fail), and the string's trajectory. Usage: tower57.py"""
import mpmath as mp
import numpy as np

rng = np.random.default_rng(0)
mp.mp.dps = 30


def log_wave(l, a, theta):
    """log of the Gegenbauer polynomial C_l^a(cosh theta) / C_l^a(1)."""
    return mp.log(mp.hyp2f1(-l, l + 2 * a, a + mp.mpf(1) / 2, (1 - mp.cosh(theta)) / 2))


angle = lambda t, m: 2 * mp.asinh(mp.sqrt(t / m))
exact, naive = [], []
for _ in range(3000):
    l, a = int(rng.integers(1, 80)), mp.mpf(int(rng.integers(1, 9))) / 2
    m, T = mp.mpf(10 ** rng.uniform(-1, 3)), mp.mpf(10 ** rng.uniform(-1, 1))
    t = T * mp.mpf(rng.uniform(0.01, 0.99))
    low, high = log_wave(l, a, angle(t, m)), log_wave(l, a, angle(T, m))
    exact.append(float(angle(t, m) / angle(T, m) - low / high))
    naive.append(float(mp.sqrt(t / T) - low / high))
print(f"exact ratio: least margin {min(exact):.2e} (must be >= 0); sqrt(t/T): least margin {min(naive):.2e} (negative at finite m)")
for m in (1e2, 1e4, 1e6):
    print(f"m = {m:.0e}: theta(1)/theta(9) - 1/3 = {float(angle(mp.mpf(1), mp.mpf(m)) / angle(mp.mpf(9), mp.mpf(m))) - 1 / 3:.1e} (must go to 0)")
for t in (1, 2, 4, 9):
    g = lambda m: 2 * (mp.loggamma(t + m) - mp.loggamma(m)) + mp.log((t + m) / m)
    print(f"string, t = {t}: growth exponent of R_m {float((g(mp.mpf(2e6)) - g(mp.mpf(1e6))) / mp.log(2)):.4f}, bound {t ** 0.5:.4f}")
