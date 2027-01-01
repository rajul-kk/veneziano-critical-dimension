"""Theorem Y on trial functions: mixtures of rescaled strings, satellites, the contour identity. Usage: python -B -X utf8 forward.py"""
import mpmath as mp
mp.mp.dps = 25
pi = mp.pi


def string(k, N=4000):
    """(lambda, rho, sigma) of k^2 M(k a, k b), M the superstring function."""
    return [(mp.mpf(m) / k, mp.mpf(k) / m, -mp.mpf(-1) ** m * k / m) for m in range(1, N)]


if __name__ == '__main__':
    print('string pi^2/6 =', mp.nstr(pi ** 2 / 6, 8))
    for w in ({1: 1}, {1: mp.mpf('.7'), mp.mpf('1.5'): mp.mpf('.3')}, {mp.mpf('1.2'): mp.mpf('.5'), 2: mp.mpf('.5')}, {mp.mpf('.8'): 1}):
        number = sum(p * k ** 2 for k, p in w.items()) * pi ** 2 / 6
        S = lambda t: sum(p * mp.log(1 + mp.exp(-t / k)) * k for k, p in w.items())
        R = lambda t: -sum(p * mp.log(1 - mp.exp(-t / k)) * k for k, p in w.items())
        iS, iR = mp.quad(S, [0, 1, 5, 40, 200]), mp.quad(R, [0, .01, 1, 5, 40, 200])
        up = mp.quad(lambda t: S(t + 1j * pi * (1 - mp.mpf(10) ** -9)).real, [0, .01, .1, 1, 5, 40, 200])
        print('kappa', *(mp.nstr(k, 3) for k in w), ': number %.6f = int R %.6f = 2 int S %.6f; pi^2/4 + horizontal %.6f = int S; holds: %s' % (
            number, iR, 2 * iS, pi ** 2 / 4 + up, number >= pi ** 2 / 6 - mp.mpf(10) ** -12))
    # the string plus eps times the satellite Gamma(a+1)Gamma(b+1)/Gamma(a+b+2)
    for e in ('.05', '-.05'):
        e = mp.mpf(e)
        bad = [m for m in range(1, 40) if abs(-(-1) ** m / mp.mpf(m) + e * (-1) ** m * m) > mp.mpf(1) / m - (e if m == 1 else 0) + mp.mpf(10) ** -20]
        print('string + (%s) satellite: first level with rho < |sigma|: %d' % (mp.nstr(e, 3), bad[0]))
