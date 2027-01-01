"""Checks for EXCHANGE.md: growth against the exchange relation, locality of the two edges, and how many strings two gluons reach. Usage: python -X utf8 exchange.py"""
import mpmath as mp
import numpy as np

mp.mp.dps = 25
pi, sin = mp.pi, lambda x: mp.sin(mp.pi * x)
LEG = [(0, 0, 1), (1, 0, '.7'), (0, 1, '-.4'), (2, 1, '.3'), (1, 2, '1.1')]     # integrand sum r z^-i (1-z)^-j, as for massive legs
Q = 2 ** .25 + 2 ** -.25                                                        # u^(1/4) + u^(-1/4) at z = 1; it is 2 at z = 0
MIX = np.linalg.solve([[np.exp(-2 * k) for k in (1, 2, 3)], [np.exp(-Q * k) for k in (1, 2, 3)], [1, 0, 0]], [0, 0, 1000])


def trees(a, b):
    """F12, F21, G of a string-type integrand z^(a-1) (1-z)^(b-1) sum r z^-i (1-z)^-j over the three intervals."""
    out = [0, 0, 0]
    for i, j, r in LEG:
        x, y = a - i, b - j
        r = mp.mpf(r)
        out[0] += r * mp.beta(x, y)
        out[1] -= r * (-1) ** j * mp.beta(1 - x - y, y)
        out[2] += r * (-1) ** i * mp.beta(x, 1 - x - y)
    return out


def flat(u, exp=mp.exp):
    """Counterexample weight, u = (x+4)/(x+2), x = (1-z)^2/z: zero at z = 0, 1, infinitely flat at its singular points z = +-i, -1."""
    q = u ** .25
    return sum(m * exp(-k * (q + 1 / q)) for k, m in zip((1, 2, 3), MIX))


def u_of(z):
    return (1 + z) ** 2 / (1 + z ** 2)


def deformed(a, b):
    """Parts added to Gamma(a)Gamma(b)/Gamma(1+a+b) in F12 and to its mirror image in F21 (delta = 0, c = -a-b)."""
    f = lambda a: mp.quad(lambda u: mp.exp(-a * u) * (1 - mp.exp(-u)) ** b * flat(u_of(mp.exp(-u))), [0, .1, .3, 1, 3, 8, 20, 60])
    return f(a), f(-a - b)


def edges(a, b, h=1e-4):
    """G = A(1,X,2,X') at delta = 0: the string, and the part the counterexample adds (trapezoid in log z)."""
    t = (np.arange(-400000, 400000) + .5) * h
    z = np.exp(t)
    f = np.exp(a * t) * (1 + z) ** b * flat((1 - z) ** 2 / (1 + z ** 2), np.exp)
    return complex(mp.gamma(a) * mp.gamma(-a - b) * mp.rgamma(1 - b)), -f.sum() * h


def forward(i, j, m):
    """Residues (all states rho, signed sigma) at level m of Gamma(a+i)Gamma(b+i)/Gamma(a+b+j) at b = 0 and at a+b = 0."""
    n = m - i
    f = lambda b: 0 if n < 0 else -(-1) ** n * mp.gamma(b + i) * mp.rgamma(b - m + j) / mp.factorial(n)
    return f(mp.mpf(10) ** -20), f(m)


def circle(b, N=2 ** 20):
    """(1-z)^b flat on |z| = 1, midpoints; the limit from |z| < 1 fixes the branch where u < 0."""
    t = 2 * np.pi * (np.arange(N) + .5) / N
    u = 1 + 1 / np.cos(t) + 0j
    u.imag = 1e-300 * np.sign(np.sin(t))
    return t, (1 - np.exp(1j * t)) ** b * flat(u, np.exp)


def so9(l):
    """Dimension of the SO(9) representation with rows l (Weyl)."""
    r, m = (3.5, 2.5, 1.5, .5), [x + y for x, y in zip(tuple(l) + (0,) * 4, (3.5, 2.5, 1.5, .5))]
    f = lambda v: np.prod(v) * np.prod([v[i] ** 2 - v[j] ** 2 for i in range(4) for j in range(i + 1, 4)])
    return round(f(m) / f(r))


def reach(N):
    """Upper bound on the states at level N made by two gluons: spin <= N+1, helicity content 8v x 8v = 1 + 28 + 35."""
    return sum(so9((l,)) + (l >= 1) * (so9((l, 1)) + so9((l, 1, 1))) + (l >= 2) * sum(so9((l, j)) for j in range(3)) for l in range(N + 2))


def tower(top):
    """Bosonic states of the superstring per level: 8 prod ((1+q^n)/(1-q^n))^8."""
    c = [8] + [0] * top
    for n in range(1, top + 1):
        for _ in range(8):
            c = [c[i] + (c[i - n] if i >= n else 0) for i in range(top + 1)]
            for i in range(n, top + 1):
                c[i] += c[i - n]
    return c


if __name__ == '__main__':
    a, b = mp.mpc('.37', '.2'), mp.mpc('.61', '-.3')
    F, B, G = trees(a, b)
    print('string type, massive legs: relation %.1e' % abs(sin(a) * F + sin(a + b) * B))
    p = [sin(x) * trees(x, mp.mpf(10) ** -18)[2] / pi for x in (mp.mpf(k) + mp.mpf('.3') for k in range(7))]
    for _ in range(5):
        p = [v - u for u, v in zip(p, p[1:])]
    print('two edges at b = 0: fifth difference of sin(pi a) G  %.1e' % max(map(abs, p)))
    print('satellite Gamma(a)Gamma(b)/Gamma(a+b+k): twist defect at b = -4, k = 1, 2, 3:', *(
        '%.1e' % abs(mp.gamma(a) * mp.rgamma(a - 4 + k) + mp.gamma(4 - a) * mp.rgamma(k - a)) for k in (1, 2, 3)))

    a, bs = mp.mpf('.3'), (mp.mpc('-.5', 6), mp.mpc('-.5', 12))
    f, g = deformed(a, mp.mpf('-.5'))
    print('counterexample: H = %.5f at a = .3, b = -.5; sizes %.4f %.4f' % (sin(a) * f + sin(a - .5) * g, f, g))
    r = lambda a, n: mp.taylor(lambda t: (1 - t) ** (a - 1) * flat(u_of(1 - t)), 0, n)[n]             # residue at b = -n-1
    print('  residues at b = -3..-6:', *('%.4f' % r(a, n) for n in range(2, 6)))
    print('  twist defects there:   ', *('%.0e' % abs(r(a, n) - (-1) ** n * r(n + 1 - a, n)) for n in range(2, 6)))
    v = [(abs(f), abs(sin(a + b) * g)) for b in bs for f, g in [deformed(a, b)]]
    print('  Im b = 6, 12: |F12| %.1e %.1e;  |sin(pi c) F21| %.1e %.1e' % (v[0][0], v[1][0], v[0][1], v[1][1]))
    v = [np.abs(edges(-.6 + 1j * y, 1.2)) for y in (8, 16, 32, 64)]
    print('  G at b = 1.2: decay rate / pi between Im a = 8, 16, 32, 64: string, added part:',
          *('%.3f %.3f;' % tuple(np.log(p / q) / np.pi / d) for p, q, d in zip(v, v[1:], (8, 16, 32))))
    t, w = circle(2.5)
    n = np.array([10, 100, 1000, 10000, 100000])
    size = lambda A: abs((np.exp(1j * A * t) * w).mean() * 2 * np.pi / 2)       # |F12(a)| at a = A, |exp(2 pi i a) - 1| = 2
    print('  X4 at b = 2.5: |F12| n^1.5 between poles, n = 10, 100, .., 10^5:', *('%.1e' % (max(size(-m - j - .5) for j in range(8)) * m ** 1.5) for m in n))
    c = np.fft.fft(w) / len(w)
    print('  the same for the residues at a = -n (largest nearby):                      ', *('%.1e' % (abs(c[m:m + 8]).max() * m ** 1.5) for m in n))
    for i, j in ((0, 1), (1, 2), (2, 3), (2, 4)):
        r = [forward(i, j, m) for m in range(1, 7)]
        print('forward residues, satellite (%d,%d): rho' % (i, j), *('%.3f' % x for x, _ in r), ' sigma', *('%.3f' % y for _, y in r))
    c = tower(60)
    print('states per level, string:          ', *c[:7])
    print('at most, made by two gluons:       ', *(reach(N) for N in range(7)))
    print('two gluons certainly miss some from level', next(N for N in range(61) if all(reach(n) < c[n] for n in range(N, 61))))
