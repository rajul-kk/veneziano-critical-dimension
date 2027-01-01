"""Independent checks of Theorem BB: loop residues, model tests, colour, spectators, strength. Usage: python -B -X utf8 check.py"""
from fractions import Fraction as F
from itertools import product
import numpy as np
from mpmath import mp, mpf, jtheta, pi, sin, diff, nstr, re

mp.dps = 30
x = {1: mpf('.13'), 2: mpf('.42'), 3: mpf('.71'), 4: mpf('.05')}


def bracket(nu, q, a12, a13):
    """One sector of the LOOP.md integrand in the closed nome q; gluons 3, 4 sit half a period away from 1, 2."""
    a14 = -a12 - a13
    slope = jtheta(1, 0, q, 1) * pi
    shifted = {1: 4, 4: 1, 2: 3, 3: 2}
    th = lambda n, w: jtheta(n, pi * w, q)

    def P(i, j):
        return -diff(lambda y: mp.log(th(1, y)), x[i] - x[j], 2)

    def S(i, j):
        crossed = (i in (1, 2)) != (j in (1, 2))
        top, bottom = (shifted[nu], 4) if crossed else (nu, 1)
        return th(top, x[i] - x[j]) * slope / (jtheta(nu, 0, q) * th(bottom, x[i] - x[j]))
    # common sign of the crossed products from the half-period shift; the quartic identity printed below tests it
    c = -1 if nu in (2, 3) else 1
    s, r = S(1, 2), S(3, 4)
    return re(jtheta(nu, 0, q) ** 4 * (
        P(1, 2) * P(3, 4) - a12 * r ** 2 * P(1, 2) - a12 * s ** 2 * P(3, 4)
        + s * r * (a12 ** 2 * s * r - c * a13 ** 2 * S(1, 3) * S(2, 4) + c * a14 ** 2 * S(1, 4) * S(2, 3))))


print('1. Loop integrand at small theta nome q (order q^0: tachyon; order q^1: massless)')
a12, a13 = mpf('.37'), mpf('.81')
tachyon = (1 - a12) ** 2 * pi ** 4 / (sin(pi * (x[1] - x[2])) * sin(pi * (x[3] - x[4]))) ** 2
for q in (mpf('.03'), mpf('1e-5')):
    b = {n: bracket(n, q, a12, a13) for n in (2, 3, 4)}
    square = [(bracket(n, q, 0, 1) + bracket(n, q, 0, -1) - 2 * bracket(n, q, 0, 0)) / (2 * pi ** 4 * q) for n in (3, 4, 2)]
    print('  q = %s, nu = 3, 4, 2: tachyon %s; a13^2 term at a12 = 0 %s; (3 - 2 - 4)/(theta_1p^4 a13 a14) = %s' % (
        nstr(q, 2), [nstr(b[n] / tachyon, 6) for n in (3, 4, 2)], [nstr(y, 6) for y in square],
        nstr((b[3] - b[2] - b[4]) / ((jtheta(1, 0, q, 1) * pi) ** 4 * a13 * (-a12 - a13)), 12)))

print('2. Bookkeeping of known spectra: o, v count +1; s, c count -1 (images n* unfolded)')
models = {
    'type I, Sugimoto': (['n'], {('n', 'n'): 'vs'}),
    "0'B, U(n)": (['n', 'n*'], {('n', 'n*'): 'v', ('n', 'n'): 's', ('n*', 'n*'): 's'}),
    "0'B, U(m) x U(n), hep-th/0204089 (179)": (['m', 'm*', 'n', 'n*'], {('m', 'm*'): 'v', ('n', 'n*'): 'v', ('m', 'm'): 'c', ('m*', 'm*'): 'c',
        ('n', 'n'): 'c', ('n*', 'n*'): 'c', ('m', 'n'): 's', ('m*', 'n*'): 's', ('m', 'n*'): 'o', ('m*', 'n'): 'o'}),
    'type I with D9-antiD9': (['p', 'm'], {('p', 'p'): 'vs', ('m', 'm'): 'vs', ('p', 'm'): 'oc'}),
    'type 0B, D9 and D9 prime': (['p', 'm'], {('p', 'p'): 'v', ('m', 'm'): 'v', ('p', 'm'): 's'}),
    'type 0 orientifold, one stack': (['n'], {('n', 'n'): 'v'}),
    'U(N)^4 cycle + U(2N), TENDIM.md': (list('abcde'), {**{(i, i): 'v' for i in 'abcde'}, **{tuple(p): 's' for p in ('ab', 'bc', 'cd', 'da')}}),
}
value = {'o': 1, 'v': 1, 's': -1, 'c': -1}
for name, (stacks, strings) in models.items():
    residue = {}
    for i, j in product(stacks, repeat=2):
        key = i[0] + j[0]
        found = strings.get((i, j), strings.get((j, i), ''))
        residue[key] = residue.get(key, 0) + sum(value[k] for k in found)
    print('  %-40s %s; open tachyon: %s' % (name, residue, any('o' in s for s in strings.values())))

print('3. Colour-disjoint traces from explicit generators')
n, h = 8, 4
E = lambda i, j: np.outer(np.eye(n)[i], np.eye(n)[j]).astype(complex)
form = np.kron(np.array([[0, 1], [-1, 0]]), np.eye(h))
so = lambda i, j: 1j * (E(i, j) - E(j, i)) / 2 ** .5
usp = lambda i, j: (E(i, j) + E(j, i) - E(h + j, h + i) - E(h + i, h + j)) / 2
flip = np.eye(n * n).reshape(n, n, n, n).transpose(1, 0, 2, 3).reshape(n * n, n * n)
for name, s, t, g in (('SO', so(0, 1), so(2, 3), np.eye(n)), ('USp', usp(0, 1), usp(2, 3), form)):
    assert all(np.allclose(T.T @ g + g @ T, 0) for T in (s, t))
    both = lambda T: np.kron(T, np.eye(n)) + np.kron(np.eye(n), T)
    W = both(s) @ both(s) @ both(t) @ both(t)
    strip, moebius = np.trace(W).real / 2, np.trace(flip @ W).real / 2
    print('  %s: tr T^2 %.2f, strip %.3f, Moebius %.3f' % (name, np.trace(s @ s).real, strip, moebius))

print('4. tr F^6 if some string ends carry no gauge index (dropping the last clause of G1)')
rng = np.random.default_rng(1)


def single_trace(weights, n, unitary):
    """Coefficient of tr F^6 in the anomaly, fitted over random Cartan F; weights(x) lists (chirality, eigenvalues)."""
    rows, values = [], []
    for _ in range(40):
        y = rng.normal(size=n if unitary else n // 2)
        x = y if unitary else np.concatenate([y, -y, np.zeros(n % 2)])
        p = [(x ** k).sum() for k in range(7)]
        rows.append([p[6], p[1] * p[5], p[2] * p[4], p[3] ** 2, p[2] ** 3])
        values.append(sum(c * (np.asarray(w) ** 6).sum() for c, w in weights(x)))
    return np.linalg.lstsq(np.array(rows), np.array(values), rcond=None)[0][0]


pairs = lambda x: [x[i] + x[j] for i in range(len(x)) for j in range(i)]
print('  SO(32 - k), antisymmetric + k vectors:', [(32 - k, round(single_trace(lambda x: [(1, pairs(x)), (k, x)], 32 - k, False), 6) + 0.) for k in range(4)])
print('  U(N), adjoint - N (N + conj):', [(m, round(single_trace(lambda x: [(1, np.subtract.outer(x, x)), (-len(x), x), (-len(x), -x)], m, True), 6) + 0.) for m in (6, 9, 13)])

print('5. Strength from brane tensions; numbers are pi^7 kappa^2 alpha^2 / g^4 for -F^2/4, tr T^2 = 1/2 in U(N)')
# g_D^2 = (2 pi)^7 g_s a^3, kappa_II^2 = (2 pi)^7 g_s^2 a^4 / 2, canonical g^2 = 2 g_D^2
two = F(1, 2) * 2 ** 7 / (4 * F(2) ** 14)
zero = two / 2
# orientifold: half the covering action, so 1/kappa^2 is halved; brane plus image leaves 1/g^2 unchanged
print('  type II U(N) %s, type I %s, 0\'B U(32) %s; 1/(4 (2 pi)^7) gives %s' % (two, 2 * two, 2 * zero, F(1, 4 * 2 ** 7)))
