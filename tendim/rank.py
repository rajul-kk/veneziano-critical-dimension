"""Checks for RANK.md: torus coefficients 30 and 12, average mixing in heterotic strings, orientifold counts. Usage: python -B -X utf8 rank.py (seconds)"""
from itertools import combinations, permutations, product
import numpy as np
import sympy as sp

k, s, th = sp.symbols('k s theta')


def rhs(e, abcd):
    """4 x the right side of the Ward identity for e = f, as {component: coefficient}."""
    out = {}
    for a, b, c, g in permutations(abcd):
        for key, v in (((a, b, c, g), (2 - k) / 4), ((b, c, g, e), (4 - k) * int(e == a)), ((c, g, e, e), 3 * int(a == b))):
            key = ''.join(sorted(key))
            out[key] = out.get(key, 0) + sp.sympify(v) / 6
    return out


def rotated(abcd, m):
    """Second derivative at 0 of the component when i turns into m, i.e. index terms of a Wilson-line shift."""
    out = {}
    for choice in product((0, 1), repeat=4):
        w, idx = sp.Integer(1), ''
        for x, c in zip(abcd, choice):
            table = {'i': (('i', sp.cos(th)), (m, sp.sin(th))), m: ((m, sp.cos(th)), ('i', -sp.sin(th)))}.get(x, ((x, 1), (x, 0)))
            idx, w = idx + table[c][0], w * table[c][1]
        key = ''.join(sorted(idx))
        out[key] = out.get(key, 0) + sp.diff(w, th, 2).subs(th, 0)
    return out


# 1. Torus Laplacian = geodesic Laplacian - sum of radius derivatives (F ~ exp(s sum rho)) - index rotations.
def torus(abcd):
    """Coefficients of the torus Laplacian / kappa^2, for components without KK indices m, n on the right (they vanish)."""
    out = dict(rhs('i', abcd))
    out[''.join(sorted(abcd))] = out.get(''.join(sorted(abcd)), 0) - k * s
    special = 1 if 'm' in abcd else 0
    for m, count in (('m', 1), ('n', k - 1)) if special else (('m', k),):
        for key, v in rotated(abcd, m).items():
            out[key] = out.get(key, 0) - count * v
    return {x: sp.expand(v) for x, v in out.items() if sp.expand(v) != 0}


roots = sp.solve(sp.expand(s ** 2 + (k - 1) * s - rhs('m', 'iiii')['iiii']), s)
print('radius exponent from e = f = m:', roots)
assert -1 in roots
for abcd in ('iiii', 'iijj', 'iimm'):
    t = {x: sp.expand(v.subs(s, -1)) for x, v in torus(abcd).items()}
    print('  torus Laplacian of', abcd, {x: v for x, v in t.items() if v != 0})
    pure = {x: v for x, v in t.items() if 'm' not in x and 'n' not in x and v != 0}
    assert pure == {'iiii': {'iiii': 30}, 'iijj': {'iiii': 2, 'iijj': 12}, 'iimm': {}}[abcd]

# 2. Averages over the torus of Wilson lines: ten-dimensional heterotic integrals against the root count.
n = np.arange(-9, 10)


def sectors(t, N):
    """Moments 0, 2, 4 of one charge in the O + S lattice of N fermion pairs: list over (sign or shift)."""
    out = []
    for shift, sign in ((0, 1), (0, -1), (.5, 1)):
        x = n + shift
        out.append([sum(sign ** abs(int(a)) * v ** p * np.exp(1j * np.pi * t * v * v) for a, v in zip(n, x)) for p in (0, 2, 4)])
    z = lambda c: .5 * sum(w[0] ** (N - len(c)) * np.prod([w[p // 2] for p in c], axis=0) for w in out)
    return z(()), z((2,)), z((4,)), z((2, 2))


def moments(t, name):
    if name == 'SO(32)':
        return sectors(t, 16) + (None,)
    a = sectors(t, 8)
    return a[0] ** 2, a[1] * a[0], a[2] * a[0], a[3] * a[0], a[1] ** 2


g, w = np.polynomial.legendre.leggauss(60)
t1 = .5 * g[:, None]
lo = np.sqrt(1 - t1 ** 2)


def integrate(f):
    """Integral over the part of the fundamental domain below t2 = 1."""
    t2 = lo + (1 - lo) * (g[None] + 1) / 2
    return (f(t1 + 1j * t2) * .5 * w[:, None] * w[None] * (1 - lo) / 2 / t2 ** 2).sum().real


def average(name):
    def f(which):
        def h(t):
            q, v = np.exp(2j * np.pi * t), 1 / (4 * np.pi * t.imag)
            m = moments(t, name)
            delta = q * np.prod([(1 - q ** l) ** 24 for l in range(1, 40)], axis=0)
            p = m[2] - 6 * v * m[1] + 3 * v ** 2 * m[0] if which == 'iiii' else (m[3] if which == 'same' else m[4]) - 2 * v * m[1] + v ** 2 * m[0]
            return p / delta
        return h
    # constant terms above t2 = 1: 480 roots, 504 = 480 + 24 states; sums of Q_i^2, Q_i^4, Q_i^2 Q_j^2 over the roots
    R = roots_of(name)
    c = {'iiii': (R[:, 0] ** 4).sum(), 'same': (R[:, 0] ** 2 * R[:, 1] ** 2).sum(), 'other': (R[:, 0] ** 2 * R[:, -1] ** 2).sum()}
    q2 = (R[:, 0] ** 2).sum()
    out = {}
    for which in ('iiii', 'same') + (('other',) if name != 'SO(32)' else ()):
        A, B = (6, 3) if which == 'iiii' else (2, 1)
        out[which] = integrate(f(which)) + c[which] - A * q2 / (4 * np.pi) / 2 + B * 504 / (16 * np.pi ** 2) / 3
    return out


def roots_of(name):
    N = 16 if name == 'SO(32)' else 8
    R = []
    for a, b in combinations(range(N), 2):
        for x, y in product((1, -1), repeat=2):
            v = np.zeros(N)
            v[a], v[b] = x, y
            R.append(v)
    if N == 8:
        R += [np.array(v) / 2 for v in product((1, -1), repeat=8) if np.prod(v) > 0]
        R = [np.r_[v, 0 * v] for v in R] + [np.r_[0 * v, v] for v in R]
    return np.array(R, float)


def predicted(R, j):
    """(15 n_ij/N_i - 1)/48 with n, N the charge densities: Q_i^4 or Q_i^2 Q_j^2, times Q_i^(2-k), times Q_i^k points."""
    q = np.abs(R[:, 0])
    return (15 * (q ** 4 * R[:, j] ** 2).sum() / (q ** 6).sum() - 1) / 48


for name in ('SO(32)', 'E8xE8'):
    av, R = average(name), roots_of(name)
    for which, j in (('same', 1), ('other', -1)):
        if which in av:
            got, want = av[which] / (8 * av['iiii']), predicted(R, j)
            print('%s, %s factor: average F_iijj/a = %.10f, from the charge count %.10f' % (name, which, got, want))
            assert abs(got - want) < 1e-8

# 3. Orientifolds of T^k with r free sheets: O+ planes (image charge 2, weight 2^(6-k)) and stuck half sheets (weight 1).
for kk in range(1, 7):
    for plus in range(0, 2 ** kk):
        for stuck in range(0, 33):
            twice_r = 32 * (2 ** kk - 2 * plus) / 2 ** kk - stuck      # tadpole: images + stuck = 32 (O- minus O+)/2^k
            if twice_r >= 2 and twice_r % 2 == 0:
                assert twice_r - 2 + plus * 2 ** (6 - kk) + stuck == 30
print('orientifolds: total charge seen by one sheet is 30 for every number of O+ planes and stuck half sheets, k = 1..6')
