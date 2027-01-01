"""Attack on Theorems PP and QQ of tendim/RANK.md. Usage: python -B -X utf8 check.py (under a minute)"""
from itertools import combinations, product
import numpy as np
import sympy as sp

# ---------------------------------------------------------------- 1. Ward identity as a differential operator
# F(x) = F_abcd x^a x^b x^c x^d. Then 4 D^2_ii F = (2-k)F + (4-k) x_i d_i F + x^2 d_i^2 F.
print('1. Averaged torus equation as an operator')
xi, xj, xl = X = sp.symbols('xi xj xl')


def torus_operator(F, k, ms, p=-1):
    """Geodesic Laplacian minus radius terms (F ~ exp(p sum rho)) minus index rotations; ms = the k Kaluza-Klein variables."""
    d = sp.diff
    x2 = sum(v**2 for v in X) + sum(m**2 for m in ms)
    out = (2 - k) * F + (4 - k) * xi * d(F, xi) + x2 * d(F, xi, 2) - k * p * F
    for m in ms:
        rot = lambda G: xi * d(G, m) - m * d(G, xi)
        out -= rot(rot(F))
    return sp.expand(out)


mons4 = list(sp.itermonomials(X, 4, 4))
co = sp.symbols('f0:%d' % len(mons4))
G4 = sum(c * m for c, m in zip(co, mons4))
for kk in range(1, 7):
    ms = sp.symbols('m1:%d' % (kk + 1))
    assert sp.expand(torus_operator(G4, kk, ms) - sp.diff((xi**2 + xj**2 + xl**2) * G4, xi, 2)) == 0
print('  for every quartic F without KK indices, k = 1..6:  L F = d_i^2 (x^2 F).  So 30 = 6*5, no k, and the averaged')
print('  equation is d_i^2 [x^2 F - (1/30) sum (Q.x)^6] = 0: the factorisation X4 X8 of the 10d gauge hexagon anomaly')

# ---------------------------------------------------------------- 2. KK components: assumed or forced?
print('2. Components with a KK index: solve the averaged system instead of assuming zero')
for kk in range(1, 7):
    ms = sp.symbols('m1:%d' % (kk + 1))
    M2, M4 = sum(m**2 for m in ms), sum(m**4 for m in ms)
    basis = [xi**4, xi**2 * xj**2, xj**4, xi**2 * M2, xj**2 * M2, M2**2] + ([M4] if kk > 1 else [])
    c = sp.symbols('c0:%d' % len(basis))
    F = sum(a * b for a, b in zip(c, basis))
    eq = torus_operator(F, kk, ms).subs(xl, 0) - 30 * xi**4 - sp.Symbol('n') * xi**2 * xj**2 - sp.Symbol('n2') * xj**4      # two sheets
    sol = sp.solve(sp.Poly(eq, *X, *ms).coeffs(), c, dict=True)
    s = {b: sp.simplify(sol[0].get(a, a)) for a, b in zip(c, basis)}
    print('  k = %d: F_iimm, F_jjmm, F_mmmm, F_mmnn parts =' % kk, [s[b] for b in basis[3:]], '; x_i^4:', s[xi**4], '; x_i^2 x_j^2:', s[xi**2 * xj**2])
t = torus_operator((sum(v**2 for v in X) + sp.Symbol('m1')**2)**2, 1, [sp.Symbol('m1')], 0)
print('  a tree term (x^2)^2, p = 0, k = 1: x_i^4 coefficient', sp.Poly(t, *X, sp.Symbol('m1')).coeff_monomial(xi**4), '(not 30: F_iimm = F_iiii/3 there)')
k, p = sp.symbols('k p')
print('  own coefficient for general p: 30 - k(p+1); the average equation then says a ~ 1/V, i.e. p = -1, unless it vanishes.')
print('  other root p = 2-k gives', sp.expand(30 - k * (3 - k)), 'with discriminant', sp.discriminant(30 - 3 * k + k**2, k), '(never 0): excluded without strings')

# ---------------------------------------------------------------- 3. Narain integral, exact numerics
print('3. One-loop lattice integral on T^k: second derivative in A at fixed radii (winding sectors < exp(-40))')
xs, ws = np.polynomial.legendre.leggauss(14)
t1s, w1 = (xs + 1) / 4, ws / 2            # t1 -> -t1 is complex conjugation
ug, uw = np.polynomial.legendre.leggauss(24)
Q = np.arange(-6, 6.5, .5)
integer = Q == np.round(Q)


def cells(top=3.):
    """tau, weight, and for each theory the coefficient tables rest0(Q), rest2(Q) including 1/eta^24."""
    n, h = np.arange(-9, 10), np.arange(-9, 9) + .5
    for t1, wt in zip(t1s, w1):
        b = np.sqrt(1 - t1**2)
        L = np.log(top / b)
        for y, wy in zip((ug + 1) / 2, uw / 2):
            t = b * np.exp(L * y)
            tau = t1 + 1j * t
            q = np.exp(2j * np.pi * tau)
            g3, gh = np.exp(1j * np.pi * tau * n * n), np.exp(1j * np.pi * tau * h * h)
            sg = (-1.)**n
            th = [(g3.sum(), (n * n * g3).sum()), ((sg * g3).sum(), (sg * n * n * g3).sum()), (gh.sum(), (h * h * gh).sum())]
            eta = q * np.prod([(1 - q**m)**24 for m in range(1, 30)])
            s4 = np.cos(np.pi * Q)

            def rest(N, second):
                f = [a**(N - 1) * d if second else a**N for a, d in th]
                return np.where(integer, (f[0] + s4 * f[1]) / 2, f[2] / 2)
            E = lambda second: sum((a**7 * d if second else a**8) for a, d in th) / 2
            tab = {'SO(32)': (rest(15, 0), rest(15, 1)), 'E8 same': (rest(7, 0) * E(0), rest(7, 1) * E(0)), 'E8 other': (rest(7, 0) * E(0), rest(7, 0) * E(1))}
            yield t, wt * wy * L / t, np.exp(1j * np.pi * tau * Q * Q) / eta, tab


CELLS = list(cells())
ROOTS = {'SO(32)': {1.: (30, 2), 0.: (420, 56)}, 'E8 same': {1.: (14, 2), .5: (64, 16), 0.: (84 + 240, 24)}, 'E8 other': {1.: (14, 0), .5: (64, 0), 0.: (84 + 240, 60)}}


def lattice(name, k, R, A, mm=False):
    """(F_iiii, F_iijj) with a common factor dropped; with mm the pair (F_iiii, F_iimm), m = direction 1."""
    A = np.asarray(A, float)
    n = np.arange(-int(4 * R) - 5, int(4 * R) + 6)
    d2 = (n[None, None] - Q[:, None, None] * A[None, :, None])**2 / (2 * R * R)     # p^2 per direction: Q, m, n
    out = np.zeros(2)

    def add(t, w, z, r0, r2):
        v = 1 / (4 * np.pi * t)
        e = np.exp(-2 * np.pi * t * d2)
        g = e.sum(2)
        G = t**(k / 2) * g.prod(1)
        a = (z * G * r0 * (Q**4 - 6 * v * Q**2 + 3 * v * v)).sum()
        if mm:
            G1 = t**(k / 2) * g[:, 1:].prod(1) * ((2 * d2[:, 0] / 2 - v) * e[:, 0]).sum(1)
            b = (z * G1 * r0 * (Q**2 - v)).sum()
        else:
            b = (z * G * (Q**2 - v) * (r2 - v * r0)).sum()
        return w * np.array([a.real, b.real])
    for t, w, z, tab in CELLS:
        out += add(t, w, z, *tab[name])
    # t > 3: roots and the 24 oscillator states only
    r0, r2 = np.zeros(len(Q)), np.zeros(len(Q))
    for q0, (m0, m2) in ROOTS[name].items():
        for s in {q0, -q0}:
            r0[Q == s], r2[Q == s] = m0, m2
    r0[Q == 0] += 24
    L = np.log(1e5 / 3)
    for y, wy in zip((ug + 1) / 2, uw / 2):
        t = 3 * np.exp(L * y)
        out += add(t, wy * L / t, np.ones(len(Q)), r0, r2)
    return out


def laplacian(name, k, R, A, h=.08):
    f0, tot = lattice(name, k, R, A), np.zeros(2)
    for m in range(k):
        e = np.eye(k)[m] * h
        f = [lattice(name, k, R, A + s * e) for s in (-2, -1, 1, 2)]
        tot += (-f[0] + 16 * f[1] - 30 * f0 + 16 * f[2] - f[3]) / (12 * h * h)
    return 2 * R * R * tot, f0


for name in ('SO(32)', 'E8 same', 'E8 other'):
    for kk, A in ((1, [.5]), (2, [.5, .3])):
        row = []
        for R in (4, 8):
            lap, f = laplacian(name, kk, R, np.array(A))
            row.append('R=%d: %.4f, 48F/a %.4f, 2nd eq. %.4f' % (R, lap[0] / f[0], 6 * f[1] / f[0], lap[1] / (2 * f[0] + 12 * f[1]) if name != 'E8 other' else lap[1] / f[0]))
        print('  %-8s k=%d  Lap a/a -> 30; ' % (name, kk), ' | '.join(row))
print('  (2nd eq. = Lap F_iijj / (a/4 + 12 F_iijj) -> 1; for "E8 other" both terms cancel, so Lap F_iijj / F_iiii -> 0)')
for R in (4, 8, 16):
    f = np.mean([lattice('SO(32)', 1, R, [x], True) for x in (np.arange(16) + .5) / 16], axis=0)
    print('  average F_iimm/F_iiii on a circle, R = %d: %.2e;  at A = 1/2: %.2e' % (R, f[1] / f[0], (lambda g: g[1] / g[0])(lattice('SO(32)', 1, R, [.5], True))))

# ---------------------------------------------------------------- 4. Non-negative mixing is not needed
print('4. Third component x_i^2 x_j^2 x_l^2: with two-sheet states F_ij + F_il + F_jl = 0 for all triples')
for r in range(3, 9):
    pairs = {c: n for n, c in enumerate(combinations(range(r), 2))}
    M = np.zeros((len(list(combinations(range(r), 3))), len(pairs)))
    for row, tr in enumerate(combinations(range(r), 3)):
        for c in combinations(tr, 2):
            M[row, pairs[c]] = 1
    print('  r = %d: %d free average mixings' % (r, len(pairs) - np.linalg.matrix_rank(M)))


def roots(kind, n):
    e = np.eye(n + 1 if kind == 'A' else n)
    if kind == 'A':
        return [e[a] - e[b] for a in range(n + 1) for b in range(n + 1) if a != b]
    R = [s * e[a] + u * e[b] for a, b in combinations(range(n), 2) for s, u in product((1, -1), repeat=2)]
    if kind == 'E':
        R += [np.array(v) / 2 for v in product((1, -1), repeat=8) if np.prod(v) > 0]
    return R


E8 = np.array(roots('E', 8))
SYSTEMS = {'A%d' % n: np.array(roots('A', n)) for n in range(1, 18)} | {'D%d' % n: np.array(roots('D', n)) for n in range(4, 20)}
SYSTEMS |= {'E8': E8, 'E7': E8[np.abs(E8 @ np.r_[1, 1, np.zeros(6)]) < 1e-9], 'E6': E8[(np.abs(E8[:, 0] - E8[:, 1]) < 1e-9) & (np.abs(E8[:, 1] - E8[:, 2]) < 1e-9)]}
rng = np.random.default_rng(1)


def null_points(R, count=6):
    """Complex points of the span of the roots with x.x = 0."""
    B = np.linalg.svd(R)[2][:np.linalg.matrix_rank(R)]
    for _ in range(count):
        if len(B) == 1:
            yield 0 * B[0]
            continue
        u, v = rng.normal(size=(2, len(B)))
        u /= np.linalg.norm(u)
        v -= u * (u @ v)
        yield (u + 1j * v / np.linalg.norm(v)) @ B


good = [s for s, R in SYSTEMS.items() if max(abs(((R @ z)**6).sum()) for z in null_points(R)) < 1e-6]
print('  simple simply laced systems (rank < 20) whose sum (Q.x)^6 is divisible by x^2:', good)


def spread(R):
    B = np.linalg.svd(R)[2][:np.linalg.matrix_rank(R)]
    v = [((R @ (u @ B / np.linalg.norm(u)))**6).sum() for u in rng.normal(size=(8, len(B)))]
    return max(v) / min(v) - 1


print('  sum (Q.x)^6 proportional to (x^2)^3 (needed when there is a second factor):', [s for s in good if spread(SYSTEMS[s]) < 1e-9])
print('  hence with uniform densities: A1, A1+A1, E8, E8+E8, D16; largest rank 16; extra neutral sheets excluded unless a = 0')
u, v, w = sp.symbols('u v w')
assert sp.rem(u**3 + v**3, u + v, u) == 0 and sp.rem(u**3 + v**3 + w**3, u + v + w, u) != 0

# ---------------------------------------------------------------- 5. PP part 2 is the anomaly polynomial
print('5. Part 2 against the quotient of sum (Q.x)^6 by x^2')
for name, R, N in (('SO(32)', SYSTEMS['D16'], 16), ('SO(30)', SYSTEMS['D15'], 15), ('E8 same factor', E8, 8)):
    q, qj = R[:, 0], R[:, 1]
    mix = (15 * (q**4 * qj**2).sum() / (q**6).sum() - 1) / 48
    trip = 30 * (R[:, 0]**2 * R[:, 1]**2 * R[:, 2]**2).sum() / (q**6).sum() / 48
    print('  %-15s F_ij/a = %.5f; triple equation needs F_ij = %.5f %s' % (name, mix, trip, '' if abs(mix - trip) < 1e-9 else '<- INCONSISTENT although PP allows it'))

# ---------------------------------------------------------------- 6. Orientifolds
print('6. Orientifolds: number r from the tadpole, then KNOWN ranks (quoted)')
known = {1: {17, 9, 1}, 2: {18, 10, 2}, 3: {19, 11, 7, 5, 3, 1}}
for kk in (1, 2, 3):
    rk = {pl: 16 - pl * 2**(5 - kk) + kk for pl in range(0, 2**(kk - 1) + 1)}
    print('  k = %d: rank r + k for 0, 1, ... O+ planes:' % kk, [(r, 'known' if r in known[kk] else 'NOT a known theory') for r in rk.values()])

# ---------------------------------------------------------------- 7. QQ
print('7. QQ: exact radius (geodesic ball) against sqrt(2 k delta/lambda)')
from scipy.integrate import solve_ivp
for kk in range(1, 6):
    lam = 30 - 5 * kk
    s = solve_ivp(lambda r, y: [y[1], lam * y[0] - (kk - 1) / np.tanh(r) * y[1]], (1e-6, 6), [1, lam * 1e-6 / kk], rtol=1e-10, atol=1e-12, dense_output=True)
    r = np.linspace(1e-6, 6, 200001)
    A = s.sol(r)[0]
    print('  k = %d:' % kk, ', '.join('delta %.2g: %.4f (%.4f)' % (d, np.interp(1 + d, A, r), (2 * kk * d / lam)**.5) for d in (.01, .1, 1)))
