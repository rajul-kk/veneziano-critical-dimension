"""Four gluons on one edge: closed-channel limits, Moebius/strip ratio, colour. Usage: python -B -X utf8 oneedge.py"""
from itertools import combinations_with_replacement as cwr
import numpy as np
from mpmath import mp, mpf, mpc, jtheta, exp, pi, sin, log, gamma, diff, nstr

mp.dps = 30
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def bracket(P, S, a):
    """Bracket of LOOP.md, pairs numbered from 0."""
    return (P[0, 1] * P[2, 3] - a[2, 3] * S[2, 3] ** 2 * P[0, 1] - a[0, 1] * S[0, 1] ** 2 * P[2, 3]
            + S[0, 1] * S[2, 3] * (a[0, 1] * a[2, 3] * S[0, 1] * S[2, 3]
                                   - a[0, 2] * a[1, 3] * S[0, 2] * S[1, 3] + a[0, 3] * a[1, 2] * S[0, 3] * S[1, 2]))


def kinematics(s, t):
    u = -s - t
    return {(0, 1): s, (2, 3): s, (0, 3): t, (1, 2): t, (0, 2): u, (1, 3): u}


def term(nu, tau, pos, a, shift=0):
    """theta_nu^4/eta^12 times the bracket. shift = zero-mode part of the propagator, added to P."""
    q = exp(1j * pi * tau)
    d0 = pi * jtheta(1, 0, q, 1)
    th = jtheta(nu, 0, q)
    P, S = {}, {}
    for i, j in PAIRS:
        w = pi * (pos[i] - pos[j])
        t0, t1, t2 = (jtheta(1, w, q, k) for k in range(3))
        P[i, j] = -pi ** 2 * (t2 / t0 - (t1 / t0) ** 2) + shift
        S[i, j] = jtheta(nu, w, q) * d0 / (th * t0)
    return th ** 4 / (d0 / (2 * pi)) ** 4 * bracket(P, S, a)


a = kinematics(mpf('.37'), mpf('.81'))
y = [mpf(0), mpf('.17'), mpf('.41'), mpf('.78')]
print('1. closed-channel pieces / pi^4 on one edge; a13 a14 =', nstr(a[0, 2] * a[0, 3], 8))
for l in (1, 3):
    v = {n: term(n, 1j * l, y, a) / pi ** 4 for n in (2, 3, 4)}
    print('  l=%d  NS=(3-4)/2: %s  RR=-(2)/2: %s  sum %s = -16 a13 a14 = %s' % (
        l, nstr((v[3] - v[4]).real / 2, 10), nstr(-v[2].real / 2, 10),
        nstr((v[3] - v[4] - v[2]).real / 2, 12), nstr(-16 * a[0, 2] * a[0, 3], 12)))

print('2. same from the OPEN channel; integrands without measure')
l = mpf(3)
T = 1 / l
v = {n: term(n, 1j * T, [1j * T * x for x in y], a, -2 * pi / T) for n in (2, 3, 4)}
strip_ns, strip_f = (v[3] - v[4] - v[2]) / 2 / pi ** 4, -v[2] / 2 / pi ** 4
strip_v = (v[3] - v[4]) / 2 / pi ** 4
T = 1 / (4 * l)
v = {n: term(n, 1j * T + mpf(1) / 2, [2j * T * x for x in y], a, -2 * pi / T) for n in (2, 3, 4)}
moeb_v, moeb_f = (v[3] - v[4]) / 2 / pi ** 4, -v[2] / 2 / pi ** 4
c = {n: term(n, 1j * l, y, a) / pi ** 4 for n in (2, 3, 4)}
ns, rr = (c[3] - c[4]) / 2, -c[2] / 2
print('  strip v+f (open) / closed total      ', nstr(strip_ns / (ns + rr), 10))
print('  Moebius v integrand / strip NS massless', nstr(moeb_v / ns, 10))
print('  Moebius f integrand / strip RR massless', nstr(moeb_f / rr, 10))
print('  measure by hand, T^-2 dT dx^4: Moebius/strip = 4 (T = 1/4l) x 2^4 (dx = 2 dy) = 64; colour N and eps/2 => N + 32 eps')

print('3. spinor part as a total derivative (least squares over cubic polynomials in cot)')
rng = np.random.default_rng(1)
s, t = .37, .81
A = {k: float(x) for k, x in kinematics(s, t).items()}
X = np.sort(rng.random((900, 4)), axis=1)
X = X[np.min(np.diff(X, axis=1), axis=1) > .05]
C = {}
for i, j in PAIRS:
    C[i, j] = 1 / np.tan(np.pi * (X[:, i] - X[:, j]))
    C[j, i] = -C[i, j]
A.update({(j, i): x for (i, j), x in list(A.items())})
cols = []
for deg in (1, 3):
    for mono in cwr(PAIRS, deg):
        m = np.prod([C[p] for p in mono], axis=0)
        for i in range(4):
            dm = 0
            for k, p in enumerate(mono):
                if i in p:
                    rest = np.prod([C[r] for r in mono[:k] + mono[k + 1:]], axis=0)
                    dm = dm - (1 if p[0] == i else -1) * (1 + C[p] ** 2) * rest
            cols.append(dm + m * sum(A[i, j] * C[i, j] for j in range(4) if j != i))
M = np.array(cols).T
one = np.ones((len(X), 1))
P = {p: 1 + C[p] ** 2 for p in PAIRS}
cot = {p: C[p] for p in PAIRS}
sn = {p: 1 / np.sin(np.pi * (X[:, p[0]] - X[:, p[1]])) for p in PAIRS}
pt = (sn[0, 1] * sn[1, 2] * sn[2, 3] * sn[0, 3])[:, None]


def fit(target, extra):
    B = np.hstack([M] + extra)
    w = 1 / np.linalg.norm(B, axis=1)
    n = np.linalg.norm(B * w[:, None], axis=0)
    sol = np.linalg.lstsq(B * w[:, None] / n, target * w, rcond=1e-11)[0]
    return np.linalg.norm((B * w[:, None] / n) @ sol - target * w) / np.linalg.norm(target * w), (sol / n)[-len(extra):] if extra else []


print('  points %d, functions %d' % M.shape)
print('  RR massless = total derivative:             residual %.1e' % fit(bracket(P, cot, A), [])[0])
print('  control, the constant 1 = total derivative: residual %.1e' % fit(one[:, 0], [])[0])
tach = bracket(P, sn, A)
print('  tachyon part = total derivative:            residual %.1e' % fit(tach, [])[0])
r, k = fit(tach, [one, pt])
print('  tachyon part = k1 + k2 /(s12 s23 s34 s41):  residual %.1e, k = %s, -a13 a14 = %.6f' % (r, k, -A[0, 2] * A[0, 3]))

print('4. integral of the constant over positions against d/d alpha\' of the tree')
s, t = .5, .7
g = rng.dirichlet(np.ones(4), 4000000)
S1 = [np.sin(np.pi * g[:, i]) for i in range(4)]
x = S1[0] * S1[2] / (np.sin(np.pi * (g[:, 0] + g[:, 1])) * np.sin(np.pi * (g[:, 1] + g[:, 2])))
f = x ** s * np.clip(1 - x, 0, 1) ** t / 6
B = lambda z: gamma(1 + z * s) * gamma(1 + z * t) / gamma(1 + z * (s + t))
print('  integral %.6f +- %.6f;  -(1/(2 pi^2 s t)) alpha\' dB/d alpha\' = %s' % (
    f.mean(), f.std() / 2000, nstr(-diff(B, 1) / (2 * pi ** 2 * s * t), 7)))

print('5. colour: Tr over (1 + eps Omega)/2 for SO(6), all gluons on one named edge')
n = 6
G = rng.normal(size=(4, n, n))
G = G - G.transpose(0, 2, 1)
W = G[0] @ G[1] @ G[2] @ G[3]
Om = np.eye(n * n).reshape(n, n, n, n).transpose(1, 0, 2, 3).reshape(n * n, n * n)
L, R = np.kron(W, np.eye(n)), np.kron(np.eye(n), W)
print('  /tr(T1T2T3T4): strip left %.3f, right %.3f (= N/2 each); twisted %.3f (= 1/2)' % tuple(
    np.trace(z) / np.trace(W) for z in (L / 2, R / 2, Om @ L / 2)))
