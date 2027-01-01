"""Checks of Prop A, Theorem B, Theorem C and Lemma 1 kinematics. Usage: python misc.py"""
import itertools, math
import numpy as np
from mpmath import mp, mpf, mpc, jtheta, exp, pi, log, nstr
rng = np.random.default_rng(11)


def t8(F):
    """t8 F1 F2 F3 F4 by single and double traces, mixed-index matrices."""
    tr = lambda *i: np.trace(np.linalg.multi_dot([F[j] for j in i]))
    return 8 * (tr(0, 1, 2, 3) + tr(0, 2, 1, 3) + tr(0, 1, 3, 2)) - 2 * (tr(0, 1) * tr(2, 3) + tr(0, 2) * tr(1, 3) + tr(0, 3) * tr(1, 2))


def singlet_norm(D):
    """SO(D-1) singlet part of the level-1 two-gluon residue, relative to the trace over all channels."""
    eta = np.diag([-1.] + [1.] * (D - 1))

    def F(sgn_e, n, e):
        k = sgn_e * .5 * np.r_[1, n]
        f = np.outer(k, np.r_[0, e])
        return (f - f.T) @ eta

    def frame(c):
        s = math.sqrt(1 - c * c)
        n = np.zeros(D - 1); n[0], n[1] = c, s
        m = np.zeros(D - 1); m[0], m[1] = -s, c
        return n, [m] + [np.eye(D - 1)[i] for i in range(2, D - 1)]
    n0, E0 = frame(1.)

    def K(c):
        n, E = frame(c)
        return sum(t8([F(1, n0, a), F(1, -n0, a), F(-1, n, b), F(-1, -n, b)]) for a in E0 for b in E)
    c = np.array([-.7, 0., .6])
    p = np.linalg.solve(np.vander(c, 3), [K(x) for x in c])
    check = np.polyval(p, .3) - K(.3)
    diag = sum(t8([F(1, n0, a), F(1, -n0, b), F(-1, n0, a), F(-1, -n0, b)]) for a in E0 for b in E0)
    return (p[2] + p[0] / (D - 1)) / diag, check / diag


print('A. singlet norm / trace, fit check:')
for D in range(5, 14):
    s, c = singlet_norm(D)
    print('  D', D, round(s, 8), ' over (10-D):', round(s / (10 - D), 8) if D != 10 else '-', ' check', '%.0e' % abs(c))

print('B. orbit algorithm: Im tau never falls and every start ends in K; lambda = 1.7, 3, 3.9')
for lam in (1.7, 3., 3.9):
    worst, low, steps = 0, 9, 0
    for _ in range(3000):
        t = complex(rng.uniform(-3, 3), 10 ** rng.uniform(-3, 0))
        for i in range(20000):
            y = t.imag
            t = complex(t.real - round(t.real), t.imag)
            v = -1 / t
            w = complex(v.real - lam * round(v.real / lam), v.imag)
            t = -1 / w
            worst = min(worst, t.imag - y)
            if abs(t.real) <= .5 + 1e-12 and w == v:
                break
        steps = max(steps, i)
    # smallest Im tau in K at |x| >= .05, i.e. away from the cusp 0: positive only if 2/lam > 1/2
    x = np.linspace(.05, .5, 1000)
    low = np.sqrt(np.maximum(2 * x / lam - x * x, 0)).min()
    print('  ', lam, 'largest drop of Im', worst, 'max steps', steps, 'min Im on K, |x|>.05:', round(low, 4))
mp.dps = 20
u = lambda t, D: log(abs(jtheta(3, 0, exp(2j * pi * t)) ** (2 - D))) + (1 - mpf(D) / 2) / 2 * log(t.imag)
print('  theta example, D = 10: u at 1/2 + iy (escapes at the third cusp):', [nstr(u(mpc(.5, y), 10), 5) for y in (.2, .1, .05, .03)])

print('C. residual of tr F^6 as a polynomial in lower even traces (0 = not independent)')
for name, r in (('SO(6)', 3), ('SO(7),USp(6)', 3), ('SO(8)', 4)):
    y = rng.normal(size=(60, r))
    p = {k: 2 * (y ** k).sum(1) for k in (2, 4, 6)}
    pf = y.prod(1)
    cols = [p[2] * p[4], p[2] ** 3] + ([pf ** 2] if name == 'SO(6)' else [])
    A = np.stack(cols, 1)
    c, *_ = np.linalg.lstsq(A, p[6], rcond=None)
    print('  ', name, 'columns p2p4, p2^3' + (', Pf^2' if name == 'SO(6)' else ''), 'residual', '%.1e' % np.abs(A @ c - p[6]).max(), np.round(c, 6))

print('D. Lemma 1 kinematics: n = 8, legs 2..7 with k+ = 0, transverse part null, eps.k = 0')
def null(dim=8):
    v = rng.normal(size=dim) + 1j * rng.normal(size=dim)
    a, b = v.real, v.imag
    b = b - a * (a @ b) / (a @ a)
    return a + 1j * b * np.linalg.norm(a) / np.linalg.norm(b)
dot = lambda a, b: -a[0] * b[1] - a[1] * b[0] + a[2:] @ b[2:]
targets = [1, 3, 2, 4, 2]      # masses^2 (alpha' M^2) asked for in the channels (1..j)
p = np.zeros(10, complex); p[0] = 1.3; p[2:] = rng.normal(size=8); p[1] = p[2:] @ p[2:] / (2 * p[0])
legs, tot = [p], p.copy()
for j in range(6):
    k = np.zeros(10, complex); k[2:] = null()
    want = targets[j] if j < 5 else 0
    # choose k^- so that -(tot + k)^2 = want
    k[1] = (want + dot(tot, tot) + 2 * tot[2:] @ k[2:]) / (2 * tot[0])
    legs.append(k); tot = tot + k
legs.append(-tot)
print('   on shell:', '%.0e' % max(abs(dot(k, k)) for k in legs), ' channel masses:', [round((-dot(sum(legs[:j]), sum(legs[:j]))).real, 8) for j in range(2, 7)])
B = []
for _ in range(60):
    k = null(); e = rng.normal(size=8) + 0j; e -= np.conj(k) * (e @ k) / (np.conj(k) @ k)
    B.append(np.outer(k, e)[np.triu_indices(8, 1)] - np.outer(e, k)[np.triu_indices(8, 1)])
print('   span of k^eps:', np.linalg.matrix_rank(np.array(B)), 'of 28')

print('E. zero-point energy and lowest states with 8 transverse DN directions (9-1 strings)')
z = {'bi': -1 / 24, 'bh': 1 / 48, 'fh': -1 / 48, 'fi': 1 / 24}
print('   NS', 8 * (z['bh'] + z['fi']), ' R', 8 * (z['bh'] + z['fh']))
print('F. tachyon charge matrix of type 0 branes (electric, magnetic): n_v - n_f per edge pair')
T = np.array([[1, -1], [-1, 1]]); print('   entries', T.tolist(), ' sum over boundary types', T.sum())
