"""Part of the pairs (n, gluon) that two gluons can make, from covariant five- and four-gluon correlators; no light cone, no Fock space. Usage: python -X utf8 kept.py S n [samples] [angles]

Psi = level-n state of 1, g, 4 (g the gluon that goes round); Phi_s = level-n state of two gluons with random momenta and polarisations s.
Kept = f G^+ f, f_s = <Phi_s|Psi>, G_st = <Phi_s|Phi_t>, averaged over a finite group that leaves Psi alone. Also the missing four-form at n = 2 in closed form."""
import itertools
import sys
import numpy as np
from math import pi, sqrt
from scipy.special import roots_jacobi, beta

S, n = float(sys.argv[1]), int(sys.argv[2]); M = int(sys.argv[3]) if len(sys.argv) > 3 else 300; NT = int(sys.argv[4]) if len(sys.argv) > 4 else 12
r2 = sqrt(2); eta = np.array([-1.] + [1.] * 9); dot = lambda a, b: (a * eta * b).sum(-1)
kk = (S - n) / (2 * sqrt(S)); PS = kk ** 7 / (2 * pi ** 3 * sqrt(S)) * pi ** 4 / 3


def pf(D, Z, idx):
    """Pfaffian by expansion; D, Z: dicts of contraction numerators and position factors"""
    if not idx: return 1.
    i, t = idx[0], 0.
    for q, j in enumerate(idx[1:]):
        t = t + (-1) ** q * D[i, j] * pf(D, Z, idx[1:q + 1] + idx[q + 2:])
    return t


def corr(kb, eb, zero, eg, kg):
    """<e_b.psi(inf) prod V(k, e, z) e_g.psi(0)|k_g>, momentum factors left out; zero = [(k, e, z)]"""
    N = len(zero); fer = {}; lab = [('b', eb, None)] + sum([[((i, 'k'), k, z), ((i, 'e'), e, z)] for i, (k, e, z) in enumerate(zero)], []) + [('g', eg, 0.)]
    for (a, va, za), (b, vb, zb) in itertools.combinations(lab, 2):
        fer[a, b] = 0. if a != 'b' and b != 'g' and a[0] == b[0] else dot(va, vb) * (1. if za is None else 1 / (za - zb))
    lin = [r2 * (dot(e, kg) / z + sum(dot(e, k2) / (z - z2) for j, (k2, _, z2) in enumerate(zero) if j != i)) for i, (k, e, z) in enumerate(zero)]
    tot = 0.
    for use in itertools.product((0, 1), repeat=N):                 # 1: fermion bilinear, 0: current
        J = [i for i in range(N) if not use[i]]
        def cur(J):
            if not J: return 1.
            i = J[0]; t = lin[i] * cur(J[1:])
            for j in J[1:]: t = t + dot(zero[i][1], zero[j][1]) / (zero[i][2] - zero[j][2]) ** 2 * cur([x for x in J[1:] if x != j])
            return t
        idx = ['b'] + sum([[(i, 'k'), (i, 'e')] for i in range(N) if use[i]], []) + ['g']
        tot = tot + r2 ** sum(use) * cur(J) * pf(fer, None, idx)
    return tot


NL = 12; lam = .35 * np.exp(2j * pi * np.arange(NL) / NL)
half = [(j, 1 if j in (0, NL // 2) else 2) for j in range(NL // 2 + 1)]
def coef(fun):
    """coefficient of lambda^n of a function real on the real axis"""
    return sum(m * (fun(lam[j]) * lam[j] ** (-n)).real for j, m in half) / NL


rng = np.random.default_rng(7); E = sqrt(n) / 2
v = rng.normal(size=(M, 9)); v /= np.linalg.norm(v, axis=1)[:, None]; e = rng.normal(size=(M, 2, 9)); e -= np.einsum('mai,mi,mj->maj', e, v, v)
pad = lambda x, t: np.concatenate([np.full(x.shape[:-1] + (1,), t), x], -1)
ka, kb, ea, eb = pad(v, 1.) * E, pad(-v, 1.) * E, pad(e[:, 0], 0.), pad(e[:, 1], 0.)

# Gram matrix averaged over signs and permutations of the last four axes
def gram(gv, g1, g2):
    def F(k, p): T = np.einsum('mi,mj->mij', k, p); return (T - T.transpose(0, 2, 1)) * eta
    A, B = F(ka, ea), F(kb, eb); k1, k2 = pad(gv, 1.) * E, pad(-gv, 1.) * E; C, D = F(k1, pad(g1, 0.)), F(k2, pad(g2, 0.))
    f = lambda X: X.reshape(M, -1); t2 = lambda X, Y: f(X) @ f(Y.transpose(0, 2, 1)).T
    AB, CD = A @ B, C @ D
    s4 = t2(AB, CD) + t2(AB, D @ C) + np.einsum('mab,mcd->mbcda', A, B).reshape(M, -1) @ np.einsum('mbc,mda->mbcda', C, D).reshape(M, -1).T
    s2 = np.outer(np.einsum('mij,mji->m', A, B), np.einsum('mij,mji->m', C, D)) + t2(A, C) * t2(B, D) + t2(A, D) * t2(B, C)
    x = v @ gv.T; p = np.ones_like(x)
    for i in range(1, n): p = p * (i - n * (1 - x) / 2)
    return (8 * s4 - 2 * s2) * p
G0 = gram(v, e[:, 0], e[:, 1])
# normalisation and sign of t8F^4 x polynomial against the correlator, on 40 pairs
i, j = rng.integers(M, size=(2, 40))
ref = coef(lambda l: l * corr(-kb[i], eb[i], [(-ka[i], ea[i], 1.), (ka[j], ea[j], l)], eb[j], kb[j]) * (1 - l) ** (-2 * dot(ka[i], ka[j])))
nor = ref / G0[i, j]; print('Gram normalisation %.6f, spread %.1e' % (nor.mean(), np.ptp(nor)))
G = 0
for perm in itertools.permutations(range(4)):
    for sg in itertools.product((1, -1), repeat=4):
        h = lambda x: np.concatenate([x[:, :5], x[:, 5:][:, list(perm)] * np.array(sg)], 1)
        G = G + gram(h(v), h(e[:, 0]), h(e[:, 1]))
G = (G + G.T) / 2 / 384 * nor.mean(); w, Q = np.linalg.eigh(G); r = int((w > 1e-9 * w[-1]).sum()); print('invariant part of S2: rank', r, 'of', M, 'samples, gap %.1e -> %.1e' % (w[-r] / w[-1], abs(w[:-r]).max() / w[-1])); assert r < M
Gi = Q[:, -r:] / np.sqrt(w[-r:])                                     # f G^+ f = |Gi^T f|^2

u = np.eye(10); q = sqrt(.5)                                         # axis 1 beam, axis 2 in the plane; unused axes 6..9
CFG = {(0, 0): (u[3], u[4], [(u[3], 1), (u[4], 1), (u[5], 5)]), (1, 0): (u[2], u[4], [(u[4], 1), (u[5], 6)]), (0, 1): (u[4], u[2], [(u[4], 1), (u[5], 6)]),
       (.5, .5): (q * (u[2] + u[3]), q * (u[2] - u[3]), [(u[3], 1), (u[5], 6)])}
cx, cw = np.polynomial.legendre.leggauss(NT); tot = 0.; closed = 0.
for c, wt in zip(cx, cw):
    s = sqrt(1 - c * c); k1, k4 = sqrt(S) / 2 * (u[0] + u[1]), sqrt(S) / 2 * (u[0] - u[1]); kg = -kk * (u[0] + c * u[1] + s * u[2]); P = k1 + k4 + kg
    m = sqrt(n); bo = P[1:] / m; g = P[0] / m
    L = lambda x: np.concatenate([(g * x[:, :1] + x[:, 1:] @ bo[:, None]), x[:, 1:] + x[:, :1] * bo + (x[:, 1:] @ bo)[:, None] * bo / (1 + g)], 1)
    Ka, Kb, Ea, Eb = map(L, (ka, kb, ea, eb)); T, U = -2 * dot(k1, kg), -2 * dot(k4, kg); assert abs(S + T + U - n) < 1e-9
    y, wy = roots_jacobi(n + 4, -U - 1, -T - 1); xs, wy = (1 + y) / 2, wy * 2. ** (T + U + 1); W = {}
    for key, (e1, e4, pol) in CFG.items():
        W[key] = 0.
        for eg, mult in pol + [(c * u[2] - s * u[1], 1)]:
            f = 0.
            for x, wx in zip(xs, wy):
                f = f + wx * x * (1 - x) * coef(lambda l: l * l * corr(-Kb, Eb, [(-Ka, Ea, 1.), (k1, e1, -l * x), (k4, e4, l * (1 - x))], eg, kg)
                    * np.exp(-2 * dot(Ka, k1) * np.log(1 + l * x) - 2 * dot(Ka, k4) * np.log(1 - l * (1 - x))))
            W[key] += mult * ((Gi.T @ f) ** 2).sum()
    c0 = W[0, 0]; c1, c4 = W[1, 0] - c0, W[0, 1] - c0; c14 = 4 * (W[.5, .5] - c0 - (c1 + c4) / 2)
    tot += wt * s ** 6 * (c0 + (c1 + c4) / 8 + c14 / 80)
kept = 2 * PS * tot / S ** 2; print('S', S, (n, 0), 'kept/S^2 %.6e (both orders, %d angles)' % (kept, NT), flush=True)
if n == 2:                                                           # state psi^5: |2 E(k1,e1,k4,e4,eg)|^2 = 15/8 S^2 k^2 sin^2, times the Beta function squared
    cx, cw = np.polynomial.legendre.leggauss(200); T = (2 - S) / 2 + kk * sqrt(S) * cx; U = 2 - S - T
    print('missing four-form, closed form: %.6e' % (2 * PS * (cw * (1 - cx ** 2) ** 4 * 15 / 8 * kk ** 2 * beta(1 - T, 1 - U) ** 2).sum()))
