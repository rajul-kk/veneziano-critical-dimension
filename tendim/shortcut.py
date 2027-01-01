"""Do the strings that two light strings can make carry the t^2 growth of the loop? Bosonic toy model, EXCHANGE.md. Usage: python -X utf8 shortcut.py [d] [M2] [integer energies S]

Lightest strings 1 (on sheet a) and 4 (on sheet b), alpha' = 1, sheets with d flat directions; the cut strings X, Y stretch from a to b, mass^2 = level - 1 + M2.
all: every pair X, Y (oscillator trace). two: X and Y both made by the lightest aa and the lightest ab string."""
import sys
import mpmath as mp
import numpy as np
np.seterr(divide="ignore")
from math import sqrt, exp
from scipy.special import roots_jacobi, eval_gegenbauer, gammaln

M2 = 2.
BITS = 300
ONE = 1 << BITS
mp.mp.prec = BITS
ETA = np.array([-1., 1, 1])                     # energy, beam axis, second axis of the scattering plane


def dot(p, q):
    return (p * ETA * q).sum(-1)


def kin(S, n, m, c):
    """Incoming p1, p4, KX, KY in the plane; c = cosine of the scattering angle."""
    mx, my = n - 1 + M2, m - 1 + M2
    p = sqrt(S / 4 + 1)
    k = sqrt((S - mx - my) ** 2 - 4 * mx * my) / (2 * sqrt(S))
    s = sqrt(1 - c * c)
    p1, p4 = np.array([sqrt(S) / 2, p, 0]), np.array([sqrt(S) / 2, -p, 0])
    X = -np.array([sqrt(k * k + mx), k * c, k * s])
    return p1, p4, X, -p1 - p4 - X, k


def binom(x, K):
    """Coefficients of (1+r)^x up to order K, last axis."""
    out = [np.ones_like(x)]
    for i in range(K):
        out.append(out[-1] * (x - i) / (i + 1))
    return np.stack(out, -1)


def frame(P, N):
    """Rest-frame axes in the plane and decay energy, momentum of the aa string in a level-N string of momentum P (made of aa + lightest ab)."""
    M = sqrt(N - 1 + M2)
    e0 = -P / M
    sp = np.hypot(*e0[1:])
    u = e0[1:] / sp
    e1 = np.array([sp, e0[0] * u[0], e0[0] * u[1]])
    e2 = np.array([0, -u[1], u[0]])
    E = (N - 1) / (2 * M)
    return e0, e1, e2, E, sqrt(E * E + 1)


def lndim(l, n):
    """log dimension of spin l of SO(n)."""
    return np.log((2 * l + n - 2) / (n - 2)) + gammaln(l + n - 2) - gammaln(l + 1) - gammaln(n - 2)


def pol(l, n, x):
    """Zonal polynomial of SO(n), 1 at x = 1."""
    a = n / 2 - 1
    return eval_gegenbauer(l, a, x) / eval_gegenbauer(l, a, 1.)


def quad(q, n):
    """Nodes and weights (sum 1) for the cosine to a fixed axis on the unit sphere in n dimensions."""
    x, w = roots_jacobi(q, (n - 3) / 2, (n - 3) / 2)
    return x, w / w.sum()


def harmonics(N, d):
    """Points (v1, v2, rho) on the sphere in d-1 dimensions, weights, and {j: (l list, orthonormal functions)}; j = spin around the plane."""
    x, wx = quad(N + 1, d - 1)
    y, wy = quad(N + 1, d - 2)
    X, Y = (g.ravel() for g in np.meshgrid(x, y, indexing='ij'))
    W = np.outer(wx, wy).ravel()
    sx, sy = np.sqrt(1 - X * X), np.sqrt(1 - Y * Y)
    out = {}
    for j in range(N + 1):
        ls, fs = [], []
        for i in range(j, N + 1):
            for l in range(i, N + 1):
                f = eval_gegenbauer(l - i, i + (d - 3) / 2, X) * sx ** i * eval_gegenbauer(i - j, j + (d - 4) / 2, Y) * sy ** j
                ls.append(l)
                fs.append(f / sqrt((W * f * f).sum()))
        out[j] = np.array(ls), np.array(fs)
    return (X, sx * Y, sx * sy), W, out


def norms(N, d, E, q):
    """c_l^2: norm of the spin-l part of the level-N state of two light strings, per unit-normalised harmonic."""
    x, w = quad(N + 2, d - 1)
    G = binom(-2 * (-E * E + q * q * x), N)[:, N] * (-1) ** N
    return np.array([(w * G * pol(l, d - 1, x)).sum() for l in range(N + 1)])


def two(S, n, m, c, d, H, nx=24):
    """Sum over X, Y in the two-string sets of |A(1,Y,4,X)|^2."""
    p1, p4, KX, KY, k = kin(S, n, m, c)
    T1, T4 = 1 + n - 1 - 1 - 2 * dot(p1, KX), 1 + n - 1 - 1 - 2 * dot(p4, KX)            # 1 - (p + K)^2, sheet distance included
    side = []
    for K, N in ((KX, n), (KY, m)):
        e0, e1, e2, E, q = frame(K, N)
        (v1, v2, rho), W, h = H[N]
        side.append((-(E * e0 + q * (v1[:, None] * e1 + v2[:, None] * e2)), q * rho, W, h, norms(N, d, E, q)))
    (k5, r5, W5, h5, g5), (k2, r2, W2, h2, g2) = side
    K = min(n, m)
    xs, ws = [], []
    for T, inv in ((T4, 0), (T1, 1)):                                                    # x < 1: 4 next to X; x > 1: 1 next to X
        y, w = roots_jacobi(nx, 0, -T - 1)
        y, w = (1 + y) / 2, w * 2. ** T * (1 + (1 + y) / 2) ** (-S - 2)
        xs.append((y, inv)), ws.append(w)
    b = [binom(2 * dot(a, p), N) for a, N in ((k5, n), (k2, m)) for p in (p1, p4)]
    tau, wt = quad(K + 1, d - 3)
    C = 2 * (k5 * ETA) @ k2.T
    F = binom(C[..., None] + 2 * np.outer(r5, r2)[..., None] * tau, K) * (-1.) ** np.arange(K + 1)
    A = 0
    for (y, inv), w in zip(xs, ws):
        # factor for X: (1-r)^A1 (1+r/x)^A4, for Y: (1-s)^B1 (1+s x)^B4; pull out x^-n (x < 1) or x^m (x > 1)
        P = np.stack([sum((-1.) ** (n - t - i) * np.outer(b[0][:, n - t - i], y ** (i if inv else n - i)) * b[1][:, i, None] for i in range(n - t + 1)) for t in range(K + 1)])
        R = np.stack([sum((-1.) ** (m - t - i) * np.outer(b[2][:, m - t - i], y ** (m - i if inv else i)) * b[3][:, i, None] for i in range(m - t + 1)) for t in range(K + 1)])
        A = A + np.einsum('tax,tbx,x,abst->abs', P, R, w, F, optimize=True)
    tot, top5, top2 = 0., g5.max(), g2.max()
    for j in range(K + 1):
        Aj = A @ (wt * pol(j, d - 3, tau))
        (l5, f5), (l2, f2) = h5[j], h2[j]
        B = (f5 * W5) @ Aj @ (f2 * W2).T
        i5 = np.where(g5[l5] > 1e-10 * top5, 1 / g5[l5], 0)
        i2 = np.where(g2[l2] > 1e-10 * top2, 1 / g2[l2], 0)
        tot += exp(lndim(j, d - 3)) * (i5[:, None] * B ** 2 * i2).sum()
    return tot


def trace(S, N, M, K):
    """{(order, order'): coefficients of a^n b^m, n <= N, m <= M, at z, v = 1/(K+1) ... K/(K+1)} for the sum over all pairs of strings, in fixed point.

    The factors (1+z)^(-S-2) (1+v)^(-S-2) are left to weights()."""
    z = np.array([ONE * i // (K + 1) for i in range(1, K + 1)], dtype=object)
    pw = [z * 0 + ONE]
    out = {}

    def log1p(g, c, s, pz, pv, pa, pb):
        """g += c log(1 + s z^pz v^pv a^pa b^pb)"""
        k = 1
        while k * pa <= N and k * pb <= M:
            while len(pw) <= k * max(pz, pv):
                pw.append(pw[-1] * z >> BITS)
            g[k * pa, k * pb] += -c * (-s) ** k * (np.outer(pw[k * pz], pw[k * pv]) >> BITS) // k
            k += 1

    for key, r in {(1, 1): ((1, 0), (0, 1), (1, 1), (0, 0)), (1, -1): ((1, 1), (0, 0), (1, 0), (0, 1)),
                   (-1, 1): ((0, 0), (1, 1), (0, 1), (1, 0)), (-1, -1): ((0, 1), (1, 0), (0, 0), (1, 1))}.items():
        g = np.zeros((N + 1, M + 1, K, K), dtype=object)
        for (al, be), s, c in zip(r, (-1, -1, 1, 1), (-2, -2, S + 2, S + 2)):                # pairs 12, 43, 13, 42 at distance z^al v^be b
            log1p(g, c, s, al, be, 0, 1)
            for j in range(1, max(N, M) + 2):
                log1p(g, c, s, j + al, j + be, j, j + 1)
                log1p(g, c, s, j - al, j - be, j, j - 1)
        for j in range(1, max(N, M) + 1):
            log1p(g, -16, -1, j, j, j, j)                                                   # 24 oscillators, +8 from the vertices
            for e in (1, -1):
                log1p(g, -S - 2, 1, j + e, j, j, j), log1p(g, -S - 2, 1, j, j + e, j, j)     # pairs 14 and 23
        f = np.zeros_like(g)
        f[0, 0] = ONE
        for m in range(1, M + 1):
            f[0, m] = (sum(q * g[0, q] * f[0, m - q] for q in range(1, m + 1)) >> BITS) // m
        for n in range(1, N + 1):
            for m in range(M + 1):
                f[n, m] = (sum(p * g[p, q] * f[n - p, m - q] for p in range(1, n + 1) for q in range(m + 1)) >> BITS) // n
        out[key] = f
    return out


def lagrange(K):
    """Monomial coefficients of the interpolation polynomials at 1/(K+1) ... K/(K+1)."""
    nod = [mp.mpf(i) / (K + 1) for i in range(1, K + 1)]
    full = [mp.mpf(1)]
    for a in nod:                                                                            # lowest power first
        full = [(full[i - 1] if i else 0) - (a * full[i] if i < len(full) else 0) for i in range(len(full) + 1)]
    out = []
    for a in nod:
        q = [full[-1]]
        for c in full[-2:0:-1]:
            q.append(c + a * q[-1])
        v = mp.polyval(q, a)
        out.append([c / v for c in q[::-1]])
    return np.array(out, dtype=object)


def weights(T, S, L):
    """int_0^1 dz z^(-T-1) (1+z)^(-S-2) times the interpolation polynomials in z."""
    b, Q = -T - 1, mp.mpf(S) + 2
    I = [mp.hyp2f1(Q, b + 1, b + 2, -1) / (b + 1)]
    for k in range(len(L) - 1):
        I.append((mp.mpf(2) ** (1 - Q) - (b + k + 1) * I[-1]) / (b + k + 2 - Q))
    return L @ np.array(I, dtype=object)


def every(S, n, m, c, tr, L):
    """Sum over all X, Y of |A(1,Y,4,X)|^2. The terms cancel to 1 part in 1e12 at S = 50, hence the high precision, also in the kinematics."""
    mx, my, r = n - 1 + mp.mpf(repr(M2)), m - 1 + mp.mpf(repr(M2)), mp.sqrt(S)
    k2 = ((S - mx - my) ** 2 - 4 * mx * my) / (4 * mp.mpf(S))
    e, pk = r * mp.sqrt(k2 + mx), 2 * mp.sqrt((mp.mpf(S) / 4 + 1) * k2) * mp.mpf(float(c))
    w1, w4 = weights(n - 1 - e + pk, S, L), weights(n - 1 - e - pk, S, L)
    return float(sum((w1 if s > 0 else w4) @ X[n, m] @ (w4 if u > 0 else w1) for (s, u), X in tr.items()) / ONE)


def loop(S, d, na=24, nx=24, full=True):
    """{(n, m): (all, two)}: contributions to Im A(P = 0, S), without the common phase-space constant."""
    pairs = [(n, m) for n in range(200) for m in range(n + 1) if sqrt(n - 1 + M2) + sqrt(m - 1 + M2) < sqrt(S)]
    N, M = max(n for n, m in pairs), max(m for n, m in pairs)
    K = N + M + 3
    L, tr = (lagrange(K), trace(int(S), N, M, K)) if full else (None, {})
    out, H = {}, {}
    x, w = roots_jacobi(na, (d - 4) / 2, (d - 4) / 2)                    # even na; the integrand is even in the cosine
    x, w = x[na // 2:], 2 * w[na // 2:]
    for n, m in pairs:
        for q in (n, m):
            if q not in H:
                H[q] = harmonics(q, d)
        k = kin(S, n, m, 0.)[-1]
        v = np.array([(every(S, n, m, c, tr, L) if full else 0., two(S, n, m, c, d, H, nx)) for c in x])
        out[n, m] = (1 + (n > m)) * k ** (d - 3) / sqrt(S) * (w @ v)
    return out


if __name__ == '__main__':
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 25
    M2 = float(sys.argv[2]) if len(sys.argv) > 2 else 2.
    print("Im A/S^2 at P = 0: every pair | both made by two light strings | plus (lightest, any); shares of the last two; first pair-level ratios (must be 1)")
    for S in map(float, sys.argv[3:] or (9, 14, 20, 28)):
        r = loop(S, d)
        a, t = sum(r.values())
        six = t + sum(q[0] - q[1] for (n, m), q in r.items() if m == 0)
        print('d %d M2 %.1f S %4.0f  %.4e  %.4e  %.4e   %.4f %.4f   ' % (d, M2, S, a / S ** 2, t / S ** 2, six / S ** 2, t / a, six / a),
              *('%.6f' % (r[k][1] / r[k][0]) for k in ((0, 0), (1, 0), (2, 0)) if k in r), flush=True)
