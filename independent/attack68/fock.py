"""Independent check of shortcut.py by explicit states. Usage: python -X utf8 fock.py d M2 S [n,m ...]
every: explicit plane Fock states (3 dims, exact Beta integrals) + 23 spectators - 2 ghosts. two: projection on the span of random directions of the two-tachyon state in the full d-1 dims (no harmonics)."""
import sys, itertools, math
import numpy as np
from scipy.special import beta, roots_jacobi, comb
sys.path.insert(0, '../../tendim')
import shortcut as sc
d, M2, S = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
pairs = [tuple(map(int, a.split(','))) for a in sys.argv[4:]] or [(3, 0)]
sc.M2 = M2
eta3 = np.array([-1., 1, 1])

def pmul(p, q):  # Laurent polys as dict power->value
    o = {}
    for i, a in p.items():
        for j, b in q.items(): o[i + j] = o.get(i + j, 0) + a * b
    return o

def states(N, dims=3):
    """occupations {(j,mu):p} of level N"""
    modes = [(j, mu) for j in range(1, N + 1) for mu in range(dims)]
    def rec(i, left):
        if left == 0: yield {}; return
        if i == len(modes): return
        j = modes[i][0]
        for p in range(left // j + 1):
            for r in rec(i + 1, left - p * j):
                yield ({modes[i]: p} | r) if p else r
    return list(rec(0, N))

def leg(j, mu, k1, k4, sign):
    """sqrt2 (k1 + k4 (-x)^(sign j)) / sqrt j, minus sign for the annihilation part"""
    s = 1 if sign > 0 else -1
    return {0: s * math.sqrt(2 / j) * k1[mu], sign * j: s * math.sqrt(2 / j) * k4[mu] * (-1) ** j}

def powers(f, K):
    o = [{0: 1.}]
    for _ in range(K): o.append(pmul(o[-1], f))
    return o

def element(Y, X, tab):
    """<Y| exp(A a+) exp(B a) |X>: every mode may also pass q quanta straight through (metric sign on them)"""
    c = {0: 1.}
    for key in set(X) | set(Y):
        p, r = Y.get(key, 0), X.get(key, 0)
        A, B = tab[key]; g = -1. if key[1] == 0 else 1.
        o = {}
        for q in range(min(p, r) + 1):
            h = math.sqrt(math.factorial(p) * math.factorial(r)) / (math.factorial(q) * math.factorial(p - q) * math.factorial(r - q)) * g ** q
            for i, v in pmul(A[p - q], B[r - q]).items(): o[i] = o.get(i, 0) + h * v
        c = pmul(c, o)
    return c

def spect(R):  # prod (1-y^j)^-21
    c = [1] + [0] * R
    for j in range(1, R + 1):
        for _ in range(21):
            for i in range(j, R + 1): c[i] += c[i - j]
    return c

def every(n, m, c):
    p1, p4, KX, KY, k = sc.kin(S, n, m, c)
    al = 2 * (p4 * eta3 * KX).sum()
    mom = {i: beta(al + i + 1, S + 1 - al - i) for i in range(-n, m + 1)}
    tot = 0
    K = max(n, m)
    tab = {(j, mu): (powers(leg(j, mu, p1, p4, 1), K), powers(leg(j, mu, p1, p4, -1), K)) for j in range(1, K + 1) for mu in range(3)}
    met = lambda t: (-1) ** sum(p for (j, mu), p in t.items() if mu == 0)
    for r, s in enumerate(spect(min(n, m))):
        for X in states(n - r):
            for Y in states(m - r):
                A = sum(v * mom[i] for i, v in element(Y, X, tab).items())
                tot += s * met(X) * met(Y) * A * A
    return tot

def bin_(x, K):
    out = [np.ones_like(x)]
    for i in range(K): out.append(out[-1] * (x - i) / (i + 1))
    return out

rng = np.random.default_rng(1)
cache = {}
def dirs(N):
    """random unit vectors in d-1 dims, enough to span all l <= N, and the pseudo-inverse square root of the Gram matrix"""
    if N in cache: return cache[N]
    D = d - 1
    R = comb(N + D - 1, N, exact=True) + (comb(N + D - 2, N - 1, exact=True) if N else 0)
    v = rng.normal(size=(R + 5 * (N > 0), D)); v /= np.linalg.norm(v, axis=1)[:, None]
    M = math.sqrt(N - 1 + M2); E = (N - 1) / (2 * M); q2 = E * E + 1
    G = bin_(2 * (q2 * v @ v.T - E * E) + N - 1, N)[N]      # [r^N] (1-r)^(-2k.k') = C(2kk'+N-1, N)
    w, U = np.linalg.eigh(G)
    keep = w > 1e-10 * w[-1]
    print('level', N, 'directions', len(v), 'rank', keep.sum(), 'kept min/max %.1e' % (w[keep][0] / w[-1]), 'dropped max %.1e' % (abs(w[~keep]).max() / w[-1] if (~keep).any() else 0), flush=True)
    cache[N] = v, E, math.sqrt(q2), U[:, keep] / np.sqrt(w[keep])
    return cache[N]

def legs(K, N):
    """momenta (incoming) of the light aa string: rest-frame boost of random directions; d components"""
    v, E, q, T = dirs(N)
    M = math.sqrt(N - 1 + M2)
    P = np.zeros(d); P[:3] = K                         # incoming momentum, energy K[0] < 0
    u = P / M                                          # unit timelike, u0 = -gamma
    k = np.zeros((len(v), d)); k[:, 0] = E; k[:, 1:] = q * v   # rest frame energy: 2 k.K = 1-N with K=(-M,0): 2 E M = ... sign fixed below
    k[:, 0] = -E
    b = -u[1:] / u[0] * -1                             # K = M(-g, -g*beta): boost by beta = K_vec/K_0
    g = -u[0]; b = P[1:] / P[0]
    bk = k[:, 1:] @ b
    out = k.copy()
    out[:, 0] = g * (k[:, 0] + bk)
    out[:, 1:] = k[:, 1:] + np.outer((g - 1) * bk / max(b @ b, 1e-300) + g * k[:, 0], b)
    et = np.ones(d); et[0] = -1
    assert abs((out * et * out).sum(1) - 1).max() < 1e-9 and abs(2 * out @ (et * P) - (1 - N)).max() < 1e-9
    return out, T

def two(n, m, c):
    p1, p4, KX, KY, k = sc.kin(S, n, m, c)
    et = np.ones(d); et[0] = -1
    e = lambda p: np.concatenate([p, np.zeros(d - 3)]) * et
    al = 2 * (p4 * eta3 * KX).sum()
    k5, T5 = legs(KX, n); k2, T2 = legs(KY, m)
    a1, a4 = bin_(2 * k5 @ e(p1), n), bin_(2 * k5 @ e(p4), n)
    b1, b4 = bin_(2 * k2 @ e(p1), m), bin_(2 * k2 @ e(p4), m)
    F = bin_(2 * (k5 * et) @ k2.T, min(n, m))
    V = 0
    for t in range(min(n, m) + 1):
        for i in range(n - t + 1):
            for j in range(m - t + 1):
                V = V + beta(al + j - i + 1, S + 1 - al - j + i) * (-1.) ** (t + n - t - i + m - t - j) * F[t] * np.outer(a1[n - t - i] * a4[i], b1[m - t - j] * b4[j])
    return ((T5.T @ V @ T2) ** 2).sum()

if __name__ == '__main__':
    NMAX = max(max(p) for p in pairs)
    grid = sc.nodes(2 * NMAX + 8); tr = sc.trace(S, NMAX, NMAX, grid)
    x, w = roots_jacobi(8, (d - 4) / 2, (d - 4) / 2); x, w = x[4:], w[4:]
    H = {q: sc.harmonics(q, d) for p in pairs for q in p}
    for n, m in pairs:
        T = np.array([(every(n, m, c), two(n, m, c), sc.every(S, n, m, c, tr, grid), sc.two(S, n, m, c, d, H)) for c in x])
        I = w @ T
        print((n, m), 'every mine/author-1 at nodes', np.array2string(T[:, 0] / T[:, 2] - 1, precision=1), ' two', np.array2string(T[:, 1] / T[:, 3] - 1, precision=1))
        print('   integrated ratio: mine %.6f  author %.6f' % (I[1] / I[0], I[3] / I[2]), flush=True)
