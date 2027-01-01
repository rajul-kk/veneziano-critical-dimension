"""Yang-Mills trees in D = 10: rank of the insertions, growth under boosts, and the ranks of the six-point example, also exactly modulo a prime.  Usage: python trees.py"""
from itertools import combinations, permutations

import numpy as np

rng = np.random.default_rng(1)
D = 10
g = np.array([1] * D, complex)  # complex momenta: signature is irrelevant


def dot(a, b):
    return (a * b).sum()


def null_pair(P):
    """p1 + p2 = P with p1, p2 null."""
    v = rng.normal(size=D) + 1j * rng.normal(size=D)
    v -= P * dot(v, P) / dot(P, P)
    v *= np.sqrt(-dot(P, P) / 4 / dot(v, v))
    return P / 2 + v, P / 2 - v


def null():
    v = rng.normal(size=D) + 1j * rng.normal(size=D)
    v[-1] = 1j * np.sqrt((v[:-1] ** 2).sum())
    return v


def momenta(n):
    p = [null() for _ in range(n - 2)]
    a, b = null_pair(-sum(p))
    return dict(zip([1, 2] + list(range(3, n + 1)), [a, b] + p))


def pol(p):
    e = rng.normal(size=D) + 1j * rng.normal(size=D)
    r = null()
    return e - r * dot(e, p) / dot(r, p)


def amp(order, p, e):
    """Colour-ordered tree by Berends-Giele recursion in Feynman gauge."""
    legs = order[:-1]
    m = len(legs)
    J, K = {}, {}
    for i, l in enumerate(legs):
        J[i, i], K[i, i] = e[l], p[l]
    for L in range(1, m):
        for i in range(m - L):
            j = i + L
            K[i, j] = K[i, i] + K[i + 1, j]
            cur = np.zeros(D, complex)
            for k in range(i, j):
                a, b, ka, kb = J[i, k], J[k + 1, j], K[i, k], K[k + 1, j]
                cur += 2 * dot(kb, a) * b - 2 * dot(ka, b) * a + (ka - kb) * dot(a, b)
            for k in range(i, j - 1):
                for l in range(k + 1, j):
                    a, b, c = J[i, k], J[k + 1, l], J[l + 1, j]
                    cur += 2 * dot(a, c) * b - dot(a, b) * c - dot(b, c) * a
            J[i, j] = cur if L == m - 1 else cur / dot(K[i, j], K[i, j])
    return dot(J[0, m - 1], e[order[-1]])


def rank(M):
    s = np.linalg.svd(M / np.linalg.norm(M, axis=0), compute_uv=False)
    return int((s > 1e-8 * s[0]).sum()), s / s[0]


for n in (4, 5, 6, 7):
    p = momenta(n)
    rows = [tuple(range(2, k + 1)) + (1,) + tuple(range(k + 1, n + 1)) for k in range(1, n)]
    E = [{i: pol(p[i]) for i in p} for _ in range(12)]
    M = np.array([[amp(r, p, e) for e in E] for r in rows])
    S = [sum(2 * dot(p[1], p[j]) for j in range(2, k + 1)) for k in range(1, n)]
    rel = max(abs(M.sum(0)).max(), abs(np.array(S) @ M).max()) / abs(M).max()
    e = E[0]
    x = {**e, 2: p[2]}
    print(f"n={n}: insertion rank {rank(M)[0]} (expected {n-3}); U(1)+BCJ violation {rel:.1e}; gauge {abs(amp(rows[0], p, x))/abs(M).max():.1e}")

# boost growth
for n in (4, 5, 6, 7):
    p, P = momenta(n), None
    P = p[1] + p[2]
    a, b = null_pair(P)
    # q, qt null and orthogonal to P
    B = [rng.normal(size=D) + 1j * rng.normal(size=D) for _ in range(2)]
    B = [v - P * dot(v, P) / dot(P, P) for v in B]
    B[0] /= np.sqrt(dot(B[0], B[0]))
    B[1] -= B[0] * dot(B[1], B[0]); B[1] /= np.sqrt(dot(B[1], B[1]))
    q, qt = B[0] + 1j * B[1], B[0] - 1j * B[1]
    N = dot(q, qt)
    boost = lambda v, z: v + (z - 1) * q * dot(v, qt) / N + (1 / z - 1) * qt * dot(v, q) / N
    out = []
    for order in ((1, 2) + tuple(range(3, n + 1)), (1, 3, 2) + tuple(range(4, n + 1))):
        w = []
        for t in range(6):
            e = {i: pol(p[i]) for i in p}
            val = []
            for z in (1e3, 1e4):
                pz = {**p, 1: boost(p[1], z), 2: boost(p[2], z)}
                ez = {**e, 1: boost(e[1], z), 2: boost(e[2], z)}
                val.append(abs(amp(order, pz, ez)))
            w.append(np.log10(val[1] / val[0]))
        out.append(max(w))
    print(f"n={n}: power of z, adjacent {out[0]:.3f} (expected <=1), non-adjacent {out[1]:.3f} (expected <=0)")

# six-point example
n = 6
p = momenta(n)
s = lambda i, j: 2 * dot(p[i], p[j])
ch = [I for k in (2, 3) for I in combinations(range(1, 7), k) if k == 2 or 1 in I]
prod = np.prod([sum(s(i, j) for i, j in combinations(I, 2)) for I in ch])
E = [{i: pol(p[i]) for i in p} for _ in range(12)]


def deformed(al, e, lam):
    out = amp(al, p, e)
    for k in range(6):
        b = list(al); j = (k + 1) % 6
        w = s(b[k], b[j]) ** 2
        b[k], b[j] = b[j], b[k]
        out += lam * w * amp(tuple(b), p, e)
    return out


lam = 0.37
rows = [tuple(range(2, k + 1)) + (1,) + tuple(range(k + 1, 7)) for k in range(1, 6)]
print("six-point example: channels", len(ch), "insertion rank of deformed", rank(np.array([[deformed(r, e, lam) for e in E] for r in rows]))[0])
allo = [(1,) + q for q in permutations(range(2, 7))][::7]
print("rank over 18 orderings", rank(np.array([[deformed(r, e, lam) for e in E] for r in allo]))[0], "(expected 6)")

# the same example exactly modulo a prime, metric 2 x0 x1 + x2^2 + ... + x9^2
from random import Random

q, R = 2147483629, Random(1)
dp = lambda a, b: (a[0] * b[1] + a[1] * b[0] + sum(x * y for x, y in zip(a[2:], b[2:]))) % q
inv = lambda x: pow(x, -1, q)
lin = lambda *cv: [sum(c * v[k] for c, v in cv) % q for k in range(D)]
rvec = lambda: [R.randrange(1, q) for _ in range(D)]


def null_p():
    v = rvec()
    v[1] = -sum(x * x for x in v[2:]) * inv(2 * v[0]) % q
    return v


def pol_p(k):
    e, r = rvec(), null_p()
    return lin((1, e), (-dp(e, k) * inv(dp(r, k)), r))


def amp_p(order, p, e):
    legs = order[:-1]
    m = len(legs)
    J, K = {(i, i): e[l] for i, l in enumerate(legs)}, {(i, i): p[l] for i, l in enumerate(legs)}
    for L in range(1, m):
        for i in range(m - L):
            j = i + L
            K[i, j] = lin((1, K[i, i]), (1, K[i + 1, j]))
            terms = []
            for k in range(i, j):
                a, b, ka, kb = J[i, k], J[k + 1, j], K[i, k], K[k + 1, j]
                terms += [(2 * dp(kb, a), b), (-2 * dp(ka, b), a), (dp(a, b), ka), (-dp(a, b), kb)]
                for l in range(k + 1, j):
                    a, b, c = J[i, k], J[k + 1, l], J[l + 1, j]
                    terms += [(2 * dp(a, c), b), (-dp(a, b), c), (-dp(b, c), a)]
            cur = lin(*terms)
            J[i, j] = cur if L == m - 1 else lin((inv(dp(K[i, j], K[i, j])), cur))
    return dp(J[0, m - 1], e[order[-1]])


def rank_p(M):
    M, r = [row[:] for row in M], 0
    for c in range(len(M[0])):
        k = next((i for i in range(r, len(M)) if M[i][c]), None)
        if k is None:
            continue
        M[r], M[k] = M[k], M[r]
        f = inv(M[r][c])
        for i in range(r + 1, len(M)):
            g_ = M[i][c] * f
            M[i] = [(x - g_ * y) % q for x, y in zip(M[i], M[r])]
        r += 1
    return r


def deformed_p(al, p, e, lam):
    out = amp_p(al, p, e)
    for k in range(6):
        b = list(al); j = (k + 1) % 6
        w = (2 * dp(p[b[k]], p[b[j]])) ** 2
        b[k], b[j] = b[j], b[k]
        out += lam * w * amp_p(tuple(b), p, e)
    return out % q


p = {i: null_p() for i in (3, 4, 5, 6)}
P, k = lin(*[(-1, p[i]) for i in p]), null_p()
p[2] = lin((dp(P, P) * inv(2 * dp(P, k)), k))
p[1] = lin((1, P), (-1, p[2]))
assert all(dp(p[i], p[i]) == 0 for i in p) and not any(lin(*[(1, p[i]) for i in p]))
E = [{i: pol_p(p[i]) for i in p} for _ in range(9)]
plain = rank_p([[amp_p(r, p, e) for e in E] for r in rows])
deform = rank_p([[deformed_p(r, p, e, 12345) for e in E] for r in rows])
whole = rank_p([[deformed_p(r, p, e, 12345) for e in E] for r in allo])
print(f"modulo a prime: insertion rank Yang-Mills {plain}, deformed {deform}; all orderings, deformed {whole}")
assert (plain, deform, whole) == (3, 5, 6)
