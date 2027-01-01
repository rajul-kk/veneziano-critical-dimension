"""Independent D=10 Yang-Mills checks (Berends-Giele): insertion rank, boost growth, Prop. rank example, D=4 orbit dimension. Usage: python check_ym.py"""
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
    print(f"n={n}: insertion rank {rank(M)[0]} (claim {n-3}); U(1)+BCJ violation {rel:.1e}; gauge {abs(amp(rows[0], p, x))/abs(M).max():.1e}")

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
    print(f"n={n}: power of z, adjacent {out[0]:.3f} (claim <=1), non-adjacent {out[1]:.3f} (claim <=0)")

# Proposition rank: deformed amplitude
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
print("Prop rank: channels", len(ch), "insertion rank of deformed", rank(np.array([[deformed(r, e, lam) for e in E] for r in rows]))[0])
allo = [(1,) + q for q in permutations(range(2, 7))][::7]
print("           rank over 18 orderings", rank(np.array([[deformed(r, e, lam) for e in E] for r in allo]))[0], "(claim 6)")


# D=4 orbit dimension: infinitesimal rotations of (1,3) and (1,4) at one spinor point, closed under brackets
def vec(L, Lt):
    return np.concatenate([L.ravel(), Lt.ravel()])


def field(x, pair, a):
    """Rotation generator number a of the stabiliser of p_i + p_j acting on spinors i, j; x = (l[3,2], lt[3,2])."""
    L, Lt = x[:6].reshape(3, 2), x[6:].reshape(3, 2)
    P = sum(np.outer(L[i], Lt[i]) for i in pair)
    s = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])][a]
    # l -> (1+eX) l, lt -> (1+eY) lt with X P + P Y^T = 0
    Y = -(np.linalg.inv(P) @ s @ P).T
    dL, dLt = np.zeros((3, 2), complex), np.zeros((3, 2), complex)
    for i in pair:
        dL[i], dLt[i] = s @ L[i], Y @ Lt[i]
    return vec(dL, dLt)


def jac(f, x, h=1e-5):
    return np.array([(f(x + h * v) - f(x - h * v)) / 2 / h for v in np.eye(12)]).T


x = rng.normal(size=12) + 1j * rng.normal(size=12)
F = [(lambda y, q=q, a=a: field(y, q, a)) for q in ((0, 1), (0, 2)) for a in range(3)]
V = [f(x) for f in F]
r1 = rank(np.array(V))[0]
for f, h in combinations(F, 2):
    V.append(jac(h, x) @ f(x) - jac(f, x) @ h(x))
s0 = np.linalg.svd(np.array(V), compute_uv=False)
print("D=4 orbit: fields", r1, "with first brackets", int((s0 > 1e-6 * s0[0]).sum()), "(claim 8)", (s0 / s0[0])[6:10])
scale = np.zeros(12, complex); scale[:2] = x[:2]; scale[6:8] = -x[6:8]
W = np.array(V)
print("   little-group scaling of leg 1 in the span:", np.linalg.norm(scale - np.linalg.lstsq(W.T, scale, rcond=1e-8)[0] @ W) < 1e-6)
