"""Independent six-point checks of F: exact determinant at integer exponents, and the average of two strings. Usage: python check_F.py"""
from itertools import combinations, permutations
from math import factorial as f

import numpy as np
from scipy.special import gammaln, gammasgn, roots_jacobi

# basis (a, rho, b, c) = (2, rho, 5, 6), z6 = inf, z5 = 0, z2 = 1, integrated 1, 3, 4
A, B, C, INT = 2, 5, 6, (1, 3, 4)


def full(s):
    """Add s_{6j} by momentum conservation to symmetric s on legs 1..5 (s_25 fixed by masslessness of 6)."""
    t = dict(s)
    fr = [k for k in combinations((1, 2, 3, 4, 5), 2) if k != (2, 5)]
    t[2, 5] = -sum(s[k] for k in fr)
    g = lambda i, j: t[min(i, j), max(i, j)]
    for j in (1, 2, 3, 4, 5):
        t[j, 6] = -sum(g(j, k) for k in (1, 2, 3, 4, 5) if k != j)
    return t


def S(t, I):
    return sum(t[k] for k in combinations(sorted(I), 2))


def det_formula(t):
    sub = [T for k in (1, 2, 3) for T in combinations(INT, k)]
    m = lambda I: f(len(I) - 2) * f(4 - len(I))
    lg, sg = 0, 1
    for I, e in [(T, 1) for T in sub if len(T) > 1] + [((A,) + T, 1) for T in sub] + [(T + (B,), 1) for T in sub] + [((C,) + T, -1) for T in sub]:
        x = 1 + e * float(S(t, I))
        lg += e * m(I) * gammaln(x); sg *= gammasgn(x) ** m(I)
    return sg * np.exp(lg)


def Fmat(s, N=40):
    """Rows: chambers sigma (largest z first), columns rho. z = nested products u1, u1u2, u1u2u3; Gauss-Legendre in u."""
    x, w = np.polynomial.legendre.leggauss(N); x, w = (x + 1) / 2, w / 2
    # u = 1-(1-v)^2 style clustering not needed for exponents >= 3
    u1, u2, u3 = np.meshgrid(x, x, x, indexing="ij")
    W = w[:, None, None] * w[None, :, None] * w[None, None, :] * u1 ** 2 * u2
    pts = (u1, u1 * u2, u1 * u2 * u3)
    g = lambda i, j: s[min(i, j), max(i, j)]
    out = np.zeros((6, 6))
    P = list(permutations(INT))
    for r, sig in enumerate(P):
        z = {A: 1.0, B: 0.0, **dict(zip(sig, pts))}
        kn = 1
        for i, j in combinations((1, 2, 3, 4, 5), 2):
            if (i, j) != (2, 5):
                kn = kn * abs(z[i] - z[j]) ** g(i, j)
        for c, rho in enumerate(P):
            form = 1
            for k, leg in enumerate(rho):
                form = form * sum(g(m, leg) / (z[m] - z[leg]) for m in (A,) + rho[:k])
            out[r, c] = (W * kn * form).sum()
    return out, P


rng = np.random.default_rng(5)
for trial in range(3):
    s = {k: int(rng.integers(1, 4)) for k in combinations((1, 2, 3, 4, 5), 2)}  # polynomial integrand: quadrature exact
    t = full(s)
    M, _ = Fmat(s)
    print(f"n=6 integer exponents: det F = {np.linalg.det(M):.10e}, formula {det_formula(t):.10e}")

# average of two strings: five insertions of leg 1 into (2,3,4,5,6)
s = {k: float(rng.uniform(3, 4)) for k in combinations((1, 2, 3, 4, 5), 2)}


def insertions(al, N=40):
    sc = {k: al * v for k, v in s.items()}
    t = full(sc)
    M, P = Fmat(sc, N)
    inner = M[[P.index(q) for q in ((1, 3, 4), (3, 1, 4), (3, 4, 1))]]  # leg 1 after 2, 3, 4
    g = lambda j: t[1, j]
    Sig = np.cumsum([0, g(2), g(3), g(4), g(5)])  # slots before 2, after 2, 3, 4, 5
    r = np.array([np.cos(np.pi * Sig), np.sin(np.pi * Sig)])
    ends = -np.linalg.solve(r[:, [0, 4]], r[:, 1:4] @ inner)
    return np.vstack([ends[:1], inner, ends[1:]])


for a1, a2 in ((1, 1), (1, .8)):
    for N in (30, 40):
        X = (insertions(a1, N) + insertions(a2, N)) / 2
        X = X / np.linalg.norm(X, axis=1)[:, None]
        sv = np.linalg.svd(X, compute_uv=False)
        print(f"n=6 average of alpha'={a1},{a2} (N={N}): singular values of the 5 x 6 insertion matrix", np.array2string(sv, precision=3))
