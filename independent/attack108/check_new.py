"""Checks of the rewritten steps: Step 1 span, Step 2 embedding, Lemmas 4.5, 4.6, 4.9, and the D = 4 pole. Usage: python check_new.py"""
from itertools import combinations, permutations
from math import factorial
import numpy as np
import mpmath as mp

rng = np.random.default_rng(3)
dot = lambda a, b: (a * b).sum()
cr = lambda *s: rng.normal(size=s) + 1j * rng.normal(size=s)


def solve(rows, rhs):
    """Random null vector v with v.rows = rhs."""
    A = np.array(rows).reshape(len(rows), -1)
    v0 = np.linalg.lstsq(A, np.array(rhs), rcond=None)[0]
    N = np.linalg.svd(A)[2][len(rows):].conj().T
    n1, n2 = N @ cr(N.shape[1]), N @ cr(N.shape[1])
    if N.shape[1] == 1:
        n2 = 0 * n1
    a, b, c = dot(n1, n1), 2 * dot(v0 + n2, n1), dot(v0 + n2, v0 + n2)
    return v0 + n2 + n1 * (-b + np.sqrt(b * b - 4 * a * c)) / (2 * a)


def null(D):
    return solve([cr(D)], [1])


def split(K):
    a = solve([K], [dot(K, K) / 2])
    return a, K - a


rk = lambda M: int((np.linalg.svd(np.array(M), compute_uv=False) > 1e-8 * np.linalg.svd(np.array(M), compute_uv=False)[0]).sum())

# Step 1: the three bullets
D = 10
x = null(D); y = solve([x], [0]); P = x + y
def perp(*c):
    A = np.array([c_[0] for c_ in c]); r = np.array([c_[1] for c_ in c])
    v0 = np.linalg.lstsq(A, r, rcond=None)[0]; N = np.linalg.svd(A)[2][len(c):].conj().T
    return v0 + N @ cr(N.shape[1])
w = lambda ex, ey: dot(ex, ey) * x + dot(y, ex) * ey - dot(x, ey) * ex
b1 = [w(perp((x, 0), (y, 0)), perp((x, 0), (y, 0))) for _ in range(9)]
b2 = [w(perp((x, 0), (y, 1)), perp((x, 0), (y, 0))) for _ in range(20)]
b3 = [w(perp((x, 0), (y, 1)), perp((x, 1), (y, 0))) for _ in range(1)]
print("Step 1 span mod P:", rk([P] + b1) - 1, rk([P] + b1 + b2) - 1, rk([P] + b1 + b2 + b3) - 1, "expected 1, D-3 = 7, D-2 = 8; |w.P| =", abs(max(dot(v, P) for v in b1 + b2 + b3)))

# Step 2: n = 5 into 7 legs, prescribed s_1k and s_jk
for D in (4, 10):
    p1, c, i = null(D), null(D), null(D)
    S = p1 + c + i
    j, Pn = split(-S)          # p1 + c + i + j + Pn = 0, all null
    P_ = Pn
    s1ij = dot(p1 + i + j, p1 + i + j)
    a, b = 0.7, -1.3           # wanted s_1k, s_jk
    k = solve([p1, j, i], [a / 2, b / 2, (-s1ij - a - b) / 2])
    l, m = split(P_ - k)
    err = [dot(v, v) for v in (p1, c, i, j, k, l, m)] + list(p1 + c + i + j + k + l + m) + [
        dot(p1 + c + i + j, p1 + c + i + j), dot(p1 + i + j + k, p1 + i + j + k), 2 * dot(p1, k) - a, 2 * dot(j, k) - b]
    print("Step 2, n=5, D =", D, "max violation", max(map(abs, err)))


# Lemma 4.9: bi-adjoint double-ordered amplitudes by summing planar trees
def trees(word):
    """All sets of proper sub-blocks (len >= 2) of planar binary trees on a word."""
    if len(word) == 1:
        return [frozenset()]
    out = []
    for q in range(1, len(word)):
        for A in trees(word[:q]):
            for B in trees(word[q:]):
                out.append(A | B | {frozenset(u) for u in (word[:q], word[q:]) if len(u) > 1})
    return out


def sgn(tree_word_a, tree_word_b, T):
    """Number of vertices at which the two orders differ, as a sign."""
    full = frozenset(tree_word_a)
    s = 1
    for blk in list(T) + [full]:
        pos = lambda word: [q for q in word if q in blk]
        sub = [B for B in T if B < blk and not any(B < C < blk for C in T)]
        covered = frozenset().union(*sub) if sub else frozenset()
        kids = sub + [frozenset([q]) for q in blk - covered]
        f = pos(tree_word_a)[0] in kids[0]
        g = pos(tree_word_b)[0] in kids[0]
        s *= 1 if f == g else -1
    return s


def m(a, b, sI):
    """Double-ordered amplitude; the last leg is the root."""
    a, b = a[:-1], b[:-1]
    Tb = set(trees(b))
    return sum(sgn(a, b, T) * np.prod([1 / sI(I) for I in T]) for T in trees(a) if T in Tb)


for n in (4, 5, 6):
    D = 8
    p = [null(D) for _ in range(n - 2)]
    a, b = split(-sum(p)); P = a + b
    mom = {1: a, 2: b, **{q + 3: p[q] for q in range(n - 2)}}
    q = cr(D); q -= P * dot(q, P) / dot(P, P); q /= np.sqrt(dot(q, q))
    r = cr(D); r -= P * dot(r, P) / dot(P, P); r -= q * dot(r, q); r /= np.sqrt(dot(r, r))
    q, qt = q + 1j * r, q - 1j * r; N = dot(q, qt)
    boost = lambda v, z: v + (z - 1) * q * dot(v, qt) / N + (1 / z - 1) * qt * dot(v, q) / N
    def smat(z):
        M = {**mom, 1: boost(mom[1], z), 2: boost(mom[2], z)}
        return lambda I: (lambda v: dot(v, v))(sum(M[q_] for q_ in I))
    rows = [(1, 2) + t + (n,) for t in permutations(range(3, n))]
    M = lambda z: np.array([[m(A, B, smat(z)) for B in rows] for A in rows])
    mom0 = {**mom, 0: P}
    s0 = lambda I: (lambda v: dot(v, v))(sum(mom0[q_] for q_ in I))
    rr = [(0,) + t + (n,) for t in permutations(range(3, n))]
    # P off shell is fine: block invariants use P = p1 + p2
    M0 = np.array([[m(A, B, s0) for B in rr] for A in rr])
    al = (1, 3, 2) + tuple(range(4, n + 1))
    C = lambda z: np.array([m(al, B, smat(z)) for B in rows]) @ np.linalg.inv(M(z))
    lim = abs(M(1e6) * dot(P, P) - M0).max() / abs(M0).max()
    print("Lemma 4.9 n =", n, "limit m*s12 = m(P..):", f"{lim:.1e}", "rank", rk(M0), "of", factorial(n - 3), "cond %.1e" % np.linalg.cond(M0),
          "power of C %.3f" % np.log10(abs(C(1e5)).max() / abs(C(1e4)).max()))

# Lemma 4.5: weights of pairs in the powers of z; Lemma 4.6: cancellation of the exponentials
for n in range(4, 9):
    J = range(3, n + 1); I_ = range(3, n); W = {}
    for t in range(1, n - 2):
        for T in combinations(I_, t):
            for i in T:
                for j in set(J) - set(T):
                    e = tuple(sorted((i, j))); W[e] = W.get(e, 0) + factorial(t - 1) * factorial(n - 3 - t)
    assert set(W.values()) == {factorial(n - 3)}
print("Lemma 4.5 pair weights (n-3)! for n = 4..8")
g = lambda y: abs(mp.rgamma(1 + mp.mpc(.3, y)) * mp.gamma(1 + mp.mpc(.3 - .45, y)))
print("Lemma 4.6 one quotient, growth exponent", mp.log(g(1e5) / g(1e3)) / mp.log(100), "expected -kappa_T = -0.45; single 1/Gamma at 1e3: 10^%d" % int(mp.log10(abs(mp.rgamma(1 + mp.mpc(.3, 1e3))))))

# Section 5.6: order of the pole of G on [12] = 0 as the lambdas of 3, 4, 5, P become parallel
an = lambda a, b: a[0] * b[1] - a[1] * b[0]
val = []
l1, l2, lt1 = cr(2), cr(2), cr(2)
be, al = cr(2)
lam0 = cr(2); co = cr(3); de = cr(3, 2); lt = cr(3, 2)
for ep in (1e-3, 1e-5):
    # tilde_2 = be tilde_1, so P = (l1 + be l2) tilde_1
    lP0 = lam0 + ep * al * np.array([1, .3])
    L1 = lP0 - be * l2
    lam = [co[q] * lam0 + ep * de[q] for q in range(3)]
    # solve lP lt1 + sum lam_q lt_q = 0 for lt1, lt_3 given the others: 2x2 blocks
    A = np.array([lP0, lam[0]]).T
    X = np.linalg.solve(A, -(np.outer(lam[1], lt[1]) + np.outer(lam[2], lt[2])))
    if ep == 1e-3: ref = X
    t1, t3 = X
    d4 = an(lP0, lam[1]) * an(t1, lt[1]) * an(t1, t3) * an(lt[1], lt[2]) / an(lP0, lam[0]) / an(lam[1], lam[2])
    val.append((ep, abs(d4), abs(an(t1, lt[2])), abs(t1).max(), abs(an(L1, l2))))
print("Section 5.6 (eps, |Delta_4|, |[15]|, |tilde_1|, |<12>|):", *[tuple(f"{u:.2e}" for u in v) for v in val], sep="\n  ")
