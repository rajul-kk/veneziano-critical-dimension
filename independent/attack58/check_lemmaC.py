"""Lemma C and the massive-leg rank, own bi-adjoint amplitudes. Usage: check_lemmaC.py"""
import itertools
from functools import lru_cache
import numpy as np
r = np.random.default_rng(5)
def trees(o):
    """Channel sets (as frozensets without the last leg) of planar cubic trees of ordering o."""
    o = tuple(o); k = o.index(max(o)); o = o[k+1:]+o[:k]
    @lru_cache(None)
    def t(i, j):
        if j-i == 1: return [frozenset()]
        me = frozenset([frozenset(o[i:j])]) if j-i < len(o) else frozenset()
        return [a | b | me for k in range(i+1, j) for a in t(i, k) for b in t(k, j)]
    return set(t(0, len(o)))
def kin(n):
    s = r.uniform(.3, 1.5, (n, n)); s = np.triu(s, 1); s += s.T      # generic s_ij, momentum conserving, any D
    for _ in range(1): pass
    u = np.zeros((n, n)); idx = [(i, j) for i in range(n) for j in range(i+1, n)]
    M = np.array([[1. if k in e else 0 for e in idx] for k in range(n)])
    v = np.array([s[e] for e in idx]); v -= np.linalg.pinv(M)@(M@v)
    for e, x in zip(idx, v): u[e] = u[e[::-1]] = x
    return u
def m2(a, b, s):
    val = 0
    for T in trees(a) & trees(b): val += np.prod([1/sum(s[i, j] for i, j in itertools.combinations(sorted(S), 2)) for S in T])
    return val                                    # sign depends on (a, b) only and is fixed by relative flips below
def sign(a, b):
    """Relative sign from flips of one common tree."""
    T = next(iter(trees(a) & trees(b)), None)
    if T is None: return 0
    n = len(a); L = frozenset(range(n-1)); cl = set(T) | {L} | {frozenset([i]) for i in range(n-1)}; sg = 1
    def first(o, X, Yy):
        k = o.index(n-1); o = o[k+1:]+o[:k]; return o.index(next(iter(X))) < o.index(next(iter(Yy)))
    for S in [c for c in cl if len(c) > 1]:
        kids = [c for c in cl if c < S and not any(c < d < S for d in cl)]
        if first(a, *kids) != first(b, *kids): sg = -sg
    return sg
mm = lambda a, b, s: sign(a, b)*m2(a, b, s)
for n in (4, 5, 6):
    s0 = kin(n); c = r.uniform(.5, 1.5, n)
    c = np.array([0, 0, *r.uniform(.5, 1.5, n-2)]); c[-1] = -c[2:-1].sum()
    bas = [(0, 1)+p+(n-1,) for p in itertools.permutations(range(2, n-1))]
    non = [(0,)+p+(n-1,) for p in itertools.permutations(range(1, n-1)) if p[0] != 1]
    out = []
    for z in (1e3, 1e4):
        s = s0.copy()
        for j in range(2, n): s[1, j] += z*c[j]; s[j, 1] = s[1, j]; s[0, j] -= z*c[j]; s[j, 0] = s[0, j]
        A = np.array([[mm(a, b, s) for b in bas] for a in bas]); X = np.array([[mm(a, b, s) for b in bas] for a in non])
        out.append((np.linalg.svd(A*s[0, 1])[1].min(), abs(X@np.linalg.inv(A)).max()))
    print("n", n, "least singular value of s12*m (must stay finite)", out[0][0], out[1][0], "power of C", np.log10(out[1][1]/out[0][1]))
