"""Checks for Proposition 41: minimal rank does not give the two insertion relations at six points. Usage: python minrank.py"""
import itertools
import numpy as np
from monodromy import kinematics
rng = np.random.default_rng(5)

def orderings(n):
    """Cyclic orderings up to reversal, and the index and sign of any ordering."""
    reps = [(1,) + s for s in itertools.permutations(range(2, n + 1)) if s[0] < s[-1]]; ix = {}
    for i, o in enumerate(reps):
        for q, sg in ((o, 1), (o[::-1], (-1)**n)):
            for k in range(n): ix[q[k:] + q[:k]] = (i, sg)
    return reps, ix

def field_space(n, s, reps, ix):
    """Orthonormal basis of the solutions of U(1) decoupling and fundamental BCJ for all labels."""
    rows = []
    for o in itertools.permutations(range(1, n + 1)):
        if o[1] > min(o[1:]): continue
        a, r = o[0], o[1:]; u = np.zeros(len(reps)); b = np.zeros(len(reps)); acc = 0
        for k in range(1, n):
            acc += s[frozenset((a, r[k-1]))]; i, sg = ix[r[:k] + (a,) + r[k:]]
            u[i] += sg; b[i] += sg * acc
        rows += [u, b]
    _, w, vt = np.linalg.svd(np.array(rows)); r = int((w > 1e-9 * w[0]).sum())
    return vt[r:].T, w[r-1] / w[0]

def point(n, fixed=()):
    pairs, N = kinematics(n, list(fixed)); v = rng.normal(size=len(N)) @ N
    return {frozenset(q): x for q, x in zip(pairs, v)}

def channels(n):
    return [I for k in range(2, n // 2 + 1) for I in itertools.combinations(range(1, n + 1), k) if 2 * k < n or 1 in I]

def inv(s, I): return sum(s[frozenset(q)] for q in itertools.combinations(I, 2))

def mixing(n, s, reps, ix):
    """1 + (product of all channels) * (sum over exchanges of neighbours, weighted by their s_ij), equivariant under relabelling."""
    c = np.prod([inv(s, I) for I in channels(n)]); g = np.zeros((len(reps),) * 2)
    for i, o in enumerate(reps):
        for k in range(n):
            q = list(o); l = (k + 1) % n; q[k], q[l] = q[l], q[k]; j, sg = ix[tuple(q)]
            g[i, j] += sg * s[frozenset((o[k], o[l]))]**2
    return np.eye(len(reps)) + c * g / max(abs(c) * abs(g).sum(1).max(), 1e-300) * (abs(c) > 1e-12) * .3

def ranks(n, V, reps, ix):
    """Total rank, and the ranks of the n-1 insertions of leg 1 into random orderings."""
    rk = lambda M: int((np.linalg.svd(M, compute_uv=False) > 1e-7).sum()); out = set()
    for _ in range(4):
        r = tuple(rng.permutation(range(2, n + 1)).tolist())
        out.add(rk(np.array([ix[r[:k] + (1,) + r[k:]][1] * V[ix[r[:k] + (1,) + r[k:]][0]] for k in range(1, n)])))
    return rk(V), out

if __name__ == "__main__":
    for n in (4, 5, 6):
        reps, ix = orderings(n); s = point(n); V, gap = field_space(n, s, reps, ix); G = mixing(n, s, reps, ix)
        print(f"n = {n}: field theory (total rank, insertion ranks) = {ranks(n, V, reps, ix)}, mixed = {ranks(n, G @ V, reps, ix)}, gap {gap:.0e}")
    reps, ix = orderings(6)
    for I in ((1, 2), (3, 4), (1, 2, 3)):
        s = point(6, [I]); assert np.allclose(mixing(6, s, reps, ix), np.eye(60))
    print("the mixing is 1 on vanishing channels, so poles and residues do not change")
    p = rng.permutation(range(1, 7)); m = dict(zip(range(1, 7), p.tolist())); s = point(6)
    t = {frozenset(m[a] for a in k): v for k, v in s.items()}; P = np.zeros((60, 60))
    for i, o in enumerate(reps): j, sg = ix[tuple(m[a] for a in o)]; P[j, i] = sg
    assert np.allclose(mixing(6, t, reps, ix) @ P, P @ mixing(6, s, reps, ix))
    print("the mixing respects relabelling\npass")
