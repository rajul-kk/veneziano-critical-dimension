"""Do D=4 gluons generate the whole tower? Rank of the span of multi-gluon residues at level N. Usage: python gen.py <level> <legs> <samples>"""
import sys
import numpy as np
from math import factorial
N, legs, S = map(int, sys.argv[1:]); eta = np.array([-1., 1, 1, 1]); rng = np.random.default_rng(3)
dot = lambda a, b: (eta*a*b).sum()
# state: dict (b, f): b tuple of (n,mu) bosons, f tuple of (2r,mu) fermions, both sorted
def add(o, k, x):
    if x: o[k] = o.get(k, 0)+x
def lev(k): return 2*sum(n for n, _ in k[0])+sum(r for r, _ in k[1])
def psi(v, st, top):                          # v.psi(1) = sum over all modes, dropping level > top
    o = {}
    for (b, f), c in st.items():
        L = lev((b, f))
        for i, (r, m) in enumerate(f): add(o, (b, f[:i]+f[i+1:]), c*(-1)**i*v[m])       # {psi_r^m, psi_-r^m} = eta; v.psi has eta v
        for r in range(1, top-L+1, 2):
            for m in range(4):
                if (r, m) not in f:
                    g = tuple(sorted(f+((r, m),))); add(o, (b, g), c*(-1)**g.index((r, m))*eta[m]*v[m])
    return o
def low(v, n, st):                            # v.alpha_n, n > 0
    o = {}
    for (b, f), c in st.items():
        for x in set(b):
            if x[0] == n:
                g = list(b); g.remove(x); add(o, (tuple(g), f), c*n*b.count(x)*v[x[1]])
    return o
def up(v, n, st, top):
    o = {}
    for (b, f), c in st.items():
        if lev((b, f))+2*n <= top:
            for m in range(4): add(o, (tuple(sorted(b+((n, m),))), f), c*eta[m]*v[m])
    return o
def comb(*ts):
    o = {}
    for a, s in ts:
        for k, x in s.items(): add(o, k, a*x)
    return o
def vertex(k, e, p, st, L):                   # project V(1) st on level L/2
    for n in range(1, L+4):
        t = low(k, n, st); s = st; j = 1
        while t: s = comb((1, s), ((-1/n)**j/factorial(j), t)); t = low(k, n, t); j += 1
        st = s
    a = comb((dot(e, p), st), (1, psi(k, psi(e, st, L+2+max(map(lev, st), default=0)), L)))
    for n in range(1, L+4): a = comb((1, a), (1, low(e, n, st)), (1, up(e, n, st, L)))
    for n in range(1, L//2+1):
        t = up(k, n, a, L); s = a; j = 1
        while t: s = comb((1, s), ((1/n)**j/factorial(j), t)); t = up(k, n, t, L); j += 1
        a = s
    return {q: x for q, x in a.items() if lev(q) == L}
def null():
    v = rng.normal(size=3); v /= np.linalg.norm(v); return np.r_[1., v]
def pol(k):                                   # random polarisation, k.e = 0, random gauge part
    e = np.r_[0., np.cross(k[1:], rng.normal(size=3))]; return e/np.linalg.norm(e)+.3*rng.normal()*k
K = np.array([np.sqrt(2*N), 0, 0, 0]); vecs = []
while len(vecs) < S:
    P = K; ks = []
    lv = [N]+sorted(rng.integers(0, N+1, legs-2), reverse=True)+[None]
    for j in lv[1:]:
        k = null()
        if j is None: ks.append(P); break
        k = k*(dot(P, P)+2*j)/(2*dot(P, k)); ks.append(k); P = P-k
    # last P must be a massless gluon: choose the innermost level 0
    if abs(dot(P, P)) > 1e-9: 
        k = null(); k = k*dot(P, P)/(2*dot(P, k)); ks[-1] = k; ks.append(P-k)
    ks = [k for k in ks if abs(k[0]) > 1e-9]
    if len(ks) < 2 or max(abs(dot(k, k)) for k in ks) > 1e-7: continue
    ks = ks[::-1]; p = ks[0]; st = psi(pol(p), {((), ()): 1.}, 1)
    for k in ks[1:]:
        q = p+k; L = 1+int(round(-dot(q, q))); st = vertex(k, pol(k), p, st, L); p = q
    n = max(map(abs, st.values()), default=0)
    if n > 1e-9: vecs.append({a: x/n for a, x in st.items()})
basis = {a: i for i, a in enumerate(sorted({a for v in vecs for a in v}))}
M = np.zeros((len(vecs), len(basis)))
for i, v in enumerate(vecs):
    for a, x in v.items(): M[i, basis[a]] = x
from collections import Counter
def nm(a):
    x = 1.
    for (n, m), c in Counter(a[0]).items(): x *= factorial(c)*(n*eta[m])**c
    for r, m in a[1]: x *= eta[m]
    return x
D = np.array([nm(a) for a in basis]); g = (M*D)@M.T
w = np.linalg.eigvalsh(g); w = w[np.argsort(-abs(w))]
print(f'level {N}, up to {legs} gluons, {len(vecs)} vectors, Fock dim {len(basis)}: |eigenvalues| around the expected rank', [2, 7, 24, 68][N])
r = [2, 7, 24, 68][N]; print('  ', w[max(0, r-3):r], '|', w[r:r+3], ' negative above 1e-7:', int((w < -1e-7*w[0]).sum()))
