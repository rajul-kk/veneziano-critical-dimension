"""Explicit light-cone action of A^i_m and J^{i-} on (d bosons, d fermions) x N=1 vacuum module: Lorentz closure, commutators, span generated from the gluon. Usage: python irrep.py"""
import numpy as np, itertools, sys
from math import sqrt
def vac(c, top):                              # orthonormal matrices of L_m, G_r on the N=1 vacuum module, doubled levels <= top
    def words(N):
        out = []
        def g(l, mx, cur):
            if l == 0: out.append(tuple(cur)); return
            for r in range(min(mx, l), 2, -1):
                if r % 2: g(l-r, r-1, cur+[('G', -r)])
        def f(l, mx, cur):
            g(l, 99, cur)
            for n in range(min(mx, l), 3, -1):
                if n % 2 == 0: f(l-n, n, cur+[('L', -n)])
        f(N, N, []); return out
    memo = {}
    def vev(w):
        if not w: return 1.
        if sum(x[1] for x in w): return 0.
        if w in memo: return memo[w]
        i = max((i for i in range(len(w)) if w[i][1] > 0 or (w[i][1] >= -2 and w[i][0] == 'L') or (w[i][1] == -1)), default=None)
        if i is None: return 0.
        if i == len(w)-1: return 0.            # L_{>=-1}, G_{>=-1/2} kill the vacuum
        a, b = w[i], w[i+1]; l, r = w[:i], w[i+2:]; s = a[1]+b[1]; m, n = a[1]/2, b[1]/2
        t = (-1 if a[0] == b[0] == 'G' else 1)*vev(l+(b, a)+r)
        if a[0] == b[0] == 'L': k, q, z = m-n, 'L', c/12*(m**3-m)
        elif a[0] == b[0]: k, q, z = 2., 'L', c/3*(m*m-.25)
        elif a[0] == 'L': k, q, z = m/2-n, 'G', 0
        else: k, q, z = m-n/2, 'G', 0
        if k: t += k*vev(l+((q, s),)+r)
        if s == 0 and z: t += z*vev(l+r)
        memo[w] = t; return t
    adj = lambda w: tuple((k, -m) for k, m in reversed(w))
    W = {N: words(N) for N in range(top+1)}; T = {}; idx = []
    for N in W:
        if W[N]:
            G = np.array([[vev(adj(x)+y) for y in W[N]] for x in W[N]]); e, U = np.linalg.eigh(G)
            keep = e > 1e-9; assert e.min() > -1e-9; T[N] = U[:, keep]/np.sqrt(e[keep])
            idx += [(N, j) for j in range(keep.sum())]
    pos = {x: i for i, x in enumerate(idx)}
    def mode(k, m):
        M = np.zeros((len(idx),)*2)
        for N in T:
            K = N-m
            if K in T:
                X = T[K].T@np.array([[vev(adj(x)+((k, m),)+y) for y in W[N]] for x in W[K]])@T[N]
                for a in range(X.shape[0]):
                    for b in range(X.shape[1]): M[pos[K, a], pos[N, b]] = X[a, b]
        return M
    return [N for N, _ in idx], mode
def no(x, y, mx, my, sgn): return x@y if mx <= my else sgn*(y@x)         # normal order: raising (negative) left
def build(d, c, top):
    vl, mode = vac(c, top)
    osc = [('b', n, i) for n in range(2, top+1, 2) for i in range(d)]+[('f', r, i) for r in range(1, top+1, 2) for i in range(d)]
    S = []
    def rec(j, left, cur):
        if j == len(osc):
            for v, l in enumerate(vl):
                if l <= left: S.append((tuple(cur), v))
            return
        k, n, _ = osc[j]
        for m in range((left//n if k == 'b' else min(1, left//n))+1): rec(j+1, left-m*n, cur+[m])
    rec(0, top, []); ix = {s: i for i, s in enumerate(S)}; n = len(S)
    lev = np.array([sum(m*o[1] for m, o in zip(s[0], osc))+vl[s[1]] for s in S])
    nf = np.array([sum(m for m, o in zip(s[0], osc) if o[0] == 'f') for s in S])
    par = (nf+np.array([vl[s[1]] for s in S])) % 2
    def low(o):
        j = osc.index(o); M = np.zeros((n, n))
        for s, a in ix.items():
            m = s[0][j]
            if m:
                t = list(s[0]); t[j] -= 1
                f = sqrt(m*o[1]/2) if o[0] == 'b' else (-1)**sum(s[0][q] for q in range(j) if osc[q][0] == 'f')
                M[ix[tuple(t), s[1]], a] = f
        return M
    Z = np.zeros((n, n)); C = {o: low(o) for o in osc}
    A = lambda i, m: Z if m == 0 or abs(m) > top else (C['b', m, i] if m > 0 else C['b', -m, i].T)
    B = lambda i, r: Z if abs(r) > top else (C['f', r, i] if r > 0 else C['f', -r, i].T)
    def inner(k, m):
        X = mode(k, m); M = np.zeros((n, n))
        for (t, v), a in ix.items():
            for u in np.nonzero(X[:, v])[0]:
                if (t, u) in ix: M[ix[t, u], a] = X[u, v]*((-1)**nf[a] if k == 'G' else 1)
        return M
    R = range(-top, top+1)
    ev = [m for m in R if m % 2 == 0]; od = [m for m in R if m % 2]
    def Lt(m):                                 # all indices doubled, m > 0 here
        M = inner('L', m)
        for i in range(d):
            for k in ev: M = M+.5*no(A(i, k), A(i, m-k), k, m-k, 1)
            for r in od:
                if abs(m-r) <= top: M = M+.5*(r/2-m/4)*no(B(i, m-r), B(i, r), m-r, r, -1)
        return M
    def Gt(r):
        M = inner('G', r)
        for i in range(d):
            for k in ev: M = M+no(A(i, k), B(i, r-k), k, r-k, 1)
        return M
    L = {m: Lt(m) for m in ev if m > 0}; G = {r: Gt(r) for r in od if r > 0}
    J = []
    for j in range(d):
        M = Z
        for m in L: M = M+(2/m)*A(j, -m)@L[m]
        for r in G: M = M+B(j, -r)@G[r]
        J.append(M-M.T)
    return dict(A=A, B=B, L=L, G=G, J=J, lev=lev, par=par, n=n, ev=ev, od=od, Z=Z, inner=inner, top=top)
def closure(o, i=0, j=1):
    K = o['J'][i]@o['J'][j]-o['J'][j]@o['J'][i]; M = o['Z']
    for m in o['ev']:
        if m > 0: M = M+(2/m)*(o['A'](i, -m)@o['A'](j, m)-o['A'](j, -m)@o['A'](i, m))
    for r in o['od']:
        if r > 0: M = M+o['B'](i, -r)@o['B'](j, r)-o['B'](j, -r)@o['B'](i, r)
    odd = o['par'] == 1; Y = (np.diag(o['lev']-1.)@M)[np.ix_(odd, odd)]; K = K[np.ix_(odd, odd)]
    return min(abs(K-Y).max(), abs(K+Y).max())
def span(o, ops):                             # span generated from the gluon states (odd, lowest level) by ops, kept level by level
    g = np.eye(o['n'])[:, (o['lev'] == 1) & (o['par'] == 1)]; V = g; new = g
    while new.shape[1]:
        X = np.hstack([M@new for M in ops]); X = X-V@(V.T@X); X = X-V@(V.T@X)
        U, s, _ = np.linalg.svd(X, full_matrices=False); new = U[:, s > 1e-8]; V = np.hstack([V, new])
    P = V@V.T
    return [round(np.trace(P[np.ix_(o['lev'] == l, o['lev'] == l)])) for l in range(1, o['top']+1, 2)], [int(((o['lev'] == l) & (o['par'] == 1)).sum()) for l in range(1, o['top']+1, 2)]
if __name__ == '__main__':
    for c in (9, 8, 10): o = build(2, c, 7); print('D=4, c=%g: max violation of [J1,J2] = +-2(L0-1/2) S12 on odd states: %.2e' % (c, closure(o)))
    o = build(2, 9, 9); A, B, L, J = o['A'], o['B'], o['L'], o['J']
    # commutator [A^i_m, J^j] = delta L_m + m R^{ij}_m + (m sum_n (A^j_{-n}A^i_{m+n} - A^i_{m-n}A^j_n)/n); compare below the truncation level
    err = 0
    for m in (2, 4, 6):
        for i in (0, 1):
            for j in (0, 1):
                K = A(i, m)@J[j]-J[j]@A(i, m); T = (L[m] if i == j else 0)+0*o['Z']
                for k in o['ev']:
                    if k > 0: T = T+(m/2)*(2/k)*(A(j, -k)@A(i, m+k)-A(i, m-k)@A(j, k))
                for r in o['od']:
                    if abs(m-r) <= o['top']: T = T+(m/2)*no(B(j, r), B(i, m-r), r, m-r, -1)*(i != j)
                ok = o['lev'] <= o['top']-0; err = max(err, abs((K-T)[:, ok]).max())
    print('[A,J] formula, max error: %.2e' % err)
    # J minus terms in A, R, L is Q_0 = sum B^j_{-r} G_r(internal) - h.c.
    ops = lambda o, d: [o['A'](i, s*m) for i in range(d) for m in o['ev'] if m > 0 for s in (1, -1)]+o['J']
    print('D=4 span of A, J on the gluon (levels 0..4) and dimension of the odd space:', span(o, ops(o, 2)))
    print('D=4 span of A alone:', span(o, ops(o, 2)[:-2])[0])
    for D, top in ((5, 5), (6, 5), (7, 5), (8, 3), (9, 3)):
        d = D-2; o = build(d, 1.5*(10-D), top)
        rot = []
        for i, j in itertools.combinations(range(d), 2):
            rot.append(sum(((2/m)*(o['A'](i, -m)@o['A'](j, m)-o['A'](j, -m)@o['A'](i, m)) for m in o['ev'] if m > 0), o['Z'])+sum((o['B'](i, -r)@o['B'](j, r)-o['B'](j, -r)@o['B'](i, r) for r in o['od'] if r > 0), o['Z']))
        print(f'D={D}: closure %.1e, span vs odd space' % closure(o), span(o, ops(o, d)+rot), flush=True)
