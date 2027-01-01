"""Theorem 58, independent solver: residues as unknown Laurent polynomials in the boost, all insertion relations. Usage: check_thm58.py"""
import itertools, math
import numpy as np
r = np.random.default_rng(11)
eta = np.array([1.]*4+[-1.]*4); dot = lambda a, b: (eta*a*b).sum()
def null(k):   # null vector, signature (4,4)
    a, b = r.normal(size=4), r.normal(size=4); return k*np.r_[a/np.linalg.norm(a), b/np.linalg.norm(b)]
def newton(k, P):
    """k null momenta with sum P, by Newton iteration."""
    x = np.array([null(.8) for _ in range(k)])
    for _ in range(200):
        F = np.r_[(x*x*eta).sum(1), x.sum(0)-P]
        if abs(F).max() < 1e-13: return x
        Jc = np.zeros((k+8, 8*k))
        for i in range(k): Jc[i, 8*i:8*i+8] = 2*eta*x[i]; Jc[k:, 8*i:8*i+8] = np.eye(8)
        x = x-(np.linalg.pinv(Jc)@F).reshape(k, 8)
    return None
def kin(n, I, m):
    J = [j for j in range(n) if j not in I]
    while True:
        P = np.zeros(8); P[0] = np.sqrt(m)
        x, y = newton(len(I), P), newton(len(J), -P)
        if x is None or y is None: continue
        a = r.normal(size=3); a /= np.linalg.norm(a); b = r.normal(size=4); b /= np.linalg.norm(b)
        q, qb = np.r_[0, a, b]/2, np.r_[0, a, -b]        # q.qb = 1
        p = np.zeros((n, 8)); p[list(I)] = x; p[J] = y
        def s(z):
            w = p.copy()
            for i in I: w[i] = p[i]+(z-1)*dot(p[i], qb)*q+(1/z-1)*dot(p[i], q)*qb
            return 2*(w*eta)@w.T
        S = s(1.); c = np.array([[2*dot(p[i], qb)*dot(q, p[j]) for j in J] for i in I])
        if abs(c).min() > .15 and max(abs(s(z)).max() for z in (.5, 2, -.5, -2)) < 14: return s
def solve(n, I, m, deg, kap):
    s = kin(n, I, m); orders = [(0,)+o for o in itertools.permutations(range(1, n))]; at = {o: i for i, o in enumerate(orders)}
    pw = np.arange(-deg, deg+1); G = 0
    for _ in range(12*deg+30):
        z = r.choice([-1, 1])*r.uniform(.5, 2); A = s(z); rows = []
        for l in range(n):
            oth = [x for x in range(n) if x != l]
            for rest in itertools.permutations(oth[1:]):
                for cut in range(n-1) if n < 6 else (0,):          # start the cycle anywhere: arcs across the cut
                    R = (oth[0],)+rest; R = R[cut:]+R[:cut]
                    if n < 6 and cut and r.random() > .3: continue
                    for sg in (1, -1):
                        v = np.zeros((len(orders), len(pw)), complex)
                        for k in range(1, n):
                            o = R[:k]+(l,)+R[k:]; h = o.index(0); v[at[o[h:]+o[:h]]] += np.exp(1j*sg*kap*sum(A[l, y] for y in R[:k]))*z**pw.astype(float)
                        rows.append(v.ravel()/abs(v).max())
        rows = np.array(rows); G = G+rows.conj().T@rows
    ev, V = np.linalg.eigh(G); sv = np.sqrt(abs(ev)/ev[-1]); d = int((sv < 1e-6).sum())
    pl = [any({o[(a+b) % n] for b in range(len(I))} == set(I) for a in range(n)) for o in orders]
    W = abs(V[:, :d]).reshape(len(orders), len(pw), d) if d else np.zeros((len(orders), 1, 1))
    return d, sv[d], W[~np.array(pl)].max()
f = math.factorial
for n, I, deg in ((4, (0, 2), 3), (5, (1, 3), 3), (5, (0, 2, 3), 2), (6, (1, 4), 1), (6, (0, 2, 4), 1)):
    for m, kap in ((1, np.pi), (3, np.pi), (1.3, np.pi), (1, np.pi*(1+.08j)), (1.3, np.pi/1.3)):
        want = f(len(I)-2)*f(n-len(I)-2)*(2*deg+1) if abs(kap*m/np.pi-round((kap*m/np.pi).real)) < 1e-9 else 0
        d, gap, off = solve(n, I, m, deg, kap); print(n, I, "deg", deg, "m", m, "kappa/pi %s" % (kap/np.pi), "dim", d, "predicted", want, "gap %.1e nonplanar %.1e" % (gap, off), flush=True)
