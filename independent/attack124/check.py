"""Check the SL(3) step for D=4, n>=5 numerically. Usage: python check.py"""
import itertools, random
from mpmath import mp, mpc, mpf, matrix, det, eye, diag, norm, log
mp.dps = 60
random.seed(124)
TOL = mpf(10)**-40
c = lambda: mpc(random.uniform(-2, 2), random.uniform(-2, 2))
rnd = lambda r, k: matrix([[c() for _ in range(k)] for _ in range(r)])
close = lambda A, B: norm(A - B) < TOL
def ok(name, cond, extra=""):
    print("PASS" if cond else "FAIL", name, extra)
    assert cond, name
def sub(A, rows=None, cols=None):
    rows = range(A.rows) if rows is None else rows
    cols = range(A.cols) if cols is None else cols
    return matrix([[A[i, j] for j in cols] for i in rows])
def kin(n):
    L, M = rnd(2, n), rnd(n, 2)
    S = -sub(L, cols=range(2, n)) * sub(M, rows=range(2, n))
    X = sub(L, cols=[0, 1])**-1 * S
    for i, j in itertools.product(range(2), range(2)): M[i, j] = X[i, j]
    return L, M
def act(L, M, g, legs):
    """L -> Lg, M -> g^-1 M on the listed legs."""
    L2, M2 = L.copy(), M.copy()
    a, b = sub(L, cols=legs)*g, g**-1*sub(M, rows=legs)
    for k, i in enumerate(legs):
        for r in range(2): L2[r, i], M2[i, r] = a[r, k], b[k, r]
    return L2, M2
ang = lambda L, i, j: L[0, i]*L[1, j] - L[1, i]*L[0, j]
def PT(L, neg, order=None):
    n = L.cols; o = order or range(n); r = ang(L, *neg)**4
    for k in range(n): r /= ang(L, o[k], o[(k+1) % n])
    return r
def sl2():
    m = rnd(2, 2); return m/mp.sqrt(det(m))
def cross(a, b): return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]

for n in (5, 6):
    print("n =", n)
    L, M = kin(n)
    ok("momentum conservation at start", norm(L*M) < TOL)
    # pair rotation by (m, m') with m P m' = P
    for legs in ([0, 2], [0, 3]):
        A, At = sub(L, cols=legs), sub(M, rows=legs)
        P, m = A*At, sl2(); mt = P**-1*m**-1*P; h = A**-1*m*A
        ok(f"pair {[i+1 for i in legs]}: left m = right h, tilde: h^-1, det h = det m' = 1",
           close(m*A, A*h) and close(At*mt, h**-1*At) and abs(det(h)-1) < TOL and abs(det(mt)-1) < TOL)
        # polarisation bispinors: rotated eps = eps of rotated spinors with rotated reference
        mu, mub = rnd(2, 1), rnd(1, 2)
        for i in legs:
            l, lt = sub(L, cols=[i]), sub(M, rows=[i])
            a = lambda x, y: x[0]*y[1]-x[1]*y[0]
            ep = lambda l, lt, mu: mu*lt/a(mu, l)
            em = lambda l, lt, mub: l*mub/a(lt, mub)
            ok(f"  leg {i+1} eps+- transform with no little-group factor",
               close(m*ep(l, lt, mu)*mt, ep(m*l, lt*mt, m*mu)) and close(m*em(l, lt, mub)*mt, em(m*l, lt*mt, mub*mt)))
            d = ep(m*l, lt*mt, m*mu) - ep(m*l, lt*mt, mu)
            p = m*l*lt*mt
            ok("  reference change is a gauge shift", close(d, p*(d[0, 0]/p[0, 0])))
        L2, M2 = act(L, M, h, legs)
        ok("  momentum conserved", norm(L2*M2) < TOL)
        r = [PT(L2, x)/PT(L, x) for x in itertools.combinations(range(n), 2)]
        ok("  Parke-Taylor NOT invariant, all MHV configs", min(abs(x-1) for x in r) > 1e-3,
           f"min|ratio-1|={mp.nstr(min(abs(x-1) for x in r), 4)}")
    m = sl2()
    ok("control: common rotation of all legs leaves PT invariant", abs(PT(m*L, (0, 2))/PT(L, (0, 2))-1) < TOL)
    # SL(3) element
    legs = [0, 2, 3]; l3, m3 = sub(L, cols=legs), sub(M, rows=legs); K = l3*m3
    v = matrix(cross([l3[0, i] for i in range(3)], [l3[1, i] for i in range(3)]))
    w = matrix(cross([m3[i, 0] for i in range(3)], [m3[i, 1] for i in range(3)])).T
    ok("Lv=0, wM=0, wv=det K, det K != 0", norm(l3*v) < TOL and norm(w*m3) < TOL and abs((w*v)[0]-det(K)) < TOL and abs(det(K)) > 1e-3)
    if n == 5: ok("n=5: det K = <25>[25]", abs(det(K) - ang(L, 1, 4)*ang(M.T, 1, 4)) < TOL)
    t = c(); s = (1/t-1)/det(K); E = eye(3)+s*v*w; g = E*diag([t, 1, 1])
    ok("LE=L, EM=M, det E=1+s det K=1/t, det g=1", close(l3*E, l3) and close(E*m3, m3) and abs(det(E)-1/t) < TOL
       and abs(1+s*det(K)-1/t) < TOL and abs(det(g)-1) < TOL)
    L2, M2 = act(L, M, g, legs); L3, M3 = L.copy(), M.copy()
    for r in range(2): L3[r, 0] *= t; M3[0, r] /= t
    ok("g = little-group scaling of leg 1 only; momentum conserved", close(L2, L3) and close(M2, M3) and norm(L2*M2) < TOL)
    ok("PT weight t^2 (h1=-1), t^-2 (h1=+1)", abs(PT(L2, (0, 2))/PT(L, (0, 2))-t**2) < TOL and abs(PT(L2, (1, 2))/PT(L, (1, 2))-t**-2) < TOL)
    # growth under pair boosts, order (1..n)
    R = rnd(2, 2)
    def boosted(z, i, j, neg):
        A = sub(L, cols=[i, j]); m = R*diag([mp.sqrt(z), 1/mp.sqrt(z)])*R**-1
        return PT(act(L, M, A**-1*m*A, [i, j])[0], neg)
    def deg(i, j, neg):
        """Largest power of |z|^(+-1) at the two ends."""
        return max(int(mp.nint(log(abs(boosted(mpf(10)**(22*e), i, j, neg)/boosted(mpf(10)**(20*e), i, j, neg)), 100)))
                   for e in (1, -1))
    cf = list(itertools.combinations(range(n), 2))
    a, b, b2 = (max(deg(i, j, x) for x in cf) for i, j in ((0, 1), (0, 2), (0, 3)))
    ok("max boost power at both ends: adjacent (1,2) = 1; (1,3), (1,4) = 0", (a, b, b2) == (1, 0, 0))
    u = R**-1*sub(L, cols=[0]); br = lambda k: R[0, k]*L[1, 1]-R[1, k]*L[0, 1]
    z0 = -u[1]*br(1)/(u[0]*br(0))  # <12>(z) = u0 br(0) sqrt(z) + u1 br(1)/sqrt(z)
    r = [boosted(z0+h, 0, 2, (0, 2))*h for h in (mpf(10)**-15, mpf(10)**-17)]
    ok("PT has a simple pole on the (1,3) orbit at <12>(z)=0", abs(r[0]) > 1e-6 and abs(r[1]/r[0]-1) < 1e-10)

# generation of SL(3)
def e(i, j, x=1):
    a = eye(3); a[i, j] = x; return a
x, y = c(), c()
ok("group commutators give the 3-4 root groups", close(e(1, 0, x)*e(0, 2, y)*e(1, 0, -x)*e(0, 2, -y), e(1, 2, x*y))
   and close(e(2, 0, x)*e(0, 1, y)*e(2, 0, -x)*e(0, 1, -y), e(2, 1, x*y)))

# n=4 control: F^3 function survives every pair rotation; det K = 0 there
L, M = kin(4); Y = lambda L, M: ang(M.T, 0, 1)*ang(M.T, 2, 3)/ang(L, 0, 1)/ang(L, 2, 3)
good = True
for i, j in itertools.combinations(range(4), 2):
    good &= abs(Y(*act(L, M, sl2(), [i, j]))/Y(L, M)-1) < TOL
K = sub(L, cols=[0, 2, 3])*sub(M, rows=[0, 2, 3])
ok("n=4 control: nonzero Y invariant under all pairs, and det K = 0", good and abs(det(K)) < TOL)
