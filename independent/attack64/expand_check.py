"""Orders 3 to 5 of the I- to I+ map from 60-digit Taylor integration, against the formulas of NOSCATTER.md. Usage: python -X utf8 expand_check.py order3|0..5 (cone point number, 20 s each)|planes"""
import random
import sys
from mpmath import mp, mpf, exp, pi, lu_solve, matrix

mp.dps = 60
K, H = 60, mpf(2) / 5            # tiny data: u is close to sin t, so the series converge fast


def series(b, A, q, w, u, up):
    """Taylor coefficients; A = exp(2 beta) is carried as its own unknown."""
    b, A, q, w = ([[z] for z in v] for v in (b, A, q, w)); u = [u, up]
    pr = lambda f, g, n: mp.fdot((f[i], g[n - i]) for i in range(n + 1))
    dA, S = [[], [], []], [[], [], []]                       # dA = 2 q A; S_i = A_i - A_j - A_k ...
    r, dr, uu, qq, G = [[], [], []], [[], [], []], [], [], []
    for n in range(K):
        for i in range(3): dA[i].append(2 * pr(q[i], A[i], n))
        D = [[A[(i+1) % 3][m] - A[(i+2) % 3][m] for m in range(n+1)] for i in range(3)]
        dD = [[dA[(i+1) % 3][m] - dA[(i+2) % 3][m] for m in range(n+1)] for i in range(3)]
        for i in range(3):
            r[i].append(2 * (pr(A[i], A[i], n) - pr(D[i], D[i], n)))
            dr[i].append(4 * (pr(A[i], dA[i], n) - pr(D[i], dD[i], n)))
        uu.append(pr(u, u, n)); qq.append(sum(pr(z, z, n) for z in q))
        G.append(pr(uu, qq, n) / 2 - sum(z[n] for z in r) / 6)
        m = sum(z[n] for z in dr) / 3
        for i in range(3):
            b[i].append(pr(u, q[i], n) / (n+1))
            A[i].append(pr(u, dA[i], n) / (n+1))
            q[i].append(w[i][n] / (n+1))
            w[i].append((pr(G, q[i], n) - dr[i][n] + m) / (n+1))
        u.append(pr(G, u, n) / ((n+1) * (n+2)))
    return b, A, q, w, u


ev = lambda c, h: mp.polyval(c[::-1], h)


def M(z):
    """(beta+ - beta-, w+ + w-), components 1, 2."""
    x, y, X, Y = z
    b = [x, y, -x - y]; A = [exp(2 * v) for v in b]
    r = [2 * (A[i]**2 - (A[(i+1) % 3] - A[(i+2) % 3])**2) for i in range(3)]
    st = (b, A, [v - sum(r) / 3 for v in r], [X, Y, -X - Y], mpf(0), mpf(1)); t = mpf(0)
    while t < 6:
        s = series(*st); u = s[4]; du = [k * c for k, c in enumerate(u)][1:]
        if t > 1 and ev(u, H) <= 0:
            h = H / 2
            for _ in range(9): h -= ev(u, h) / ev(du, h)
            f = lambda c: ev(c, h)
            assert abs(ev(du, h) + 1) < mpf(10)**-38        # constraint u' = -1
            return [f(s[0][0]) - x, f(s[0][1]) - y, f(s[3][0]) + X, f(s[3][1]) + Y]
        st = tuple([ev(c, H) for c in v] for v in s[:4]) + (ev(u, H), ev(du, H)); t += H
    raise ValueError('no landing before t = 6')


def orders(z, dz=None):
    """Coefficients of M(e z + e^2 dz) in e, from nodes +-k e0, by solving a Vandermonde system."""
    e0 = mpf(10)**-4; nodes = [k * e0 for k in (1, -1, 2, -2, 3, -3, 4)]
    V = matrix(7, 7)
    for i, e in enumerate(nodes):
        for j in range(7): V[i, j] = (e / e0)**j
    vals = [M([e * a + e * e * c for a, c in zip(z, dz or [0] * 4)]) for e in nodes]
    out = []
    for comp in range(4):
        s = lu_solve(V, matrix([vals[i][comp] / nodes[i]**3 for i in range(7)]))
        out.append([s[j] / e0**j for j in range(4)])
    return [[o[j] for o in out] for j in range(3)]


vec = lambda x, y, X, Y: [x + 2*y, -2*x - y, -X - 2*Y, 2*X + Y]
rel = lambda a, b: max(abs(p - q) for p, q in zip(a, b)) / max(max(abs(q) for q in b), mpf(10)**-10)


def cone(c, s, p, r):
    c, s, p, r = map(mpf, (c, s, p, r)); f = (p - r) * (p + 2*r) * (2*p + r)
    D = -s * (7488*c*c + 7*s*s) * f / 1152
    z = [c*p, c*r, s*p, s*r]; v = vec(*z)
    _, m4, _ = orders(z)
    e4 = max(abs(a - 4 * pi * D * b) for a, b in zip(m4, v))
    k = D / (z[2]**2 + z[3]**2 + z[0]**2 + z[1]**2)          # Euclidean normal, not the script's one
    m3, m4b, m5 = orders(z, [k * z[3], -k * z[2], -k * z[1], k * z[0]])
    g = (576*c*c + s*s)**2 * (80640*c*c + 131*s*s) / 331776
    T = [pi * p * g * (p + 2*r) * f, -pi * r * g * (2*p + r) * f]
    got = [s * m5[i] + c * m5[i + 2] for i in (0, 1)]
    # potential test (not in NOSCATTER.md): order 5 should be the symplectic gradient of P = pi g f^2/6 on the cone
    dg = lambda dc, ds: mp.diff(lambda e: ((576*(c+e*dc)**2 + (s+e*ds)**2)**2 * (80640*(c+e*dc)**2 + 131*(s+e*ds)**2)) / 331776, 0)
    full = lambda a, i: a[i] if i < 2 else -a[0] - a[1]
    P, B, W = [p, r], m5[:2], m5[2:]
    dot = lambda a, b: sum(full(a, i) * full(b, i) for i in range(3))
    pot = max(abs(ds * dot(P, B) + dc * dot(P, W) - pi * f * f * dg(dc, ds) / 6) for dc, ds in ((1, 0), (0, 1)))
    return e4, max(map(abs, m4b)), rel(got, T), pot / max(map(abs, m5))


CONE = [(1, 1, 1, mpf(1)/3), (mpf(1)/9, -2, mpf(3)/7, -1), (1, 0, 1, mpf(1)/5), (0, 1, 1, mpf(1)/5), (mpf(1)/24, 1, 0, 1), (1, 3, 1, mpf(9)/10)]


def order3():
    random.seed(3)
    for _ in range(3):
        z = [mpf(random.randint(-9, 9)) / 7 for _ in range(4)]; D = z[3]*z[0] - z[2]*z[1]
        print('order 3 rel. error', mp.nstr(rel(orders(z)[0], [-4 * pi * D * a for a in vec(*z)]), 3))


def planes():
    global H
    H = mpf(1) / 10
    for a, b in ((mpf('.01'), mpf('.03')), (mpf('-.03'), mpf('.2'))):
        for z in ([a, a, b, b], [a, -2*a, b, -2*b], [a, a, b, -b]):
            print('data', [mp.nstr(v, 3) for v in z], '|M| =', mp.nstr(max(map(abs, M(z))), 3), flush=True)


if __name__ == '__main__':
    for a in sys.argv[1:]:
        if a in ('order3', 'planes'):
            globals()[a]()
        else:
            print('c,s,p,r', *[mp.nstr(mpf(v), 4) for v in CONE[int(a)]], '| abs. error order 4, order 4 after shift, rel. error order 5, potential test', *[mp.nstr(e, 3) for e in cone(*CONE[int(a)])], flush=True)
