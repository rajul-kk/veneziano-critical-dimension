"""Contact term of two gluons on opposite edges (scalar, spinor, vector) and its match to alpha. Usage: python contact.py"""
import numpy as np
from mpmath import mp, mpf, nsum, pi, sin, inf
rng = np.random.default_rng(3)
D = 11
g = np.diag([-1.] + [1.] * (D - 1)).astype(complex)
dot = lambda x, y: x @ g @ y


def scalar(k1, e1, k2, e2, p, q, x=1.):
    """Poles with unit edge charges plus x e1.e2; q = p' incoming."""
    return dot(e1, p) * dot(e2, q) / dot(k1, p) + dot(e2, p) * dot(e1, q) / dot(k2, p) + x * dot(e1, e2)


def on_shell(M, t):
    """Generic complex massless k1, k2 of size t, X at mass M; index 10 carries the mass of the vector."""
    p = np.zeros(D, complex); p[1:9] = rng.normal(size=8); p[10] = M; p[0] = np.sqrt(np.sum(p[1:]**2))
    n = lambda: np.r_[0, rng.normal(size=9), 0].astype(complex)
    k1 = n(); k1[0] = np.sqrt(np.sum(k1[1:]**2)); k1 *= t
    u = n(); w = n(); u[0] = np.sqrt(np.sum(u[1:]**2))
    # k2 = t(u + y z), z null and orthogonal to u, y fixed by p'^2 = p^2
    w[0] = 0; w -= np.r_[0, u[1:]] * dot(w, u) / np.sum(u[1:]**2)
    w2 = n(); w2[0] = 0; w2 -= np.r_[0, u[1:]] * dot(w2, u) / np.sum(u[1:]**2)
    w /= np.sqrt(dot(w, w)); w2 -= w * dot(w2, w); w2 /= np.sqrt(dot(w2, w2))
    z = w + 1j * w2
    y = -(dot(k1, p) + t * dot(u, p) + t * dot(u, k1)) / (t * dot(z, p) + t * dot(z, k1))
    k2 = t * (u + y * z)
    return k1, k2, p, -p - k1 - k2


def pol(k, last=0.):
    e = np.r_[rng.normal(size=10), last].astype(complex)
    r = np.r_[1., rng.normal(size=9), 0.].astype(complex)
    return e - r * dot(e, k) / dot(r, k)


# gamma matrices, 32 x 32, first ten directions
s = [np.array(a, complex) for a in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])]
G = []
for i in range(5):
    for a in (0, 1):
        m = np.eye(1)
        for j in range(5):
            m = np.kron(m, s[2] if j < i else s[a] if j == i else np.eye(2))
        G.append(m)
G[0] = 1j * G[0]
sl = lambda x: sum(g[i, i] * x[i] * G[i] for i in range(10))


def spinor(k1, e1, k2, e2, p, q, M, kap):
    """Dirac amplitude with a different Pauli term on each edge, as matrix u'bar..u; returned over -2 u'bar u-type norm."""
    V = lambda k, e, c: sl(e) + c * (sl(k) @ sl(e) - sl(e) @ sl(k))
    one = np.eye(32)
    P = 1j * M * one
    prop = lambda r: (sl(r) + P) / (dot(r[:10] @ np.eye(10, D), r[:10] @ np.eye(10, D)) + M * M)
    A = V(k2, e2, kap[1]) @ prop(p + k1) @ V(k1, e1, kap[0]) + V(k1, e1, kap[0]) @ prop(p + k2) @ V(k2, e2, kap[1])
    return (-sl(q) + P) @ A @ (sl(p) + P)


def vector(k, e):
    """t8 F^4/(a c): ordered YM tree A(1,X,2,X'), massive X = momentum in direction 10."""
    F = [np.outer(a, b) - np.outer(b, a) for a, b in zip(k, e)]
    t = lambda *i: np.trace(np.linalg.multi_dot([F[j] @ g for j in i]))
    t8 = t(0, 1, 2, 3) + t(0, 2, 1, 3) + t(0, 1, 3, 2) - .25 * (t(0, 1) * t(2, 3) + t(0, 2) * t(1, 3) + t(0, 3) * t(1, 2))
    return t8 / (dot(k[0], k[2]) * dot(k[1], k[2]))


M = 1.3
k1, k2, p, q = on_shell(M, .7); e1, e2 = pol(k1), pol(k2)
print("shell", abs(dot(k2, k2)), abs(dot(q, q)), "b", dot(k1, k2))
for x in (1, 0, -1):
    print("scalar, contact", x, "variation e1->k1", abs(scalar(k1, k1, k2, e2, p, q, x)))
p10 = p.copy(); p10[10] = 0; q10 = q.copy(); q10[10] = 0
print("spinor variation, Pauli terms .3, -.8:", np.abs(spinor(k1, k1, k2, e2, p10, q10, M, (.3, -.8))).max(),
      "of", np.abs(spinor(k1, e1, k2, e2, p10, q10, M, (.3, -.8))).max())
eX = pol(p); eY = pol(q)
print("vector variation", abs(vector([k1, k2, p, q], [k1, e2, eX, eY])))

# collinear, forward: k1 = w q, k2 = -w q, p = (E,..) with e.p = 0
nq = np.zeros(D, complex); nq[0] = nq[1] = 1
p = np.zeros(D, complex); p[0] = np.sqrt(M * M + .25); p[1] = .5
ei, ej = np.eye(D)[3], np.eye(D)[4]
P = sl(p) + 1j * M * np.eye(32)
pv = np.zeros(D, complex); pv[10] = M; pv[0] = p[0]; pv[1] = .5
for w in (1e-1, 1e-3):
    row = []
    for a, b in ((ei, ei), (ei, ej)):
        A = spinor(w * nq, a, -w * nq, b, p, -p, M, (.3, -.8))
        c = np.trace(A) / np.trace(P @ P)
        row += [c, np.abs(A - c * P @ P).max()]
    t = np.eye(D)[5]
    row += [vector([w * nq, -w * nq, pv, -pv], [ei, b, t, t]) for b in (ei, ej)]
    print("w", w, "spinor ii, rest, ij, rest; vector ii, ij:", np.round(row, 9))
# normalisation of spinor and vector from the soft poles at generic momenta
for t in (1e-3, 1e-4):
    k1, k2, p, q = on_shell(M, t); e1, e2 = pol(k1), pol(k2); S = scalar(k1, e1, k2, e2, p, q)
    v = pol(p); v2 = pol(p)
    p10 = p.copy(); p10[10] = 0; q10 = q.copy(); q10[10] = 0
    A = spinor(k1, e1, k2, e2, p10, q10, M, (0, 0)); PP = P * 0 + (sl(p10) + 1j * M * np.eye(32))
    print("soft t", t, "spinor/scalar", np.trace(A) / np.trace(PP @ PP) / S,
          "vector/scalar", vector([k1, k2, p, q], [e1, e2, v, v2 - q * 0]) / (S * dot(v, v2)))
# sum over levels with p(m) = m, zero mode sign included: must equal minus the contact term, i.e. -pi a/sin(pi a) -> -1
mp.dps = 20
a = mpf('0.01')
for a in (mpf('0.3'), mpf('0.01')):
    val = -1 + nsum(lambda m: (-1)**int(m) * 2 * a * a / (m * m - a * a), [1, inf])   # Abel: 2 sum (-1)^m = -1
    print("a", a, "level sum", val, "-pi a/sin", -pi * a / sin(pi * a))
