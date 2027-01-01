"""Checks for TWOLEGS.md: gluon emission from arbitrary open-string states. Usage: python -X utf8 twolegs.py"""
import numpy as np
from mpmath import mp, mpf, gamma, pi, sin, cos, nstr

mp.dps = 40
rng = np.random.default_rng(11)


def exchange():
    """Swapping two gluons near k1.k2 = 0, on F(x, y) times generic field-theory numerators."""
    ns, nu = mpf('1.7'), mpf('-.6')                            # numerators; Jacobi fixes the third
    nt = ns - nu
    F = lambda x, y: gamma(1 + x) * gamma(1 + y) / gamma(1 + x + y)
    A12 = lambda a, b: F(a, b) * (ns / a + nt / b)             # order X 1 2 X', a = 2k1.pX, b = 2k1.k2
    A21 = lambda a, b: F(-a - b, b) * (-nu / (a + b) - nt / b)
    h = mpf(10) ** -15
    for m in (-1, -2, -3):
        a, b = m + mpf('.37'), mpf('.21')
        rel = sin(pi * a) * A12(a, b) + sin(pi * (a + b)) * A21(a, b)
        b = mpf(10) ** -9
        r12 = h * A12(m + h, b)
        edge = -(cos(pi * (m + h)) * A12(m + h, b) + cos(pi * (m + h + b)) * A21(m + h, b)) * h
        r21 = -h * A21(m - b - h, b)                             # residue of A21 in a at a + b = m, and of the gluon pole
        rt = b * A21(m + mpf('.3'), b)
        print('   level', -m, 'R12 - R21, gluon-pole residue:', nstr(r12 + r21, 8), nstr(-rt, 8))
        print('   level', -m, 'exchange relation', nstr(rel, 3), ' residue against -sin(pi b)/pi A21:',
              nstr(r12, 10), nstr(-sin(pi * b) / pi * A21(mpf(m), b), 10), ' other edge / this edge', nstr(edge / r12, 6))


def span():
    """Rank of (e u) x (e' u') with u, u' null and orthogonal, in the space of all pairs of 8 x 8 labels; e, e' are free, so the rank is 64 times that of u x u'."""
    rows = []
    for _ in range(200):
        q, _r = np.linalg.qr(rng.normal(size=(8, 8)))
        u, w = q[0] + 1j * q[1], q[2] + 1j * q[3]
        rows.append(np.kron(u, w))
    s = np.linalg.svd(np.array(rows), compute_uv=False)
    return 64 * int((s > 1e-9 * s[0]).sum()), 64 ** 2


def bracket():
    """Largest error of the bracket read off the gluon pole, on the eight fermions of the gluon tower (one-fermion matrices; the case m + n = 0 uses its limit)."""
    one = np.eye(8)

    def R(m, T, r):                                            # action on psi_r, giving psi_{r+m}
        return -m * (T - T.T) - np.trace(T) * (r + m / 2) * one
    worst = {'orthogonal': 0, 'contact term left out': 0, 'contact term added': 0, 'm + n = 0': 0}
    for _ in range(300):
        m, n = rng.choice([-4, -3, -2, -1, 1, 2, 3, 5], size=2)
        M, r = m + n, rng.integers(-5, 5) + .5
        e, f, u, w = rng.normal(size=(4, 8))
        if M == 0:
            lhs = R(m, np.outer(e, u), r + n) @ R(n, np.outer(f, w), r) - R(n, np.outer(f, w), r + m) @ R(m, np.outer(e, u), r)
            J = lambda a, b: np.outer(b, a) - np.outer(a, b)
            rhs = (m * n * ((e @ w) * J(f, u) - (f @ u) * J(e, w) + (e @ f) * J(u, w) + (u @ w) * J(e, f))
                   + m * m * (f @ w) * J(e, u) - n * n * (e @ u) * J(f, w) - (m - n) * (e @ u) * (f @ w) * r * one)
            worst['m + n = 0'] = max(worst['m + n = 0'], np.abs(lhs - rhs).max())
            continue
        for null in (True, False):
            if null:
                w = w - u * (u @ w) / (u @ u)
            else:
                w = w + u
            lhs = R(m, np.outer(e, u), r + n) @ R(n, np.outer(f, w), r) - R(n, np.outer(f, w), r + m) @ R(m, np.outer(e, u), r)
            rhs = (m * n / M * ((e @ w) * R(M, np.outer(f, u), r) - (f @ u) * R(M, np.outer(e, w), r))
                   + (e @ f) * m * n / M ** 2 * (n * R(M, np.outer(u, w), r) - m * R(M, np.outer(w, u), r))
                   + m * m / M * (f @ w) * R(M, np.outer(e, u), r) - n * n / M * (e @ u) * R(M, np.outer(f, w), r))
            contact = (u @ w) * m * n / M * (R(M, (np.outer(e, f) - np.outer(f, e)) / 2, r) + (m - n) / M * (e @ f) * R(M, one / 8, r))
            if null:
                worst['orthogonal'] = max(worst['orthogonal'], np.abs(lhs - rhs).max())
            else:
                worst['contact term left out'] = max(worst['contact term left out'], np.abs(lhs - rhs).max())
                worst['contact term added'] = max(worst['contact term added'], np.abs(lhs - rhs - contact).max())
    return worst


def merged(m, n, T, U):
    """Label of R_{m+n} in [R_m(T), R_n(U)] from the Yang-Mills vertex and the momentum of the merged gluon, term of order v w."""
    M, out = m + n, np.zeros((8, 8))

    def label(e, v, f, w):                                     # polarisation minus a multiple of the momentum, times velocity
        V = (m * v + n * w) / M
        x = n * (e @ (w - v)) * f + m * (f @ (w - v)) * e + (e @ f) * (m * v - n * w) / 2
        return np.outer(x - (e @ f) * (m - n) / 2 * V, V)
    I, zero = np.eye(8), np.zeros(8)
    for i in range(8):
        for j in range(8):
            e, v, f, w = I[i], T[i], I[j], U[j]
            out += label(e, v, f, w) - label(e, v, f, zero) - label(e, zero, f, w)
    return out


def symmetric_part():
    """Largest error of the symmetric traceless coefficients used to prove w = 0: [J, S] and [S, S]."""
    worst = [0, 0]
    for _ in range(100):
        m, n = rng.choice([-5, -3, -2, 1, 4, 7], size=2)
        M = m + n
        if M == 0:
            continue
        X, Y, Z = rng.normal(size=(3, 8, 8))
        a, s, t = X - X.T, Y + Y.T, Z + Z.T
        s, t = (k - np.trace(k) / 8 * np.eye(8) for k in (s, t))
        sym = lambda k: (k + k.T) / 2 - np.trace(k) / 8 * np.eye(8)
        worst[0] = max(worst[0], np.abs(sym(merged(m, n, a, s)) + m * n * (m + 3 * n) / (2 * M * M) * sym(a @ s - s @ a)).max())
        worst[1] = max(worst[1], np.abs(sym(merged(m, n, s, t)) + m * n * (m - n) / (M * M) * sym(s @ t)).max())
    return worst


def gammas():
    """Dirac matrices in ten dimensions, metric (+, -, ..., -)."""
    s0, s1, s2, s3 = np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])
    out = []
    for n in range(5):
        for s in (s1, s2):
            g = np.eye(1)
            for k in range(5):
                g = np.kron(g, s3 if k < n else s if k == n else s0)
            out.append(g)
    return np.array([out[0]] + [1j * g for g in out[1:]])


GAM, ETA = gammas(), np.diag([1.0] + [-1.0] * 9)


def slash(v):
    return np.tensordot(ETA @ v, GAM, axes=1)


def gram(delta, count):
    """The two pole terms of the norms of the level-1 states reached by a gluon hitting a spinor sector of lowest mass^2 delta (alpha' = 1)."""
    m, M = np.sqrt(delta), np.sqrt(delta + 1)
    w = 1 / (2 * M)
    states = []
    for _ in range(count):
        n, e = rng.normal(size=(2, 9))
        n /= np.linalg.norm(n)
        e -= n * (n @ e)
        k, p = np.r_[w, w * n], np.r_[M - w, -w * n]
        u = (slash(p) + m * np.eye(32)) @ (rng.normal(size=32) + 1j * rng.normal(size=32))
        states.append((k, np.r_[0, e], u, slash(np.r_[0, e]) @ u))
    k, e, u, eu = (np.array(x) for x in zip(*states))
    dot = lambda a, b: a @ ETA @ b.T
    bar = u.conj() @ GAM[0]
    ebar = eu.conj() @ GAM[0]
    P = M * GAM[0] + m * np.eye(32)
    S = ebar @ P @ eu.T                                        # <out| e2 (P+m) e1 |in> / (s - m^2)
    t = -2 * dot(k, k)                                         # out = row, in = column
    currents = np.array([bar @ g @ u.T for g in GAM])
    low = np.einsum('m,mab->mab', np.diag(ETA), currents)
    Kin, Kout = np.einsum('bm,mab->ab', k, low), np.einsum('am,mab->ab', k, low)
    Ein, Eout = np.einsum('bm,mab->ab', e, low), np.einsum('am,mab->ab', e, low)
    V = dot(e, e) * (Kin + Kout) - 2 * dot(k, e) * Eout - 2 * dot(e, k) * Ein
    return t * S, V


def gauge_constant():
    """Relative weight of the gluon pole, fixed by gauge invariance of the in-going gluon."""
    m = 0.6
    M = np.sqrt(m * m + 1)
    w = 1 / (2 * M)
    n1, n2, e2 = rng.normal(size=(3, 9))
    n1, n2 = n1 / np.linalg.norm(n1), n2 / np.linalg.norm(n2)
    e2 = np.r_[0, e2 - n2 * (n2 @ e2)]
    k1, k2 = np.r_[w, w * n1], np.r_[w, w * n2]
    u = (slash(np.r_[M - w, -w * n1]) + m * np.eye(32)) @ rng.normal(size=32)
    v = (slash(np.r_[M - w, -w * n2]) + m * np.eye(32)) @ rng.normal(size=32)
    vb = v.conj() @ GAM[0]
    d = lambda a, b: a @ ETA @ b
    S = vb @ slash(e2) @ (M * GAM[0] + m * np.eye(32)) @ slash(k1) @ u
    V = d(k1, e2) * (k1 + k2) - 2 * d(k2, k1) * e2 - 2 * d(e2, k1) * k1
    return (-S * (-2 * d(k1, k2)) / (vb @ slash(V) @ u)).real


def norms(delta, c, count=420):
    tS, V = gram(delta, count)
    G = tS + c * V
    w = np.linalg.eigvalsh((G + G.conj().T) / 2)
    w = w * np.sign(w[np.abs(w).argmax()])
    big = w.max()
    return (w > 1e-9 * big).sum(), (w < -1e-9 * big).sum(), w.min() / big, np.abs(G - G.conj().T).max() / big


def main():
    print('1. exchange of two gluons')
    exchange()
    print('2. label pairs reached by orthogonal null momenta: %d of %d' % span())
    for name, err in bracket().items():
        print('   bracket on the gluon tower,', name + ': largest error %.1e' % err)
    print('   symmetric parts of [J, S] and [S, S]: largest errors %.0e, %.0e' % tuple(symmetric_part()))
    c = gauge_constant()
    print('3. spinor sector with lowest mass^2 = delta: gluon-pole weight', round(c, 10))
    for delta in (0, .05, .3, .55, .5625, .58, .9, 1.5):
        p, q, low, herm = norms(delta, c)
        print('   level 1, delta', delta, 'positive', p, 'negative', q, 'lowest %.1e' % low, 'hermitian to %.0e' % herm)
    vir = lambda h, n: 4 * n * h * 4 * n * n * h * (2 * h + n) - (6 * n * n * h) ** 2   # L_{-2n}|h>, L_{-n}^2|h> at c = 0
    print('4. Virasoro c = 0: determinant negative at n = 2h + 1 for h = .01, .02, ..., 20:',
          all(vir(h / 100, int(2 * h / 100) + 1) < 0 for h in range(1, 2001)))


if __name__ == '__main__':
    main()
