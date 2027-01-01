"""Independent checks for the review of Theorem II. Usage: python -B -X utf8 check.py"""
import numpy as np
from mpmath import beta, cos, mpf, nstr, pi, quad, sin

rng = np.random.default_rng(80)
rank = lambda rows: np.linalg.matrix_rank(np.array(rows), tol=1e-8)


def labels(n):
    """Rank and full dimension: v x w for null orthogonal pairs, {S,S}, [S,S], [A,S] for n x n labels."""
    pairs, eye, S, A = [], np.eye(n), [], []
    for _ in range(4 * n * n):
        q = np.linalg.qr(rng.normal(size=(n, n)))[0] * rng.choice([-1, 1], size=n)[:, None]
        v = q[0] + 1j * q[1]
        pairs.append(np.kron(v, q[2] + 1j * q[3] if n > 3 else v))
    for _ in range(3 * n):
        x = rng.normal(size=(n, n))
        S.append((x + x.T) / 2 - np.trace(x) / n * eye)
        A.append(x - x.T)
    span = lambda P, Q, s: rank([(p @ q + s * q @ p).ravel() for p in P for q in Q])
    return (rank(pairs), n * n, span(S, S, 1), n * (n + 1) // 2, span(S, S, -1), n * (n - 1) // 2,
            span(A, S, -1), n * (n + 1) // 2 - 1)


def legs():
    """Two equal scalars between legs X, X': ordinary leg, and leg twisted by half-integer modes (bosonic correlators)."""
    a, b = mpf('.37'), mpf('.21')
    f12 = lambda s, t: beta(s, t)                    # int_0^1 z^(s-1) (1-z)^(t-1)
    f21 = lambda s, t: beta(1 - s - t, t)            # int_1^oo z^(s-1) (z-1)^(t-1)
    for name, shifts in (('ordinary leg', (1, 1)), ('Dirichlet-Neumann leg', (1.5, .5))):
        x, y = (sum(f(a + s, b - 1) for s in shifts) / 2 for f in (f12, f21))
        print('  %-22s sin relation %s   cos relation %s' % (
            name, nstr(sin(pi * a) * x + sin(pi * (a + b)) * y, 3), nstr(cos(pi * a) * x + cos(pi * (a + b)) * y, 3)))


def normalisation():
    """Residues at a = 0 and a = 1 of z^(a-1) [2 P^2 + z/(1-z)^2] (alpha' = 1), taken by contour, against the mass shift P^2."""
    for P in (.3, 1.1):
        coeff = lambda m: quad(lambda t: (2 * P * P + z(t) / (1 - z(t)) ** 2) * z(t) ** -m, [0, 1]).real
        z = lambda t: mpf('.4') * (cos(2 * pi * t) + 1j * sin(2 * pi * t))
        print("  sqrt(alpha')P = %.1f: A_0^2/[A_1, A_-1] = %s, alpha' M^2 - (N + h - 1/2) = %.2f" % (P, nstr(coeff(0) / coeff(1), 6), P * P))


def gammas8():
    """Chiral 8 x 8 blocks g_i with g_i g_j^T + g_j g_i^T = 2 delta."""
    e, s1, s3 = np.array([[0, 1], [-1, 0]]), np.array([[0, 1], [1, 0]]), np.diag([1, -1])
    i, k = np.eye(2), lambda a, b, c: np.kron(np.kron(a, b), c)
    return [k(i, i, i), k(e, e, e), k(i, s1, e), k(i, s3, e), k(s1, e, i), k(s3, e, i), k(e, i, s1), k(e, i, s3)]


def zero_modes(n):
    """Number of solutions L_u = eta_u.F_0 (F a free weight-1/2 field) of [L_u, R_m(e x w)] = [L_w, R_m(e x u)]: F spinor, F vector."""
    g, I = gammas8(), np.eye(8)
    out = []
    for sign in (1, -1):
        for kind in ('spinor', 'vector'):
            rows = []
            for u in range(n):
                for w in range(u + 1, n):
                    for e in range(8):
                        def act(w):                  # [R_1(e x w), F_0] on the components of F
                            if kind == 'spinor':
                                return -(g[e] @ g[w].T if sign > 0 else g[w] @ g[e].T) / 2
                            T = np.outer(I[e], I[w])
                            return -sign * (T - T.T) - np.trace(T) / 2 * I
                        row = np.zeros((8, 8 * n))
                        row[:, 8 * u:8 * u + 8], row[:, 8 * w:8 * w + 8] = act(w), -act(u)
                        rows.append(row)
            out.append(8 * n - np.linalg.matrix_rank(np.vstack(rows)))
    return [int(x) for x in out]


def twisted_weight():
    """[R_n(p x q), R_l(a x q)] with p, q = (1, +-i), as c R_{n+l}(a x q)/(n+l) on one fermion; claimed c = 2 l (n - l)."""
    def R(m, T, r):
        return -m * (T - T.T) - np.trace(T) * (r + m / 2) * np.eye(8)
    p, q, a = np.zeros(8, complex), np.zeros(8, complex), np.eye(8)[5]
    p[:2], q[:2] = (1, 1j), (1, -1j)
    worst = 0
    for n, l, r in ((1, 2, .5), (3, -1, 1.5), (-2, 5, -.5), (4, 3, 2.5)):
        P, Q = np.outer(p, q), np.outer(a, q)
        lhs = R(n, P, r + l) @ R(l, Q, r) - R(l, Q, r + n) @ R(n, P, r)
        worst = max(worst, np.abs(lhs - 2 * l * (n - l) / (n + l) * R(n + l, Q, r)).max())
    return worst


if __name__ == '__main__':
    g = gammas8()
    assert all(np.allclose(g[i] @ g[j].T + g[j] @ g[i].T, 2 * (i == j) * np.eye(8)) for i in range(8) for j in range(8))
    print('labels: null pairs/all, {S,S}/symmetric, [S,S]/antisymmetric, [A,S]/symmetric traceless')
    for n in range(2, 8):
        print('  n = %d: %d/%d, %d/%d, %d/%d, %d/%d' % ((n,) + labels(n)))
    print('exchange of two scalars next to a leg')
    legs()
    print('normalisation of the zero mode')
    normalisation()
    print('internal spin, solutions linear in a zero mode: spinor, vector field (either sign of J)')
    for n in range(2, 8):
        print('  n = %d:' % n, zero_modes(n))
    print('twisted Virasoro acting on X: largest error %.0e' % twisted_weight())
