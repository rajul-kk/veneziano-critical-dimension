"""Checks of the six-point Regge construction (Theorem 13): python regge6.py algebra|limit"""
import sys
import numpy as np


@np.errstate(divide="ignore")
def algebra():
    """Degree of e_m in the chords crossing 14 (needs <= m), and the uniform decay inequality for n = 6, 7, 8."""
    import sympy as sp
    from sixbound import check
    a, e = sp.symbols('a e')
    assert sp.expand(a*(1-e) + a*e + (1-a)*(1-e) + (1-a)*e - 1) == 0
    T = sp.symbols('T')
    for m in (1, 2):
        pts = [(s, check(m, 0, sp.Rational(1, 3), 5, s, ('25', '26', '35', '36'))) for s in range(1, m+4)]
        d = sp.degree(sp.interpolate(pts, T), T)
        assert d <= m
        print(f'level {m}: degree {d} in the chords crossing 14, allowed {m}')
    rng = np.random.default_rng(1)
    for n in (6, 7, 8):
        worst = np.inf
        for _ in range(3000):
            t = np.concatenate(([0], np.cumsum(rng.exponential(size=n-2)**rng.choice([1, 4]))))     # points on a line, last at infinity
            def U(i, j):        # standard dihedral variable of chord (i, j), cyclic labels 0..n-1
                g = lambda p, q: 1.0 if n-1 in (p % n, q % n) else abs(t[p % n] - t[q % n])
                return g(i-1, j)*g(i, j-1)/(g(i, j)*g(i-1, j-1))
            b, k = rng.uniform(0, .999), int(rng.integers(2, n-1))
            f = lambda u: u/(1 - b*(1 - u))
            cross = [(i, j) for i in range(1, k) for j in range(k+1, n)]
            x = f(U(0, k))
            assert abs(np.prod([U(i, j) for i, j in cross]) + U(0, k) - 1) < 1e-9
            if x < 1e-6:            # rounding would dominate the ratio
                continue
            lhs = -sum(np.log(f(U(i, j))) for i, j in cross)
            worst = min(worst, lhs/((1-b)**2*x))
        assert worst >= 1 - 1e-8
        print(f'n = {n}: min of -log(prod u_crossing)/(eps^2 u_chord) = {worst:.4f} >= 1 (3000 random points)')


def nodes(h, top):
    """tanh-sinh nodes on (0,1): t, 1-t and weights for dt/(t(1-t))."""
    x = np.arange(-top, top + h/2, h)
    s = np.pi*np.sinh(x)
    return 1/(1+np.exp(-s)), 1/(1+np.exp(s)), h*np.pi*np.cosh(x)


def limit(b=0.3):
    """A_{6,w} with the chords crossing 14 equal to L*eta, against the Regge formula at fixed w."""
    ep = 1 - b
    Y13, Y14, Y15, Y24, Y46 = 1.3, 0.6, 1.5, 1.4, 1.2
    eta = {'25': 1.0, '26': 0.6, '35': 0.8, '36': 1.3}
    (y, y1, wy), (x, x1, wx) = nodes(.1, 2.9), nodes(.07, 3.5)
    Y, X, Z = np.meshgrid(y, x, y, indexing='ij')
    Yb, Xb, Zb = np.meshgrid(y1, x1, y1, indexing='ij')
    up = lambda q, q1: (ep*q/(q1 + ep*q), q1/(q1 + ep*q))        # U and 1-U from u and 1-u
    (a, a1), (c, c1), (e, e1) = up(Y, Yb), up(X, Xb), up(Z, Zb)
    ac, ce, ace = a1 + a*c1, e1 + e*c1, a1 + a*(c1 + c*e1)        # 1-ac, 1-ce, 1-ace
    pair = {'24': (a1/ac, a*c1/ac), '46': (e1/ce, e*c1/ce), '25': (ac/ace, a*c*e1/ace), '26': (ace, a*c*e),
            '36': (ce/ace, c*e*a1/ace), '35': (c1*ace/(ac*ce), c*a1*e1/(ac*ce))}
    lu = {k: np.log(U) - np.log(U + ep*V) for k, (U, V) in pair.items()}   # 1-b(1-U) = U + eps (1-U)
    base = np.exp(Y13*np.log(Y) + Y14*np.log(X) + Y15*np.log(Z) + Y24*lu['24'] + Y46*lu['46'])
    cross = sum(eta[k]*lu[k] for k in eta)
    A, E = a[:, 0, :], e[:, 0, :]
    slope = ep**2*(A*(1-E)*eta['25'] + A*E*eta['26'] + (1-A)*(1-E)*eta['35'] + (1-A)*E*eta['36'])
    w = 1 - ep**2
    f4 = lambda q, q1: q1/(q1 + ep**2*q)                          # (1-y)/(1-w y)
    L2 = y**Y13*f4(y, y1)**Y24*wy
    R2 = y**Y15*f4(y, y1)**Y46*wy
    from math import gamma
    pred = gamma(Y14)*(L2 @ slope**(-Y14) @ R2)
    for L in (1e1, 1e2, 1e3, 1e4):
        val = np.einsum('ijk,i,j,k', base*np.exp(L*cross), wy, wx, wy)
        print(f'w = {w:.2f}, L = {L:.0e}: A6 = {val:.7g}, Regge = {pred*L**-Y14:.7g}, ratio = {val/(pred*L**-Y14):.5f}')


if __name__ == '__main__':
    {'algebra': algebra, 'limit': limit}[sys.argv[1]]()
