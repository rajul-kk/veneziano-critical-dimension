"""Checks for GRAVITY.md, squashed-sphere vacuum universes with Lambda>0: python -X utf8 gravity_check.py"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def ricci(l, n):
    """Ricci eigenvalues of sum A_i^2 eta_i^2 + B^2 g_base on S^(4n+3); round unit sphere at A=B=1."""
    A, B = np.exp(2 * l[:3]), np.exp(2 * l[3]); p = A.prod()
    r = [2 * (A[i] ** 2 - (A[(i + 1) % 3] - A[(i + 2) % 3]) ** 2) / p + 4 * n * A[i] / B ** 2 for i in range(3)]
    return np.array(r + [4 * (n + 2) / B - 2 * A.sum() / B ** 2])


def cross(n, b, q):
    """Throat shape b and shear q -> (boundary shape, electric part) at future and past infinity."""
    m = 4 * n + 3; w = np.array([1, 1, 1, 4 * n]); tf = lambda x: x - (w * x).sum() / m
    b, q = tf(b), tf(q)
    rhs = lambda t, y: np.r_[y[4:], -y[4:] * (w * y[4:]).sum() + m - ricci(y[:4], n)]
    size = brentq(lambda s: (w * ricci(s + b, n)).sum() - (w * q * q).sum() - m * (m - 1), -.3, .3, xtol=1e-15)
    out = []
    for s in (1, -1):
        S = solve_ivp(rhs, (0, 14 * s), np.r_[size + b, q], rtol=1e-13, atol=1e-15, method='DOP853', dense_output=True)
        T = np.arange(2.5, 5, .5); E = []
        for t in T:                       # Weyl electric part (D=4) times volume, extrapolated in e^-t
            y = S.sol(s * t); H = y[4:]
            E.append(tf(ricci(y[:4], n) + H * (w * H).sum() - H * H) * np.exp((w * y[:4]).sum()))
        out += [tf(S.y[:4, -1]), np.linalg.solve(np.vander(np.exp(-T), 5, increasing=True), np.array(E))[0]]
    return out


b, q = np.array([1, .3, -1.3, .2]), np.array([-.4, 1.1, -.7, .5])
for n in (0, 1, 2):
    r = []
    for e in (.04, .02, .01):
        hp, Ep, hm, Em = cross(n, e * b, e * q); r.append((hp - hm) / e ** 3)
        if n == 0: print("D=4 eps", e, "(E+ + E-)/eps^3", np.round((Ep + Em)[:3] / e ** 3, 1), " E+/eps", np.round(Ep[:3] / e, 2))
    k = 4 if n else 3                       # the base direction exists only for n > 0
    print("D =", 4 * n + 4, "(h+ - h-)/eps^3:", *np.round(np.array(r)[:, :k], 3))
    assert np.allclose(r[1], r[2], rtol=.08, atol=.05) and abs(r[2]).max() > .1
hp, _, hm, _ = cross(0, np.array([.2, .2, -.4, 0]), np.array([-.1, -.1, .2, 0]))
hp, hm = hp[:3], hm[:3]
print("two equal axes, D=4, h+ - h-:", abs(hp - hm).max()); assert abs(hp - hm).max() < 1e-9


def time_integral(Ls, signs):
    """Finite part of the cubic time integral over cos^-2 t u1 u2 u3 on (-pi/2, pi/2), D=4."""
    x, w = np.polynomial.legendre.leggauss(200); t = x * np.pi / 2
    def u(L, s, t): return L * np.exp(1j * s * (L + 2) * t) + (L + 2) * np.exp(1j * s * L * t)
    F = lambda t: np.prod([u(L, s, t) for L, s in zip(Ls, signs)], axis=0)
    return (w * (F(t) - F(np.pi / 2)) / np.cos(t) ** 2).sum() * np.pi / 2     # finite part of int sec^2 is 0


n = 0
for L1 in range(2, 9):
    for L2 in range(L1, 9):
        for L3 in range(2, L1 + L2 - 1):
            if (L1 + L2 + L3) % 2 == 0:
                scale = (L1 + 1) * (L2 + 1) * (L3 + 1)
                assert abs(time_integral((L1, L2, L3), (1, 1, -1))) < 1e-7 * scale and abs(time_integral((L1, L2, L3), (1, 1, 1))) < 1e-7 * scale; n += 2
edge = time_integral((2, 2, 4), (1, 1, -1)); assert abs(edge) > 1
print("cubic time integral vanishes in", n, "allowed cases; at the excluded edge L3 = L1+L2 it is", np.round(edge, 4))


def dust(e):
    """Round universe of size a with dust e/a^3: conformal time between the two infinities minus pi."""
    a0 = brentq(lambda a: a * a + e / a - 1, .5, 1.5)
    x, w = np.polynomial.legendre.leggauss(400); u = (x + 1) / 2          # a = a0/(1-u^2)
    a = a0 / (1 - u * u); da = 2 * a0 * u / (1 - u * u) ** 2
    return (w * da / (a * np.sqrt(a * a - 1 + e / a))).sum() - np.pi


print("control, dust e/a^3: conformal time minus pi, over e:", dust(1e-3) / 1e-3); assert abs(dust(1e-3) / 1e-3) > .1
