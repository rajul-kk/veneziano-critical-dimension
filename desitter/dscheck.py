"""Checks for DESITTER.md: python -X utf8 dscheck.py"""
from fractions import Fraction as F
from math import comb, factorial, gamma
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from scipy.linalg import expm

H = lambda n: float(sum(F(1, r) for r in range(1, int(round(n)) + 1)))
poch = lambda x, n: float(np.prod([x + r for r in range(int(round(n)))])) if n > .5 else 1.


def kernel(E, J, Jp):
    """Published four-gluon kernel (arXiv:2612.27378) for two equal-helicity gluons, one-body terms removed."""
    s = E / 2
    al = [k - s for k in range(2, E - 1) if abs(k - s) <= min(J, Jp) and J <= s - 2 and Jp <= s and (J - s) % 1 == 0 == (Jp - s) % 1]
    lo, hi = min(J, Jp), max(J, Jp)
    M = np.zeros((len(al),) * 2)
    for i, a in enumerate(al):
        for j, c in enumerate(al):
            if i == j:
                M[i, i] = H(hi + abs(a)) + H(hi - abs(a))
            else:
                O, J0 = abs(a - c), max(abs(a), abs(c))
                w = lambda x: poch(x - J0 + 1, O) * poch(x + J0 - O + 1, O)
                M[i, j] = -np.sqrt(w(lo) / w(hi)) / O
    return M


def content(D, j, jp, E, J, Jp, short):
    """Multiplicity of energy E, spins (J,Jp) in a conformal module; short = has a conserved-current null vector."""
    def verma(D, j, jp):
        lev = E - D
        if lev < 0 or lev != int(lev): return 0
        return sum(1 for l in range(int(lev) % 2, int(lev) + 1, 2) if abs(j - l / 2) <= J <= j + l / 2 and (J + j + l / 2) % 1 == 0
                   and abs(jp - l / 2) <= Jp <= jp + l / 2 and (Jp + jp + l / 2) % 1 == 0)
    return verma(D, j, jp) - (verma(D + 1, j - .5, jp - .5) if short else 0)


def equal_helicity(Emax=11):
    n = 0
    for E in range(4, Emax + 1):
        for J in np.arange(0, E / 2 + .1, .5):
            for Jp in np.arange(0, E / 2 + .1, .5):
                M = kernel(E, J, Jp)
                want = [2 * H(r) for r in range(3) for _ in range(content(4, 0, r, E, J, Jp, False))]
                want += [2 * H(m + 2) for m in range(1, E) for _ in range(content(4 + m, m / 2, 2 + m / 2, E, J, Jp, True))]
                assert len(want) == len(M), (E, J, Jp, want, M)
                if len(M): assert np.allclose(np.linalg.eigvalsh(M), sorted(want)); n += 1
    print("equal helicity:", n, "blocks, eigenvalue 2H_r on D(4;0,r), 2H_{m+2} on D(4+m;m/2,2+m/2)")


def harmonic(K):
    """Gluon block of Beisert's harmonic action, opposite helicities, one a and one b flavour, 2+K a- and b-quanta."""
    def site(h, k): return (k + 2, k) if h > 0 else (k, k + 2)
    st = [(h, k) for h in (1, -1) for k in range(K + 1)]
    n = 2 * K + 8                          # oscillators on the two sites: a, b (2K+4) and c, d (4)
    M = np.zeros((len(st),) * 2)
    for q, (h, k) in enumerate(st):
        A1, B1 = site(h, k); A2, B2 = site(-h, K - k)
        for p, (g, l) in enumerate(st):
            a1, b1 = site(g, l)
            f12, f21 = (2, 2) if g != h else (0, 0)
            tot = 0
            for i in range(A1 + 1):
                for r in range(B1 + 1):
                    ii, rr = a1 - A1 + i, b1 - B1 + r
                    if 0 <= ii <= A2 and 0 <= rr <= B2:
                        x, y = i + r + f12, ii + rr + f21
                        ways = comb(A1, i) * comb(A2, ii) * comb(B1, r) * comb(B2, rr)
                        c = H(n // 2) if x == y == 0 else (-1) ** (1 + x * y) * gamma((x + y) / 2) * gamma(1 + (n - x - y) / 2) / gamma(1 + n / 2)
                        tot += ways * c
            M[p, q] = tot
    return M


def opposite_helicity(Kmax=7):
    for K in range(Kmax):
        want = []
        for n in range(K + 1):
            d, s = H(n) + H(n + 4), 6 / ((n + 1) * (n + 2) * (n + 3) * (n + 4))
            want += [d + s, d - s]
        got = np.sort(np.linalg.eigvals(harmonic(K)).real)
        assert np.allclose(got / got[-1], np.sort(want) / max(want)), (K, got, np.sort(want))
        ratio = got[-1] / max(want)
    print("opposite helicity: H_n + H_{n+4} -+ 6/((n+1)(n+2)(n+3)(n+4)); harmonic-action normalisation", ratio)


def oscillator():
    """phi^4 zero mode on S^3: S = W exp(-i pi Gamma) W^-1, and the 2->4 element at second order."""
    N = 40
    a = np.diag(np.sqrt(np.arange(1, N)), 1); ad = a.T; n = np.arange(N)
    X = lambda i, j: np.linalg.matrix_power(ad, i) @ np.linalg.matrix_power(a, j)
    V = sum(comb(4, i) * X(i, 4 - i) for i in range(5))
    G1 = 6 * X(2, 2)
    W1 = np.array([[0 if i == j or (i - j) % 2 else (-1.) ** ((i - j) // 2) * V[i, j] / (j - i) for j in n] for i in n])
    ph = np.diag(np.exp(1j * np.pi * n / 2))
    S = lambda g: ph @ expm(-1j * np.pi * (np.diag(n) + g * V)) @ ph
    g = 1e-4
    # first element: 0 at order g, -i pi [W1, G1] at order g^2
    got = (S(g) + S(-g))[4, 2] / (2 * g * g); want = (-1j * np.pi * (W1 @ G1 - G1 @ W1))[4, 2]
    print("phi^4 zero mode <4|S|2> / g^2:", np.round(got, 4), "predicted", np.round(want, 4), "| order g:", abs((S(g) - S(-g))[4, 2] / (2 * g)))
    assert abs(got - want) < 1e-2 * abs(want)


def five_gluons():
    """Homogeneous SU(2) Yang-Mills on S^3, A = x_i(t) e_i T_i: H = sum p^2/2 + (2x+g yz)^2/2."""
    a = sp.symbols('a1:4'); b = sp.symbols('b1:4')          # b = conjugate of a
    x = [(p + q) / 2 for p, q in zip(a, b)]
    V3 = sp.expand(6 * x[0] * x[1] * x[2])
    V4 = sp.expand(sum((x[i] * x[j]) ** 2 for i, j in ((0, 1), (1, 2), (0, 2))) / 2)
    dE = lambda m: 2 * (sum(m[3:]) - sum(m[:3]))
    terms = lambda P: sp.Poly(P, *a, *b).terms()
    mono = lambda m: sp.prod([v ** e for v, e in zip(a + b, m)])
    com = lambda P, Q: sp.expand(sum(sp.diff(P, a[i]) * sp.diff(Q, b[i]) - sp.diff(P, b[i]) * sp.diff(Q, a[i]) for i in range(3)))
    U1 = sum(-c * mono(m) / dE(m) for m, c in terms(V3))                 # [H0,U1] = -V3
    W1 = sum((-1) ** (dE(m) // 2) * -c * mono(m) / dE(m) for m, c in terms(V3))
    avg = lambda P: sum(c * mono(m) for m, c in terms(P) if dE(m) == 0)
    G2 = sp.expand(avg(V4) + avg(com(V3, U1)) / 2)
    S3 = com(W1, G2)
    part = {}
    for m, c in terms(S3): part[(sum(m[:3]), sum(m[3:]))] = part.get((sum(m[:3]), sum(m[3:])), 0) + c * mono(m)
    print("Gamma_2 =", sp.factor(G2)); print("[W1,Gamma_2]:", {k: sp.factor(v) for k, v in part.items()})
    H0 = 2 * sum(p * q for p, q in zip(a, b))
    pred = sp.lambdify(a + b, sp.expand(-sp.I * sp.pi * com(H0, S3)))
    z = np.array([.7 + .2j, .3 - .5j, -.4 + .6j])
    def rhs(t, y, g):
        X, P = y[:3], y[3:]; B = 2 * X + g * np.array([X[1] * X[2], X[0] * X[2], X[0] * X[1]])
        return np.r_[P, -np.array([2 * B[0] + g * (B[1] * X[2] + B[2] * X[1]), 2 * B[1] + g * (B[0] * X[2] + B[2] * X[0]), 2 * B[2] + g * (B[0] * X[1] + B[1] * X[0])])]
    def dH0(g):
        w = z * np.exp(1j * np.pi)                                  # a(t)=z e^{-2it} at t=-pi/2
        y0 = np.r_[w.real, 2 * w.imag]
        e = lambda y: (y[3:] ** 2).sum() / 2 + 2 * (y[:3] ** 2).sum()
        return e(solve_ivp(rhs, (-np.pi / 2, np.pi / 2), y0, args=(g,), rtol=1e-12, atol=1e-13).y[:, -1]) - e(y0)
    g = .02; got = (dH0(g) - dH0(-g)) / (2 * g ** 3)
    print("classical energy change / g^3:", got, "predicted from [W1,Gamma_2]:", pred(*z, *z.conj()))
    assert abs(got - pred(*z, *z.conj())) < 1e-3
    print("  order g part:", (dH0(g) - dH0(-g)) / 2 / g, " order g^2 part:", (dH0(g) + dH0(-g)) / 2 / g ** 2)


def k2_pairs():
    """All SU(2)-colour k=2 pair channels from Yang-Mills reduced to A = X_ia(t) e_i T_a, against Formula 5."""
    a = sp.symbols('a0:9'); b = sp.symbols('b0:9')
    X = sp.Matrix(3, 3, [(p + q) / 2 for p, q in zip(a, b)])
    P = lambda e: sp.Poly(sp.expand(e), *a, *b)
    dE = lambda m: 2 * (sum(m[9:]) - sum(m[:9]))
    V3 = P(6 * X.det()); V4 = P(sum(c ** 2 for c in X.adjugate()) / 2)
    U1 = sp.Poly({m: -c / dE(m) for m, c in V3.terms()}, *a, *b)
    com = sum((V3.diff(a[i]) * U1.diff(b[i]) - V3.diff(b[i]) * U1.diff(a[i]) for i in range(9)), P(0))
    G2 = {m: float(c) for m, c in (V4 + com * sp.Rational(1, 2)).terms() if dE(m) == 0}
    prs = [(p, q) for p in range(9) for q in range(p, 9)]
    M = np.zeros((45, 45)); fac = lambda p, q: 2 ** .5 if p == q else 1.
    for r, (p, q) in enumerate(prs):
        for c, (u, v) in enumerate(prs):
            m = [0] * 18; m[u] += 1; m[v] += 1; m[9 + p] += 1; m[9 + q] += 1
            M[r, c] = G2.get(tuple(m), 0) * fac(p, q) * fac(u, v)
    TT = (-2, -1, 1)
    want = sorted(-TT[I] * (2 * H(r) - 2) / 2 for r in range(3) for I in range(3) if (r + I) % 2 == 0 for _ in range((2 * r + 1) * (2 * I + 1)))
    assert np.allclose(np.linalg.eigvalsh(M), want)
    print("k=2 pairs, SU(2): spectrum with multiplicity", dict(zip(*np.unique(np.round(want, 6), return_counts=True))), "agrees")


equal_helicity(); opposite_helicity(); oscillator(); k2_pairs(); five_gluons()
