"""Fixed-s sum rules of A(AAphiphi) carry no positivity bound (Theorem 17), checks: python sumrule.py"""
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
from scipy.special import gamma, jv
from strict import diff, harmonics, residue, waves


def geg(js, lam, x):
    """Gegenbauer C_j^lam(x)/C_j^lam(1) for the sorted spins js (rows); zero for j < 0."""
    want, out, a, b = set(js), {}, 0*x, 0*x + 1
    for j in range(max(js) + 1):
        if j in want:
            out[j] = b
        a, b = b, ((2*j + 2*lam)*x*b - j*a)/(j + 2*lam)
    return np.array([out.get(j, 0*x) for j in js])


def table(m, js, D, s):
    """b(s) of the natural and of the unnatural states of spins js at level m, normalised to 1 at s = -1."""
    P2, lam = 1 - m, (D - 3)/2
    y = (s + 1)/(2*(.5 - P2/4 - 1/(4*P2)))                          # 1 - cos
    j = np.array(js, float)[:, None]
    c1 = 1/(2*lam + 1)
    C = geg(js, lam, 1 - y)
    C1 = c1*geg([v - 1 for v in js], lam + 1, 1 - y)
    C2 = c1*(j - 1)*(j + 2*lam + 1)/(2*lam + 3)*geg([v - 2 for v in js], lam + 2, 1 - y)
    x = 1 - y
    return (C1 - y*C2)/c1, (C - x*C1 + y*(2*lam*C1 + x*C2))/(1 - c1)


def exact():
    """table against the exact partial waves of the string residue, and the string's sum rules at s = 1/2."""
    s = np.array([-.7, .2, .9])
    for m, D in ((6, 10), (9, 5), (7, 26)):
        d, b = D - 1, [-4*v for v in residue((1, 0, 2), m)]
        n, o = waves([2*v for v in residue((0, 1, 1), m)], b, m, D)
        H, (N, U) = harmonics(m, d, F(1)), table(m, range(1, m + 1), D, s)
        got = sum(float(n[j]*sum(diff(H[j])))*N[j-1] for j in n)
        got = got + sum(float(o[i]*(i*(i + d - 2)*sum(H[i]) - sum(diff(H[i]))))*U[i-1] for i in o)
        print(f'level {m}, D = {D}: error of the wave sum {np.abs(got - [sum(float(c)*v**k for k, c in enumerate(b)) for v in s]).max():.0e}')
    b, zero, one = 4.0, 4.0, 4.0
    for m in range(2, 10**6):
        b *= (m - 2.5)/m
        zero, one = zero + b, one + m*b
    print(f'string at s = 1/2: sum b_m = {zero:.6f} (4/(s+1) = {4/1.5:.6f}), sum m b_m = {one:.4f} (0)')


def flat():
    """m -> infinity at fixed beta: (1 + kappa z d/dz) Lam(z), kappa = 1/2 natural, 1/(2(n-1)) unnatural, n = D - 2."""
    s, m = np.linspace(-.99, 1, 9), 10**6
    q = np.sqrt(s + 1)
    for D in (4, 5, 10, 26):
        n = D - 2
        lam = lambda nu, z: gamma(nu/2)*(2/z)**(nu/2 - 1)*jv(nu/2 - 1, z)
        js = [500, 3000, 9000]
        err = 0
        for j, N, U in zip(js, *table(m, js, D, s)):
            z = 2*q/m**.5*(j + (D - 3)/2)
            L, zL = lam(n + 2, z), -z*z/(n + 2)*lam(n + 4, z)
            err = max(err, np.abs(N - L - zL/2).max(), np.abs(U - L - zL/(2*(n - 1))).max())
        print(f'D = {D}: flat-limit error at m = 10^6: {err:.0e}')


def search(D, K0, K1):
    """Best min over the states of a test function for the rules k = 0, 1 (coefficients in [-1, 1]); > 0 would give a bound."""
    z, w = np.polynomial.legendre.leggauss(160)
    q = (z + 1)/2
    P = np.array([np.polynomial.legendre.Legendre.basis(k)(z) for k in range(max(K0, K1, 1))])*w*q**3*(1 - q)**2
    out = []
    for m in [*range(2, 31), 60, 200, 1000, 10000]:                 # s + 1 = 2 q^2 for k = 0, s = q^2 for k = 1
        js = list(range(1, m + 1)) if m <= 30 else sorted({int(v) for v in m**.5*np.linspace(.1, 60, 400) if 1 <= v <= m})
        A = [np.concatenate([x @ P[:K0].T, m*(y @ P[:K1].T)], 1) for x, y in zip(table(m, js, D, 2*q*q - 1), table(m, js, D, q*q))]
        out += [A[0], A[1][:-1] if js[-1] == m else A[1]]
    A = np.concatenate(out)
    A /= np.abs(A).max(1)[:, None]
    N = K0 + K1
    res = linprog([0]*N + [-1], A_ub=np.hstack([-A, np.ones((len(A), 1))]), b_ub=np.zeros(len(A)), bounds=[(-1, 1)]*N + [(None, 1)], method='highs')
    print(f'D = {D}, test functions {K0}+{K1}, {len(A)} states: best minimum {res.x[-1]:.1e}, largest coefficient {np.abs(res.x[:-1]).max():.1e}')


if __name__ == '__main__':
    exact()
    flat()
    for D in (5, 10, 26):
        search(D, 6, 0)
        search(D, 8, 6)
