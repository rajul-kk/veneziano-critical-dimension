"""Checks for TENDIM.md. Usage: python -X utf8 tendim.py"""
import numpy as np
from mpmath import mp, mpf, mpc, jtheta, exp, pi, nprod, nstr, inf

mp.dps = 30
rng = np.random.default_rng(3)


def rank_level1(D):
    """Rank of the two-gluon residue t8 F^4 at s = 1 in D dimensions, in the frame where the pair is at rest."""
    eta = np.diag([-1.0] + [1.0] * (D - 1))
    pairs = []
    for _ in range(D * (D - 1) // 2 + (D - 1) * (D - 2) * (D - 3) // 6 + 40):
        n, e1, e2 = rng.normal(size=(3, D - 1))
        n /= np.linalg.norm(n)
        F = []
        for sign, e in ((1, e1), (-1, e2)):
            e = np.r_[0, e - n * (n @ e)]
            k = np.r_[0.5, 0.5 * sign * n]
            f = np.outer(k, e)
            F.append((f - f.T) @ eta)
        A, B = F
        pairs.append((A @ B, B @ A, np.trace(A @ B), A, B))
    AB, BA, tr, A, B = (np.array(x) for x in zip(*pairs))
    N = len(tr)
    flat = lambda X: X.reshape(N, -1)
    tp = lambda X: X.transpose(0, 2, 1)
    AA = np.einsum('aij,bji->ab', A, A), np.einsum('aij,bji->ab', B, B)
    ABx = np.einsum('aij,bji->ab', A, B), np.einsum('aij,bji->ab', B, A)
    t4 = flat(AB) @ flat(tp(AB)).T + flat(AB) @ flat(tp(BA)).T
    cross = flat(np.einsum('aij,akl->aijkl', A, B)) @ flat(np.einsum('ajk,ali->aijkl', A, B)).T
    G = 8 * (t4 + cross) - 2 * (np.outer(tr, tr) + AA[0] * AA[1] + ABx[0] * ABx[1])
    w = np.linalg.eigvalsh((G + G.T) / 2)
    big = np.abs(w).max()
    return (w > 1e-9 * big).sum(), (w < -1e-9 * big).sum()


def predicted(D, level=1):
    """States of D-2 transverse NS oscillators and, below D = 10, the super-Virasoro vacuum module."""
    M = 2 * level + 2
    s = np.zeros(M, dtype=int)
    s[0] = 1

    def fermi(e):
        s[e:] = s[e:] + s[:M - e].copy()

    def bose(e):
        for i in range(e, M):
            s[i] += s[i - e]
    for e in range(1, M):
        for _ in range(D - 2):
            fermi(e) if e % 2 else bose(e)
        if D < 10 and e >= 3:
            fermi(e) if e % 2 else bose(e)
    return s[2 * level + 1]


def tr6(rep, N, x):
    """Tr F^6 in a two-index representation, x the eigenvalues in the N."""
    s = {'sym': 1, 'anti': -1}
    if rep == 'adj':
        return ((x[:, None] - x[None]) ** 6).sum()
    return (((x[:, None] + x[None]) ** 6).sum() + s[rep] * ((2 * x) ** 6).sum()) / 2


def coefficient(rep, group, N):
    """Coefficient of the single trace tr F^6 in Tr F^6, by a fit to random F."""
    rows, rhs = [], []
    for _ in range(40):
        if group == 'U':
            x = rng.normal(size=N)
        else:
            y = rng.normal(size=N // 2)
            x = np.r_[y, -y]
        p = [(x ** k).sum() for k in range(7)]
        rows.append([p[6], p[1] * p[5], p[2] * p[4], p[3] ** 2])
        rhs.append(tr6(rep, N, x))
    return np.linalg.lstsq(np.array(rows), np.array(rhs), rcond=None)[0][0]


def main():
    print('1. two-gluon residue at level 1: (positive, negative) eigenvalues; predicted states')
    for D in range(4, 13):
        print('  D =', D, rank_level1(D), predicted(D) if D <= 10 else '-')

    print('2. bosons alone, D = 10: closed-channel coefficients at mu = -1, -1/2, ..., 2')
    nome = lambda t: exp(1j * pi * t)
    eta = lambda t: exp(2j * pi * t / 24) * nprod(lambda n: 1 - exp(2j * pi * n * t), [1, inf])
    b = lambda t: (jtheta(3, 0, nome(t)) ** 4 - jtheta(4, 0, nome(t)) ** 4) / (2 * eta(t) ** 12)
    M, y = 32, mpf('.6')
    pts = [mpc(2 * mpf(j) / M, y) for j in range(M)]
    val = [t ** 4 * b(-1 / t) for t in pts]
    print('  ', [nstr((sum(v * exp(-1j * pi * m * t) for v, t in zip(val, pts)) / M).real, 6) for m in range(-2, 5)])

    print('3. spacing 1/4 is sharp: f = theta^-(D-2); periods 1 and 4, both channels finite at the cusps')
    th = lambda t: jtheta(3, 0, exp(2j * pi * t))
    t = mpc('.13', '.7')
    for D in (3, 4, 7, 10):
        f = lambda t: th(t) ** (2 - D)
        g = lambda t: (t / 1j) ** (mpf(D) / 2 - 1) * f(-1 / t)
        print('  D =', D, nstr(abs(f(t + 1) / f(t) - 1), 2), nstr(abs(g(t + 4) / g(t) - 1), 2),
              nstr(f(20j).real, 8), nstr(g(20j).real, 8))

    print('4. single-trace coefficient minus N (or 2N for U(N) adjoint)')
    for group, rep in (('SO', 'anti'), ('SO', 'sym'), ('USp', 'anti'), ('USp', 'sym'),
                       ('U', 'adj'), ('U', 'anti'), ('U', 'sym')):
        c = [coefficient(rep, group, N) - (2 * N if rep == 'adj' else N) for N in (10, 16, 32)]
        print('  ', group, rep, np.round(c, 6))


if __name__ == '__main__':
    main()
