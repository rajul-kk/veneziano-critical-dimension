"""Weakest gravity for coupled gluon-graviton scattering (gg, gh, hh) in 4D, by semidefinite programming over deformed heterotic amplitudes. Usage: gravsdp.py check | gg|gh|all P LEVELS LAMBDA [K ...] | find P K X FILE [level] | verify FILE LEVEL ..."""
import itertools
import json
import sys
from fractions import Fraction

import cvxpy as cp
import mpmath as mp
import numpy as np
from scipy.special import eval_jacobi, gammaln, roots_legendre
from sympy import Matrix, Rational

from gravmin import channels

N = 4
DIM = N * N - 1


def wigner(J, a, b, c):
    """d^J_ab(theta) for a >= |b|, c = cos(theta), up to a sign independent of J."""
    f = np.exp((gammaln(J + a + 1) + gammaln(J - a + 1) - gammaln(J + b + 1) - gammaln(J - b + 1)) / 2)
    return f * ((1 - c) / 2) ** ((a - b) / 2) * ((1 + c) / 2) ** ((a + b) / 2) * eval_jacobi(J - a, a - b, a + b, c)


def frac(b):
    return (lambda x: 1.0 + 0 * x) if b == 0 else (lambda x: 1 / (x + b))


def basis(P):
    """Lists of (name, amplitude, function(s, t, u)) with s the special channel; every amplitude is the Virasoro-Shapiro factor times its function times a spinor tensor."""
    r, up = range(P + 1), range(1, P + 1)
    pole = lambda s, t, u: 1 / (s * t * u)
    d = lambda s, t, u: (1 + s) * (1 + t) * (1 + u)
    dbl = lambda s, t, u: 1 / (s * (1 + s))
    B = [("g2", "G", lambda s, t, u: 1.0 + 0 * t), ("K", "D", dbl), ("b", "B", pole), ("h", "H", pole), ("lam", "H2", dbl)]
    B += [("X", "W", pole), ("mu", "W", lambda s, t, u: ((1 - s * s + 2 * s * t * u - (t * u) ** 2) / d(s, t, u) - 1) / (s * t * u)), ("y3", "W3", pole)]
    sym3 = lambda k, q: lambda s, t, u: q(s, t, u) * sum(frac(x)(s) * frac(y)(t) * frac(z)(u) for x, y, z in set(itertools.permutations(k)))
    one = lambda s, t, u: 1.0
    for k in itertools.combinations_with_replacement(up, 3):
        B.append(("", "G", sym3(k, lambda s, t, u: s * t * u)))
        B += [("", a, sym3(k, one)) for a in ("B", "W3")]
    for k in itertools.combinations_with_replacement(r, 3):
        B.append(("", "W4", sym3(k, one)))
    B.append(("", "W4", lambda s, t, u: (2 - s * t * u) / d(s, t, u)))
    for b, c in itertools.combinations_with_replacement(r, 2):
        tu = lambda t, u, b=b, c=c: frac(b)(t) * frac(c)(u) + frac(c)(t) * frac(b)(u)
        B += [("", "D", lambda s, t, u, a=a, tu=tu: frac(a)(s) * tu(t, u)) for a in r]
        if b:
            B += [("", A, lambda s, t, u, a=a, tu=tu: frac(a)(s) * tu(t, u)) for a in up for A in ("H", "H2", "W")]
        B += [("", A, lambda s, t, u, a=a, e=e, tu=tu: frac(a)(s) * frac(e)(s) * tu(t, u)) for a, e in itertools.combinations(up, 2) for A in ("H2", "W")]
    return B


def heterotic(B):
    """Coefficients of the undeformed string."""
    x = np.array([1.0 if n else 0.0 for n, _, _ in B])
    last = max(i for i, b in enumerate(B) if b[1] == "W4")
    w4 = [i for i, b in enumerate(B) if b[1] == "W4"]
    assert last == w4[-1]
    x[last] = 1
    return x


def towers(B, P):
    """Rows that must annihilate the coefficients: 1/(t + k) leaves a pole at s = m, u = k - m in the level-m residue, i.e. infinitely many spins, unless these residues cancel in each amplitude."""
    e, rows = mp.mpf(10) ** -40, []
    for amp in sorted({a for _, a, _ in B}):
        for k in range(2, P + 1):
            for m in range(1, k):
                for order in itertools.permutations((e - k, mp.mpf(m), k - m - e)):
                    row = [Fraction(str(mp.nstr(e * q(*order), 30))).limit_denominator(10**6) if a == amp else Fraction(0) for _, a, q in B]
                    if any(row) and row not in rows:
                        rows.append(row)
    return rows


def growth(B, P):
    """Rows that must annihilate the coefficients for D = O(1/s^2) at fixed t, like the string."""
    e, rows = mp.mpf(10) ** -20, []
    for t in range(P + 1):
        up, down = ([q(z / e, mp.mpf(t + 0.5), -z / e - t - 0.5) if a == "D" else 0 for _, a, q in B] for z in (1, -1))
        for row in ([(x + y) / 2 for x, y in zip(up, down)], [(x - y) / 2 / e for x, y in zip(up, down)]):
            rows.append([Fraction(str(mp.nstr(mp.mpf(x), 30))).limit_denominator(10**6) for x in row])
    return rows


def finite_spin(B, P):
    """Basis (columns) of all coefficient vectors with finitely many spins at every level and the string's growth."""
    with mp.workdps(60):
        rows = towers(B, P) + growth(B, P)
    return np.array(Matrix([[Rational(v.numerator, v.denominator) for v in r] for r in rows]).nullspace()).T.reshape(len(B), -1) if rows else np.eye(len(B), dtype=int)


def blocks(B, levels, system, space):
    """Residue matrices, one per level, spin and channel, as arrays (size, size, columns of space)."""
    nv, every, col = len(B), [], channels(N)
    for m in range(1, levels + 1) if isinstance(levels, int) else levels:
        out = []
        c, w = roots_legendre(2 * m + 14)
        t = m * (c - 1) / 2
        s, u = np.full_like(t, float(m)), -m - t
        g = np.prod([((t + k) / k) ** 2 for k in range(1, m)], axis=0) * t * u / m

        def f(amp, tensor, *arg):
            """Residue on the angular grid of one amplitude, for every variable."""
            return np.array([g * tensor * q(*arg) if a == amp else 0 * t for _, a, q in B])

        def singles(pole):
            return np.array([-g * q(s, t, u) / pole if a == "G" else 0 * t for _, a, q in B])

        gggg = [singles(s * t), singles(s * u), singles(t * u), -f("D", 1, s, t, u), -f("D", 1, t, s, u), -f("D", 1, u, s, t)]
        forward, backward = f("H", -s * u, t, s, u), f("H2", t, t, s, u)
        gg_gh, gg_flip, gg_hh = f("B", np.sqrt(s * t * u), s, t, u), f("H2", s, s, t, u), f("H", t * u, s, t, u)
        flip, plus, same = f("W", s * s, s, t, u), f("W4", 1.0, s, t, u), f("W", u * u, u, s, t)
        mixed = f("W3", s * t * u, s, t, u)
        for J in range(0, 2 * m + 4):
            wave = lambda F, a, b: (2 * J + 1) / 2 * (F * wigner(J, a, b, c)) @ w if J >= a else np.zeros(nv)
            G4 = [wave(F, 0, 0) for F in gggg]
            eig = [(sum(e * x for e, x in zip(v, G4)) / 2, p, v) for v, p in col]
            for val, p, v in eig:
                adjoint = p < 0 and abs(v[0]) > 1
                singlet = abs(v[3]) > 1
                if p * (-1) ** J > 0 and (system == "gg" or not (adjoint or singlet and system == "all")):
                    out.append(val[None, None])
                if p * (-1) ** J > 0 and adjoint and system != "gg":
                    M = np.zeros((2, 2, nv))
                    e, o = wave(forward, 1, 1), wave(backward, 1, -1)
                    M[0, 0], M[1, 1] = val, e + o
                    M[0, 1] = M[1, 0] = np.sqrt(2 * N) * wave(gg_gh, 1, 0)
                    out += [M, (e - o)[None, None]]
                if J % 2 == 0 and singlet and system == "all":
                    a, b = wave(flip, 0, 0) / 2, wave(plus, 0, 0) / 2
                    M = np.zeros((3, 3, nv))
                    M[0, 0], M[1, 1], M[2, 2] = val, a + b, wave(same, 2, 2)
                    M[0, 1] = M[1, 0] = -np.sqrt(DIM / 2) * wave(gg_flip, 0, 0)
                    M[0, 2] = M[2, 0] = np.sqrt(DIM / 2) * wave(gg_hh, 2, 0)
                    M[1, 2] = M[2, 1] = wave(mixed, 2, 0)
                    out += [M if J >= 2 else M[:2, :2], (a - b)[None, None]]
            if system != "gg" and J % 2 == 0:
                e, o = wave(forward, 1, 1), wave(backward, 1, -1)
                out += [(e + o)[None, None], (e - o)[None, None]]
            if system == "all" and J % 2 == 1:
                out.append(wave(same, 2, 2)[None, None])
        size = np.max([abs(M).max(axis=(0, 1)) for M in out], axis=0)
        for M in out:
            M = M @ space
            M = np.where(abs(M) > 1e-10 * (size @ abs(space)), M, 0)
            on = [i for i in range(len(M)) if M[i, i].any()]
            assert not np.delete(M, on, axis=0).any(), "coupling to a state without norm"
            if on:
                every.append(M[np.ix_(on, on)])
    return every


def scaled(M):
    """Conjugate a block by a diagonal matrix so that its entries are of order one."""
    k = np.sqrt([abs(M[i, i]).max() or 1 for i in range(len(M))])
    return M / k[:, None, None] / k[None, :, None]


def find(P, K, X, path, level):
    """Save rational coefficients, at lambda = 0, with finite spin at every level, that keep every block strictly positive; level = True keeps the single-trace residue at level 1 equal to the string's."""
    B = basis(P)
    space = finite_spin(B, P)
    fixed = dict(g2=1, b=1, h=1, lam=0, y3=0, mu=0, K=K, X=X)
    y, e = cp.Variable(space.shape[1]), cp.Variable()
    space = space.astype(float)
    x = space @ y
    cons = [x[i] == fixed[n] for i, (n, _, _) in enumerate(B) if n]
    if level:
        cons.append(np.array([q(1.0, -0.25, -0.75) if a == "G" else 0 for _, a, q in B]) @ x == 1)
    for M in map(scaled, blocks(B, [1, 2, 3, 4, 5, 6, 8, 11, 15, 20], "all", space)):
        n = len(M)
        E = cp.reshape(M.reshape(n * n, -1) @ y, (n, n), order="C")
        cons.append(E[0, 0] >= e if n == 1 else E >> e * np.eye(n))
    prob = cp.Problem(cp.Maximize(e), cons)
    prob.solve(solver=cp.CLARABEL)
    print(prob.status, "margin", prob.value)
    exact = finite_spin(B, P) @ [Rational(round(1200 * v), 1200) for v in y.value]
    with open(path, "w") as out:
        json.dump({"P": P, "K": K, "X": X, "x": [str(v) for v in exact]}, out)


def jacobi(n, a, b, z):
    """Jacobi polynomials P_0..P_n^(a,b) at z by the three-term recurrence."""
    p = [0 * z + 1, (a - b + (a + b + 2) * z) / 2]
    for k in range(2, n + 1):
        q = 2 * k + a + b
        p.append(((q - 1) * (q * (q - 2) * z + a * a - b * b) * p[-1] - 2 * (k + a - 1) * (k + b - 1) * q * p[-2]) / (2 * k * (k + a + b) * (q - 2)))
    return p


def verify(path, m, digits=80):
    """Least eigenvalue over all blocks at level m, each block scaled to unit diagonal, in high precision and without the arrays of blocks()."""
    mp.mp.dps = digits
    data = json.load(open(path))
    exact = [Fraction(v) for v in data["x"]]
    broken = lambda rows: any(sum(a * b for a, b in zip(row, exact)) for row in rows(basis(data["P"]), data["P"]))
    assert not broken(towers), "infinitely many spins at one level"
    if broken(growth):
        print("grows faster than the string at fixed t")
    x = [mp.mpf(v.numerator) / v.denominator for v in exact]
    amp = {}
    for v, (_, a, q) in zip(x, basis(data["P"])):
        amp.setdefault(a, []).append((v, q))
    F = lambda a, *arg: sum(v * q(*arg) for v, q in amp[a] if v)
    top, nodes = 2 * m, 2 * m + 16
    # Gauss-Legendre nodes by Newton iteration from the double-precision ones
    c = np.array([mp.mpf(v) for v in roots_legendre(nodes)[0]])
    for _ in range(6):
        p = jacobi(nodes, 0, 0, c)
        dp = nodes * (p[-2] - c * p[-1]) / (1 - c * c)
        c = c - p[-1] / dp
    p = jacobi(nodes, 0, 0, c)
    dp = nodes * (p[-2] - c * p[-1]) / (1 - c * c)
    wt = 2 / ((1 - c * c) * dp * dp)
    s, t = mp.mpf(m), m * (c - 1) / 2
    u = -s - t
    g = t * u / m
    for k in range(1, m):
        g = g * ((t + k) / k) ** 2
    root = np.array([mp.sqrt(v) for v in t * u * m])
    cs, sn = (1 + c) / 2, (1 - c) / 2
    G, D = -g * F("G", s, t, u), lambda *a: -g * F("D", *a)
    gggg = [G / (s * t), G / (s * u), G / (t * u), D(s, t, u), D(t, s, u), D(u, s, t)]
    colour = [(sum(int(round(2 * e)) * f for e, f in zip(v, gggg)) / 4, p, abs(v[0]) > 1 and p < 0, abs(v[3]) > 1) for v, p in channels(N)]
    weight = lambda tensor, a, *arg: g * tensor * F(a, *arg) * wt
    fwd, bwd = weight(-s * u, "H", t, s, u) * cs, weight(t, "H2", t, s, u) * sn
    gg_gh, flip = weight(root, "B", s, t, u) * np.array([mp.sqrt(v) for v in cs * sn]), weight(s, "H2", s, t, u)
    gg_hh, hflip = weight(t * u, "H", s, t, u) * cs * sn, weight(s * s, "W", s, t, u)
    plus, same, mixed = weight(1, "W4", s, t, u), weight(u * u, "W", u, s, t) * cs**2, weight(s * t * u, "W3", s, t, u) * cs * sn
    J_max = top + 3
    leg, j11, j02, j20 = jacobi(J_max, 0, 0, c), jacobi(J_max, 1, 1, c), jacobi(J_max, 0, 2, c), jacobi(J_max, 2, 0, c)
    j04, j22 = jacobi(J_max, 0, 4, c), jacobi(J_max, 2, 2, c)
    worst = (mp.inf, None)
    noise = mp.mpf(10) ** (-digits // 2) * max(abs(f @ leg[0]) for f in (fwd, same))

    def test(M, J, name):
        nonlocal worst
        n = len(M)
        if all(abs(v) < noise for row in M for v in row):
            return
        if any(M[i][i] <= 0 for i in range(n)):
            low = mp.mpf(-1)
        else:
            low = min(mp.eigsy(mp.matrix([[M[i][j] / mp.sqrt(M[i][i] * M[j][j]) for j in range(n)] for i in range(n)]), eigvals_only=True)) if n > 1 else mp.mpf(1)
        worst = min(worst, (low, (J, name)), key=lambda z: z[0])

    for J in range(J_max + 1):
        hl = mp.mpf(1) / 2
        e = hl * (fwd @ j02[J - 1]) if J else mp.mpf(0)
        o = hl * (bwd @ j20[J - 1]) if J else mp.mpf(0)
        for f, parity, adjoint, singlet in colour:
            if parity * (-1) ** J < 0:
                continue
            a = hl * ((f * wt) @ leg[J])
            if adjoint:
                b = mp.sqrt(2 * N) * hl * mp.sqrt(mp.mpf(J + 1) / J) * (gg_gh @ j11[J - 1])
                test([[a, b], [b, e + o]], J, "adjoint")
            elif singlet:
                f0, p0 = hl * (hflip @ leg[J]) / 2, hl * (plus @ leg[J]) / 2
                ab = -mp.sqrt(mp.mpf(DIM) / 2) * hl * (flip @ leg[J])
                test([[f0 - p0]], J, "hh odd")
                if J < 2:
                    test([[a, ab], [ab, f0 + p0]], J, "singlet")
                    continue
                k = mp.sqrt(mp.mpf((J + 1) * (J + 2)) / (J * (J - 1)))
                ac = mp.sqrt(mp.mpf(DIM) / 2) * hl * k * (gg_hh @ j22[J - 2])
                bc = hl * k * (mixed @ j22[J - 2])
                test([[a, ab, ac], [ab, f0 + p0, bc], [ac, bc, hl * (same @ j04[J - 2])]], J, "singlet")
            else:
                test([[a]], J, "gg")
        if J:
            test([[e - o]], J, "gh -")
            if J % 2 == 0:
                test([[e + o]], J, "gh +")
        if J % 2 and J > 1:
            test([[hl * (same @ j04[J - 2])]], J, "hh +-")
    return worst


def solve(P, levels, system, lam, K=None):
    """Least K (gg, gh), or least four-graviton pole X at given K (all); returns the value, the coefficients and the basis."""
    B = basis(P)
    at = {n: i for i, (n, _, _) in enumerate(B) if n}
    space = finite_spin(B, P).astype(float)
    y = cp.Variable(space.shape[1])
    x = space @ y
    cons = [x[at[n]] == 1 for n in ("g2", "b", "h")] + [x[at["lam"]] == lam]
    cons += [x[at["y3"]] == lam * x[at["X"]], x[at["mu"]] == lam**2 * x[at["X"]]]
    if K is not None:
        cons.append(x[at["K"]] == K)
    for M in map(scaled, blocks(B, levels, system, space)):
        n = len(M)
        E = cp.reshape(M.reshape(n * n, -1) @ y, (n, n), order="C")
        cons.append(E[0, 0] >= 0 if n == 1 else E >> 0)
    prob = cp.Problem(cp.Minimize(x[at["X" if system == "all" else "K"]]), cons)
    prob.solve(solver=cp.CLARABEL)
    return prob.status, prob.value, x.value, B


if __name__ == "__main__":
    if sys.argv[1] == "check":
        B = basis(1)
        x = heterotic(B)
        for system in ("gg", "gh", "all"):
            ev = [np.linalg.eigvalsh(scaled(M) @ x)[0] for M in blocks(B, 8, system, np.eye(len(B)))]
            print(system, len(ev), "blocks, least scaled eigenvalue", min(ev))
    elif sys.argv[1] == "find":
        find(int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), sys.argv[5], "level" in sys.argv)
    elif sys.argv[1] == "verify":
        for m in map(int, sys.argv[3:]):
            low, where = verify(sys.argv[2], m)
            print("level", m, "least eigenvalue at unit diagonal", mp.nstr(low, 5), "at (spin, channel)", where, flush=True)
    else:
        system, P, levels, lam = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
        for K in [float(k) for k in sys.argv[5:]] or [None]:
            status, value, x, B = solve(P, levels, system, lam, K)
            worst = None if x is None else min(np.linalg.eigvalsh(scaled(M) @ x)[0] for M in blocks(B, levels + 6, system, np.eye(len(B))))
            print(system, "P", P, "levels", levels, "lambda", lam, "K", K, status, value, "1/K", K and 1 / K, "worst eigenvalue to level", levels + 6, worst, flush=True)
