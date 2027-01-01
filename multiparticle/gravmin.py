"""Weakest gravity compatible with four-gluon colour positivity and finite spin at every level, by linear programming over deformed heterotic amplitudes. Usage: gravmin.py coupling|gamma|level|spin4 P LEVELS [photon] [soft]; soft asks only for the growth bound of Theorem 48 instead of the string's growth"""
import itertools
import sys

import numpy as np
from scipy.optimize import linprog
from scipy.special import eval_gegenbauer, roots_gegenbauer
from sympy import Matrix, Rational

from forced import colour, su

AL = (10 - 3) / 2


def channels(n):
    """Eigenvalues of the six colour structures in every channel of SU(n), and the exchange parity of the channel."""
    C = colour(su(n))
    d = n * n - 1
    swap = np.eye(d * d).reshape(d, d, d, d).transpose(0, 1, 3, 2).reshape(d * d, d * d)
    M = sum(a * c for a, c in zip(np.random.default_rng(0).normal(size=6), C))
    w, V = np.linalg.eigh((M + M.T) / 2 + 1.234 * swap)
    vs = [V[:, np.argmin(abs(w - x))] for x in np.unique(np.round(w, 6))]
    return [([v @ c @ v for c in C], v @ swap @ v) for v in vs]


def frac(b, x):
    return 1 / (x + b) if b else 1 + 0 * x


def family(P):
    """Labels of the deformations: triples for G, (a, b, c) for d, both beyond the string's own terms."""
    G = list(itertools.combinations_with_replacement(range(1, P + 1), 3))
    D = [(a, b, c) for a in range(P + 1) for b, c in itertools.combinations_with_replacement(range(P + 1), 2)]
    return G, D


def finite_spin(P, soft=False):
    """Basis (columns) of the deformations without infinite spin towers, 1/(t + k) leaves a pole at s = m, u = k - m in the level-m residue unless these sums vanish, and with d(s|t,u) = O(1/s^2) at fixed t (soft: O(1/s) at t = 0)."""
    G, D = family(P)
    f, rows = lambda b, x: Rational(1, x + b) if b else Rational(1), []
    for k in range(2, P + 1):
        for m in range(1, k):
            q = k - m
            g = [sum(f(x, m) * f(z, q) for x, y, z in set(itertools.permutations(v)) if y == k) for v in G]
            d = [int(a == k) * (f(b, m) * f(c, q) + f(c, m) * f(b, q)) for a, b, c in D]
            e = [f(a, m) * (int(b == k) * f(c, q) + int(c == k) * f(b, q)) for a, b, c in D]
            rows += [g + [0] * len(D), [0] * len(G) + d, [0] * len(G) + e]
    if soft:
        rows.append([0] * len(G) + [int(a == b == 0) * (f(c, 0) + int(c == 0)) for a, b, c in D])
    else:
        for k in range(P + 1):
            on = [int(b == k and c == 0) + int(c == k and b == 0) for a, b, c in D]
            off = [int(b == k and c > 0) + int(c == k and b > 0) for a, b, c in D]
            rows.append([0] * len(G) + [int(v[0] == 0) * x for v, x in zip(D, on)])
            rows.append([0] * len(G) + [x if v[0] else -y for v, x, y in zip(D, on, off)])
    return np.array([[float(x) for x in v] for v in Matrix(rows).nullspace()]).T


def residues(P, m, t, photon):
    """Residues at s = m of the six stripped functions, one row per variable: g^2, K, photon exchange, deformations."""
    G, D = family(P)
    s, u, o = np.full_like(t, float(m)), -m - t, 0 * t
    p = np.prod([(t + k) / k for k in range(1, m)], axis=0) * np.ones_like(t)
    q = np.prod([(u + k) / k for k in range(1, m)], axis=0) * np.ones_like(t)
    g = p**2 * t * u / m
    single = lambda h: [-g * h / (s * t), -g * h / (s * u), -g * h / (t * u), o, o, o]
    double = lambda y: [o, o, o, -g * y(s, t, u), -g * y(t, s, u), -g * y(u, s, t)]
    rows = [single(1), double(lambda t, s, u: 1 / (t * (t + 1))), [o] * 3 + [photon * (p + q) / m] * 3]
    rows += [single(s * t * u * sum(frac(x, s) * frac(y, t) * frac(z, u) for x, y, z in set(itertools.permutations(v)))) for v in G]
    rows += [double(lambda t, s, u: frac(a, t) * (frac(b, s) * frac(c, u) + frac(c, s) * frac(b, u))) for a, b, c in D]
    return np.array(rows)


def waves(P, m, photon, space):
    """Partial waves at level m, shape (variables, structures, spins)."""
    x, w = roots_gegenbauer(2 * m + 10 + 6 * P, AL)
    q = np.array([eval_gegenbauer(l, AL, x) for l in range(2 * m + 3)])
    R = residues(P, m, m * (x - 1) / 2, photon)
    R = np.concatenate([R[:3], np.einsum("vsx,vn->nsx", R[3:], space)])
    W = np.einsum("vsx,lx->vsl", R, w * q / ((q * q) @ w)[:, None] ** 0.5)
    return np.where(abs(W) > 1e-11 * abs(W).max(axis=(1, 2), keepdims=True), W, 0)


def solve(goal, P, levels, n=4, photon=False, box=1e4, soft=False):
    """Least K (graviton pole of the double trace, m_1 = 1) with g^2, or the stu coefficient of G, or the spin-0 residue of G/(tu) at level 1 fixed to the string's normalisation; also the variables. Goal spin4: least spin-4 singlet at level 1 with the spin-2 part of G/(tu) at level 2 fixed."""
    space, (G, D) = finite_spin(P, soft), family(P)
    rows, chan = [], channels(n)
    for m in range(1, levels + 1):
        W = waves(P, m, photon, space)
        if m == 1:
            level = W[:, 2, 0] / W[0, 2, 0]
            singlet = W[:, :, 2] @ next(eig for eig, _ in chan if abs(eig[3]) > 1)
            singlet = singlet / singlet[:2].sum()
        if m == 2:
            spin2 = W[:, 2, 2] / W[0, 2, 2]
        for eig, parity in chan:
            for r in np.einsum("vsl,s->lv", W, eig)[0 if parity > 0 else 1 :: 2]:
                if abs(r).max() > 1e-12:
                    rows.append(-r / abs(r).max())
    nv = 3 + space.shape[1]
    cost, fix = np.eye(nv)[1], np.eye(nv)[0]
    if goal == "gamma":
        c = np.array([len(set(itertools.permutations(v))) / np.prod(v) for v in G] + [0] * len(D))
        fix = np.concatenate([[2 * 1.2020569031595942, 0, 0], c @ space])
    if goal == "level":
        fix = level
    if goal == "spin4":
        cost, fix = singlet, spin2
    bounds = [(0, None) if goal not in ("level", "spin4") else (-box, None), (0, None), (0, box)] + [(-box, box)] * (nv - 3)
    r = linprog(cost, A_ub=np.array(rows), b_ub=np.zeros(len(rows)), A_eq=[fix], b_eq=[1], bounds=bounds, method="highs")
    assert r.status == 0, r.message
    return r.fun, r.x


if __name__ == "__main__":
    goal, P, levels, photon, soft = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), "photon" in sys.argv, "soft" in sys.argv
    K, x = solve(goal, P, levels, photon=photon, soft=soft)
    print(f"{goal} fixed, P = {P}, levels 1 to {levels}, photon exchange {'allowed' if photon else 'off'}, {'soft' if soft else 'string'} growth: least {'spin-4 singlet' if goal == 'spin4' else 'K'} = {K:.4f} at g^2 = {x[0]:.4f}, photon {x[2]:.3g}, max {abs(x).max():.3g}", flush=True)
