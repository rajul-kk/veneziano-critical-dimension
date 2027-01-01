"""Independent audit of Theorem 28 (edge cases, counterexamples, t=0 without gap condition)."""
import os
import random
from fractions import Fraction as F
from itertools import product
from math import prod

import numpy as np

P = 2147483629  # large prime


def mod_inv(a):
    return pow(a % P, -1, P)


def to_mod(frac):
    return (frac.numerator * mod_inv(frac.denominator)) % P


def solve_5pt_pairing(masses, rule="index", force_t0=False, seed=42):
    """Find dimension of dihedral 5-pt residue space R_{a,h}(x, u, v) satisfying pairing.
    deg_{x,u} <= a, deg_{u,v} <= h, R_{a,h}(x,u,v) = R_{h,a}(v,u,x).
    Also returns basis vectors for g_k(Y) = R_{k,0}(Y, 0, 0).
    """
    rng = random.Random(seed)
    top = len(masses)
    mu_mod = [to_mod(m) for m in masses]

    # Index monomials (a, h, i, j, k) with a >= h, i+j <= a, j+k <= h
    # Symmetry for a == h: (i, j, k) ~ (k, j, i)
    col = {}
    for a in range(top):
        for h in range(a + 1):
            for i in range(a + 1):
                for j in range(min(a - i, h) + 1):
                    for k in range(h - j + 1):
                        key = (a, h, min((i, j, k), (k, j, i))) if a == h else (a, h, (i, j, k))
                        if key not in col:
                            col[key] = len(col)
    ncols = len(col)

    def eval_vec(a, h, x, u, v):
        if a < h:
            a, h, x, u, v = h, a, v, u, x
        vec = np.zeros(ncols, dtype=np.int64)
        xp = [1]
        for _ in range(a):
            xp.append((xp[-1] * x) % P)
        up = [1]
        for _ in range(h):
            up.append((up[-1] * u) % P)
        vp = [1]
        for _ in range(h):
            vp.append((vp[-1] * v) % P)
        for i in range(a + 1):
            for j in range(min(a - i, h) + 1):
                for k in range(h - j + 1):
                    key = (a, h, min((i, j, k), (k, j, i))) if a == h else (a, h, (i, j, k))
                    idx = col[key]
                    vec[idx] = (vec[idx] + xp[i] * up[j] % P * vp[k]) % P
        return vec

    rows = []
    # Pairing on flip 13 <-> 24 at Y_14 = -mu_h:
    # R_{a, h}(-mu_d, u, v) = R_{d, h}(-mu_a, v, u)
    for a in range(top):
        for d in range(a, top):
            for h in range(top):
                if rule == "index":
                    paired = (a + d >= h)
                elif rule == "sign":
                    paired = (masses[h] - masses[a] - masses[d] <= 0)
                else:
                    raise ValueError(rule)
                if not paired:
                    continue
                # Number of monomials in (u, v) of degree <= max(a, d, h) is bounded
                nsamp = (max(a, d, h) + 2) * (max(a, d, h) + 3) + 5
                for _ in range(nsamp):
                    u = rng.randrange(1, P)
                    v = rng.randrange(1, P)
                    diff = (eval_vec(a, h, (-mu_mod[d]) % P, u, v)
                            - eval_vec(d, h, (-mu_mod[a]) % P, v, u)) % P
                    if np.any(diff):
                        rows.append(diff)

    if force_t0 and top >= 2:
        # Force coefficient of x^1 in R_{1,0} to be 0 (i.e. t = 0)
        vec = np.zeros(ncols, dtype=np.int64)
        vec[col[(1, 0, (1, 0, 0))]] = 1
        rows.append(vec)

    if not rows:
        return ncols, []

    M = np.array(rows, dtype=np.int64)
    # Row reduce mod P
    pivots = []
    r = 0
    for c in range(ncols):
        hits = np.nonzero(M[r:, c])[0]
        if len(hits) == 0:
            continue
        p = r + hits[0]
        if p != r:
            M[[r, p]] = M[[p, r]]
        inv = mod_inv(int(M[r, c]))
        M[r] = (M[r] * inv) % P
        # Eliminate above and below for RREF
        above = np.nonzero(M[:r, c])[0]
        if len(above):
            M[above] = (M[above] - M[above, c][:, None] * M[r] % P) % P
        below = r + 1 + np.nonzero(M[r + 1:, c])[0]
        if len(below):
            M[below] = (M[below] - M[below, c][:, None] * M[r] % P) % P
        pivots.append(c)
        r += 1

    pivot_set = set(pivots)
    free_cols = [c for c in range(ncols) if c not in pivot_set]
    basis = []
    for fc in free_cols:
        v = np.zeros(ncols, dtype=np.int64)
        v[fc] = 1
        for row_idx, pc in enumerate(pivots):
            v[pc] = (-M[row_idx, fc]) % P
        basis.append(v)

    # Extract t (coeff of x in R_{1,0}) and g_2 coeffs for each basis vector
    info = []
    for v in basis:
        g0 = int(v[col[(0, 0, (0, 0, 0))]])
        t_val = int(v[col[(1, 0, (1, 0, 0))]]) if top >= 2 else 0
        g2_deg = 0
        if top >= 3:
            for i in range(3):
                if v[col[(2, 0, (i, 0, 0))]] != 0:
                    g2_deg = i
        info.append((g0 != 0, t_val != 0, g2_deg))
    return len(free_cols), info


def coon(q, top):
    return [sum((q**k for k in range(n)), F(0)) for n in range(top + 1)]


def main():
    tests = [
        ("String mu=0,1,2,3,4", [F(0), F(1), F(2), F(3), F(4)]),
        ("Finite N=2 non-even (0,1,3/2)", [F(0), F(1), F(3, 2)]),
        ("Finite N=2 large gap (0,1,5)", [F(0), F(1), F(5)]),
        ("Coon q=1/2 N=4 (accum)", coon(F(1, 2), 4)),
        ("Coon q=9/10 N=4 (finite close to 1)", coon(F(9, 10), 4)),
        ("Coon q=2 N=4 (growing gaps)", coon(F(2), 4)),
        ("Coon q=-1/2 N=4 (non-mono accum)", coon(F(-1, 2), 4)),
        ("Coon q=-2 N=4 (non-mono osc)", coon(F(-2), 4)),
        ("Non-mono (0,1,1/2,3/2)", [F(0), F(1), F(1, 2), F(3, 2)]),
        ("Non-mono (0,1,2,1/2)", [F(0), F(1), F(2), F(1, 2)]),
        ("Degenerate (0,1,1,2)", [F(0), F(1), F(1), F(2)]),
        ("Degenerate (0,1,2,2)", [F(0), F(1), F(2), F(2)]),
        ("Large first gap (0,1,11/10,12/10,13/10)", [F(0), F(1), F(11, 10), F(12, 10), F(13, 10)]),
        ("Gap>1 at n=2: (0,1,5/2,4)", [F(0), F(1), F(5, 2), F(4)]),
        ("Gap>1 at n=2: (0,1,5/2,4,11/2)", [F(0), F(1), F(5, 2), F(4), F(11, 2)]),
        ("Gap>1 at last: (0,1,2,3,9/2)", [F(0), F(1), F(2), F(3), F(9, 2)]),
        ("Gap>1 at last: (0,1,2,3,10)", [F(0), F(1), F(2), F(3), F(10)]),
        ("Lacunary (0,1,10,100)", [F(0), F(1), F(10), F(100)]),
        ("Big gap then accum (0,1,10,21/2,43/4,87/8)", [F(0), F(1), F(10), F(21, 2), F(43, 4), F(87, 8)]),
    ]
    print(f"{'Case':45s} | {'idx':>3s} | {'sgn':>3s} | {'sgn(t=0)':>8s} | sgn(t=0) g2_degs")
    print("-" * 95)
    for name, masses in tests:
        d_idx, _ = solve_5pt_pairing(masses, "index")
        d_sgn, _ = solve_5pt_pairing(masses, "sign")
        d_t0, info_t0 = solve_5pt_pairing(masses, "sign", force_t0=True)
        degs = [x[2] for x in info_t0]
        print(f"{name:45s} | {d_idx:3d} | {d_sgn:3d} | {d_t0:8d} | {degs}")


if __name__ == "__main__":
    main()
