"""Test corrected SDP (with sqrt(2*N) in adjoint channel, and also testing growth-restricted D)
plus independent verification of A, B, C at high levels (2c and 2h)."""
import json, sys
import numpy as np
import mpmath as mp
from fractions import Fraction
sys.path.insert(0, "D:/Work/science/veneziano-critical-dimension/multiparticle")
import gravsdp
import cvxpy as cp

def blocks_corrected(B, levels, system, fix_adj=True):
    """Copy of gravsdp.blocks with optional sqrt(2) fix in adjoint channel."""
    from scipy.special import roots_legendre
    from gravmin import channels
    N = 4
    DIM = N*N - 1
    nv, every, col = len(B), [], channels(N)
    adj_fac = np.sqrt(2 * N) if fix_adj else np.sqrt(N)
    for m in range(1, levels + 1) if isinstance(levels, int) else levels:
        out = []
        c, w = roots_legendre(2 * m + 14)
        t = m * (c - 1) / 2
        s, u = np.full_like(t, float(m)), -m - t
        g = np.prod([((t + k) / k) ** 2 for k in range(1, m)], axis=0) * t * u / m

        def f(amp, tensor, *arg):
            return np.array([g * tensor * q(*arg) if a == amp else 0 * t for _, a, q in B])
        def singles(pole):
            return np.array([-g * q(s, t, u) / pole if a == "G" else 0 * t for _, a, q in B])

        gggg = [singles(s * t), singles(s * u), singles(t * u), -f("D", 1, s, t, u), -f("D", 1, t, s, u), -f("D", 1, u, s, t)]
        forward, backward = f("H", -s * u, t, s, u), f("H2", t, t, s, u)
        gg_gh, gg_flip, gg_hh = f("B", np.sqrt(s * t * u), s, t, u), f("H2", s, s, t, u), f("H", t * u, s, t, u)
        flip, plus, same = f("W", s * s, s, t, u), f("W4", 1.0, s, t, u), f("W", u * u, u, s, t)
        mixed = f("W3", s * t * u, s, t, u)
        for J in range(0, 2 * m + 4):
            wave = lambda F, a, b: (2 * J + 1) / 2 * (F * gravsdp.wigner(J, a, b, c)) @ w if J >= a else np.zeros(nv)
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
                    M[0, 1] = M[1, 0] = adj_fac * wave(gg_gh, 1, 0)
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
        every += [M for M in (np.where(abs(M) > 1e-11 * size, M, 0) for M in out) if M.any()]
    return every

def solve_min_X(P, K, lam, levels_fit, fix_adj=True, kill_D_const=False):
    B = gravsdp.basis(P)
    at = {n: i for i, (n, _, _) in enumerate(B) if n}
    x = cp.Variable(len(B))
    cons = [x[at[n]] == 1 for n in ("g2", "b", "h")] + [x[at["lam"]] == lam, x[at["K"]] == K]
    cons += [x[at["y3"]] == lam * x[at["X"]], x[at["mu"]] == lam**2 * x[at["X"]]]
    if kill_D_const:
        # Check which D basis elements don't vanish as s->oo at t=0: evaluate at s=1e6, t=0, u=-1e6
        for i, (n, a, q) in enumerate(B):
            if a == "D" and not n:
                v_t0 = abs(q(1e6, 0.0, -1e6))
                if v_t0 > 1e-3:
                    cons.append(x[i] == 0)
    blks = list(map(gravsdp.scaled, blocks_corrected(B, levels_fit, "all", fix_adj=fix_adj)))
    for M in blks:
        n = len(M)
        E = cp.reshape(M.reshape(n * n, -1) @ x, (n, n), order="C")
        cons.append(E[0, 0] >= 0 if n == 1 else E >> 0)
    prob = cp.Problem(cp.Minimize(x[at["X"]]), cons)
    prob.solve(solver=cp.CLARABEL)
    worst = None
    if x.value is not None:
        blks_chk = list(map(gravsdp.scaled, blocks_corrected(B, [1,2,3,4,5,6,8,10,12,15,18], "all", fix_adj=fix_adj)))
        worst = min(np.linalg.eigvalsh(M @ x.value)[0] for M in blks_chk)
    return prob.status, prob.value, worst

print("=== Testing corrected SDP (fix_adj=True, P=2, levels=[1..6,8,11,15]) ===")
for fix_adj in (False, True):
    for kill_D in (False, True):
        for K, lam in [(1.0, 0.0), (0.8, 0.0), (0.9, 1.0), (0.8, 1.0)]:
            st, val, wst = solve_min_X(2, K, lam, [1,2,3,4,5,6,8,11,15], fix_adj=fix_adj, kill_D_const=kill_D)
            print(f"fix_adj={str(fix_adj):5s} kill_D_t0={str(kill_D):5s} K={K:.1f} lam={lam:.1f} -> status={st:15s} min_X={val if val is not None else -1:.5f} (need <= {1/K:.5f}) worst18={wst}")
