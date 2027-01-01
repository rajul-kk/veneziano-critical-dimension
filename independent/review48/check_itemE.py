"""Item E & Item 5 check:
1. Run tower.py logic + verify Prop 54(a) analytically for all N >= 4.
2. Check gravmin.py least-K table (P=2,3,4 for coupling, gamma, level, level+photon),
   check high-level positivity (m=25,30,40), check whether gravmin.finite_spin(4) is complete,
   and check whether gravmin.py optima violate Theorem 48 Assumption 4 at t=0 (D(s|0,-s) -> const != 0)!
   Also recompute the least-K table WITH D(s|0,-s)=O(1/s) and WITH D(s|t,u)=O(1/s^2) enforced!
"""
import sys, itertools
import numpy as np
import sympy as sp
from scipy.optimize import linprog
sys.path.insert(0, "D:/Work/science/veneziano-critical-dimension/multiparticle")
import gravmin

print("=== 1. Check gravmin.finite_spin(P) completeness for P=2,3,4 ===")
# Check numerically at 50 digits via exact pole test for P=4? Even better, symbolic at P=2,3,4!
# Wait: for P=4, family(4) has G: C(6,3)=20, D: 5*C(6,2)=75 -> total 95 vars, very fast!
s, t = sp.symbols("s t")
def frac_s(b, x): return sp.Integer(1) if b == 0 else 1/(x + b)

for P in (2, 3, 4):
    G, D = gravmin.family(P)
    sp_mat = gravmin.finite_spin(P)
    # Build exact residue equations for ALL poles t = -k or u = -k (i.e. t = k-m) at EVERY level m=1..P
    # Check both simple and double poles!
    # Wait: in G/(st), G/(su), G/(tu) and D(s,t,u), D(t,s,u), D(u,s,t):
    # g_m(t) = (t*u/m) * prod_{j=1}^{m-1} ((t+j)/j)^2 vanishes to order 2 at t = -1..-(m-1), order 1 at t=0, u=0.
    # For G: stu * sym3(k, 1). In G/(st), G/(tu), factor g_m(t)/(tu) = (1/m)*prod_{j=1}^{m-1} ((t+j)/j)^2
    # times stu -> cancels t*u in denominator! So G/(st) has g_m*u*sym3, G/(tu) has g_m*m*sym3.
    # Poles of sym3 at s=m are ONLY at t = -k (k=1..P) and u = -k (t = k-m, k=1..P).
    # For k <= m-1: g_m(t) has DOUBLE zero at t=-k AND u=-k (since u=-k <=> t=k-m in {-(m-1)..-1})!
    # Wait: can sym3 have a TRIPLE pole at t=-k? No, k_i >= 1 are in s,t,u separately, so at most ONE factor in t and ONE in u -> simple pole in t, simple pole in u, never overlapping since t=-k and u=-k' => -k - k' = -m => k+k'=m => k, k' <= m-1 -> double zero cancels DOUBLE pole (1/(t+k)(u+k'))!!
    # Wait: WHAT ABOUT k = m?! At t = -m, u = 0! g_m(t) has a SIMPLE zero at t = -m (from u = -m-t)!
    # Can D(a, b, c) have a DOUBLE pole at t = -m (i.e. 1/(t+m) AND 1/u)? No, b, c >= 1 have poles at u = -c <= -1, not u = 0!
    # What about t = -k for k > m (i.e. m < k <= P)? At t = -k (k > m), u = k - m >= 1, g_m(-k) != 0!
    # Could D(t, s, u) have a DOUBLE pole at t = -k? Only if a=k AND (b=k or c=k) -> No, in D(t,s,u) = frac(a,t)*(frac(b,s)*frac(c,u)+...), t is only in frac(a,t)!
    # Wait: what about D(s, t, u) = frac(a,s)*(frac(b,t)*frac(c,u)+...)? At t=-k, u=k-m > 0, no pole in u!
    # What about D(u, s, t) = frac(a,u)*(frac(b,s)*frac(c,t)+...)? At t=-k, u=k-m > 0, no pole in u!
    # What about t = -k when k = m? At t = -m, u = 0, g_m(t) has simple zero at u=0, so 1/(t+m) is cancelled by u!
    # Let's verify numerically at random vector v = sp_mat @ rand by checking that all 6 residues are EXACT POLYNOMIALS in t (degree <= 2m+2, all higher Gegenbauer waves = 0) at m=1..P!
    rng = np.random.default_rng(42 + P)
    v = sp_mat @ rng.normal(size=sp_mat.shape[1])
    max_hi = 0.0
    for m in range(1, P + 2):
        # Evaluate on high-order Gauss-Gegenbauer grid and check l > 2*m + 2? Wait: deg(R) <= 2m!
        # Specifically: g_m(t) has deg 2m, G/(tu) has g_m*m*stu/(...) <= deg 2m, D has g_m*(...) <= deg 2m!
        from scipy.special import eval_gegenbauer, roots_gegenbauer
        x, w = roots_gegenbauer(2 * m + 16, gravmin.AL)
        R = gravmin.residues(P, m, m * (x - 1) / 2, False)
        R_v = np.einsum("v,vsx->sx", v, R[3:])
        q_hi = np.array([eval_gegenbauer(l, gravmin.AL, x) for l in range(2 * m + 1, 2 * m + 9)])
        W_hi = np.einsum("sx,lx->sl", R_v, w * q_hi / ((q_hi * q_hi) @ w)[:, None]**0.5)
        max_hi = max(max_hi, float(abs(W_hi).max()))
    print(f"  P={P}: family=({len(G)},{len(D)}), nullspace dim={sp_mat.shape[1]}, max wave (l=2m+1..2m+8, m=1..{P+1}) = {max_hi:.2e}")

print("\n=== 2. Check gravmin.py least-K table, t=0 softness violation, and fixed-t growth ===")
def d_growth_rows(P):
    """Exact rows in full gravmin variable space (3 + len(G) + len(D)) for:
       row_t0: D(s|0,-s) = O(1/s) [1 eq]
       rows_c0: D(s|t,-s-t) = O(1/s) all fixed t [P+1 eqs]
       rows_c1: D(s|t,-s-t) = O(1/s^2) all fixed t [P+1 eqs, given c0=0]
    """
    G, D = gravmin.family(P)
    nG, nD = len(G), len(D)
    # Full vars before space projection: [g2, K, photon, G..., D...]
    # Notice: g2 has D=0; K has D(s|t,u)=1/(s(s+1))=O(1/s^2); photon has D=O(1/s) at t=0 and O(s^(t-1)) at fixed t<0!
    # Wait: what is photon's fixed-t growth? B(s,t)+B(s,u)+B(t,u) = O(s^(t-1)), while G_VS*D_str = O(s^(2t-2))!
    # So at fixed t < 0, photon is s^(t-1), which is SLOWER than G_VS*D(t|s,u) ~ s^(2t) for t > -1, wait: for t < -1, s^(t-1) > s^(2t)!
    # For D deformations (multiplied by G_VS):
    #   D_(a,b,c)(s|t,u) = frac(a,s)*(frac(b,t)*frac(c,u) + frac(c,t)*frac(b,u))
    #   As s->oo at fixed t (u = -s-t):
    #     c0(t) [coeff of s^0]: nonzero iff a=0 and b=0 -> (0,0,0): 2; (0,0,c>0): 1/(t+c).
    #     c1(t) [coeff of s^-1] (basis: 1, 1/(t+1), ..., 1/(t+P)):
    #       (a>0, 0, 0): 2 * [1]
    #       (a>0, 0, c>0): 1 * [1/(t+c)]
    #       (0, 0, c>0): -1 * [1] (from 1/(u+c) = -1/s + ...)
    #       (0, b>0, c>0): -(1/(t+b) + 1/(t+c))
    row_t0 = np.zeros(nG + nD)
    rows_c0 = np.zeros((P + 1, nG + nD))  # basis: 1, 1/(t+1), ..., 1/(t+P)
    rows_c1 = np.zeros((P + 1, nG + nD))
    for j, (a, b, c) in enumerate(D):
        idx = nG + j
        if a == 0 and b == 0:
            if c == 0:
                rows_c0[0, idx] = 2.0
                row_t0[idx] = 2.0
            else:
                rows_c0[c, idx] = 1.0
                row_t0[idx] = 1.0 / c
                rows_c1[0, idx] = -1.0
        elif a > 0 and b == 0:
            if c == 0:
                rows_c1[0, idx] = 2.0
            else:
                rows_c1[c, idx] = 1.0
        elif a == 0 and b > 0:
            rows_c1[b, idx] -= 1.0
            rows_c1[c, idx] -= 1.0
    return row_t0, rows_c0, rows_c1

def solve_constrained(goal, P, levels, photon=False, extra_rows=None, box=1e4):
    space, (G, D) = gravmin.finite_spin(P), gravmin.family(P)
    rows, chan = [], gravmin.channels(4)
    for m in range(1, levels + 1):
        W = gravmin.waves(P, m, photon, space)
        if m == 1:
            level = W[:, 2, 0] / W[0, 2, 0]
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
    A_eq = [fix]
    b_eq = [1.0]
    if extra_rows is not None:
        for er in extra_rows:
            proj = np.concatenate([[0.0, 0.0, 0.0], er @ space])
            if np.linalg.norm(proj) > 1e-12:
                A_eq.append(proj)
                b_eq.append(0.0)
    bounds = [(0, None) if goal != "level" else (-box, None), (0, None), (0, box)] + [(-box, box)] * (nv - 3)
    r = linprog(cost, A_ub=np.array(rows), b_ub=np.zeros(len(rows)), A_eq=np.array(A_eq), b_eq=np.array(b_eq), bounds=bounds, method="highs")
    assert r.status == 0, r.message
    return r.fun, r.x, space

def check_high_levels(P, x, space, photon, levels_check=(25, 30, 40)):
    chan = gravmin.channels(4)
    worst = 1e9
    for m in levels_check:
        W = gravmin.waves(P, m, photon, space)
        # W has shape (nv, 6, 2m+3)
        for eig, parity in chan:
            vals = np.einsum("v,vsl,s->l", x, W, eig)[0 if parity > 0 else 1 :: 2]
            scale = max(1e-300, float(abs(vals).max()))
            worst = min(worst, float(vals.min()) / scale)
    return worst

cases = [
    ("coupling", 2, 10, False), ("coupling", 3, 10, False), ("coupling", 4, 13, False),
    ("gamma",    2, 10, False), ("gamma",    3, 10, False), ("gamma",    4, 13, False),
    ("level",    2, 10, False), ("level",    3, 10, False), ("level",    4, 13, False),
    ("level",    2, 10, True),  ("level",    3, 10, True),  ("level",    4, 13, True),
]
print(f"{'case':22s} | {'K_orig':>7s} | {'D(s|0,-s)':>10s} | {'hi_lvl':>9s} | {'K(t0=0)':>7s} | {'K(O(1/s))':>9s} | {'K(O(1/s2))':>10s}")
for goal, P, lvls, phot in cases:
    row_t0, rows_c0, rows_c1 = d_growth_rows(P)
    K0, x0, sp_m = solve_constrained(goal, P, lvls, phot, None)
    dt0 = float((row_t0 @ sp_m) @ x0[3:])
    hi0 = check_high_levels(P, x0, sp_m, phot, (25, 30, 40)) if P >= 3 else 0.0
    K1, _, _ = solve_constrained(goal, P, lvls, phot, [row_t0])
    K2, _, _ = solve_constrained(goal, P, lvls, phot, list(rows_c0))
    K3, _, _ = solve_constrained(goal, P, lvls, phot, list(rows_c0) + list(rows_c1))
    lbl = f"{goal} P={P}{' ph' if phot else ''}"
    print(f"{lbl:22s} | {K0:7.4f} | {dt0:+10.4f} | {hi0:+9.2e} | {K1:7.4f} | {K2:9.4f} | {K3:10.4f}", flush=True)
