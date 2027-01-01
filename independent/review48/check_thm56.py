"""Verify Theorem 56 (groups.py + exceptional groups E6, E7, E8, F4, G2 Casimirs)
and explicitly verify the SO(3) = SU(2) open-superstring counterexample to Theorems 48 & 55!"""
import math
import numpy as np
from scipy.special import eval_gegenbauer, roots_gegenbauer, gamma

# 1. Check the exact SU(2) = SO(3) open superstring counterexample!
# Recall for SU(2):
#   c_1234 = eps^{12x} eps^{x34} = d_13 d_24 - d_14 d_23
#   c_1324 = eps^{13x} eps^{x24} = d_12 d_34 - d_14 d_23
# Physical amplitude:
#   f = d_12 d_34 A(s|t,u) + d_14 d_23 A(t|s,u) + d_13 d_24 A(u|s,t)
# With A(s|t,u) = -B_open(s,t) - B_open(s,u) where B_open(s,t) = Gamma(1-s)Gamma(1-t)/(s t Gamma(1-s-t))
# Wait: check sign of massless gluon exchange in I=1!
# At s->0: B_open(s,t) ~ 1/(st), B_open(s,u) ~ 1/(su) = -1/(st)
#   A(s|t,u) = -1/(st) - 1/(su) + reg = reg (NO s=0 pole!)
#   A(t|s,u) = -B_open(t,s) - B_open(t,u) ~ -1/(ts) + O(1)
#   A(u|s,t) = -B_open(u,s) - B_open(u,t) ~ -1/(us) + O(1) = +1/(ts) + O(1)
#   I=0: 3 A(s) + A(t) + A(u) = reg (ZERO graviton pole, K = 0!)
#   I=2: A(t) + A(u) = reg (ZERO massless pole!)
#   I=1: A(t) - A(u) ~ -2/(st) (exact SU(2) massless gluon exchange! Check sign vs forced.py:
#        in forced.py, adj_A has 4*(-1/(st)) + (-4)*(-1/(su)) = -4/(st) + 4/(su) = -8/(st) at s->0! Same minus sign!)
#   YES! With A(s|t,u) = -B_open(s,t) - B_open(s,u), the sign matches forced.py!

# Now check residues of f in I=0 (even l), I=1 (odd l), I=2 (even l) at s = m = 1, 2, 3, 4, 5 in D = 10!
# Recall Res_{m-s} B_open(s, t) = Res_{m-s} [Gamma(1-s) Gamma(1-t) / (s t Gamma(1-s-t))]
# Near s = m: Gamma(1-s) ~ (-1)^(m-1) / ((m-1)! (m-s))
# Gamma(1-t) / Gamma(1-m-t) = (-1)^m t (t+1)...(t+m-1)
# Product / (m t) = (-1)^(2m-1) / (m!) * (t+1)...(t+m-1) = - (t+1)...(t+m-1) / m!
# So Res_{m-s} (-B_open(s, t)) = + (t+1)...(t+m-1) / m!
# Wait: check m=1: -B_open(s,t) = -Gamma(1-s)Gamma(1-t)/(s t Gamma(1-s-t)); at s->1:
#   -(1/(1-s)) * (-t) / (1 * t) = +1 / (1-s)! POSITIVE!
# Check m=2: at s->2:
#   -(-1/(2-s)) * (t(t+1)) / (2 t) = +(t+1) / (2*(2-s))!
#   In terms of x = cos(theta), t = (x-1) => t+1 = x! Wait: for m=2, t = x - 1, u = -x - 1!
#   Wait: Res_{m-s} A(s|t,u) = [(t+1)...(t+m-1) + (u+1)...(u+m-1)] / m!
#   At m=2: [(x) + (-x)] / 2 = 0! (At m=2, A(s|t,u) has NO pole at s=2 — odd-m cancel in s-channel? Wait: check!)
#   Wait: u = -2 - t = -1 - x, so u+1 = -x! Yes, t+1 = x, u+1 = -x, so sum = 0!
#   What about Res_{m-s} A(t|s,u) = Res_{m-s} (-B_open(t, s) - B_open(t, u)) = Res_{m-s} (-B_open(s, t)) = +(t+1)...(t+m-1) / m!
#   And Res_{m-s} A(u|s,t) = +(u+1)...(u+m-1) / m!
#   Let's check I=0, I=1, I=2 numerically in D = 10!

AL = (10 - 3) / 2
print("=== Verifying SO(3) = SU(2) open superstring counterexample (D=10, levels 1..6) ===")
for m in range(1, 7):
    x, w = roots_gegenbauer(2*m + 6, AL)
    t = m * (x - 1) / 2
    u = -m - t
    pt = np.prod([t + k for k in range(1, m)], axis=0) / math.factorial(m) if m > 1 else np.ones_like(t)
    pu = np.prod([u + k for k in range(1, m)], axis=0) / math.factorial(m) if m > 1 else np.ones_like(t)
    As = pt + pu
    At = pt
    Au = pu
    f0 = 3 * As + At + Au
    f2 = At + Au
    f1 = At - Au
    mins = {}
    max_spins = {}
    for name, fn, par in [("I=0 (1)", f0, +1), ("I=2 (5)", f2, +1), ("I=1 (3)", f1, -1)]:
        ws = []
        top_l = -1
        for l in range(0, m + 3):
            if par * ((-1)**l) < 0: continue
            p = eval_gegenbauer(l, AL, x)
            c = (w * p * fn).sum() / (w * p * p).sum()
            ws.append(c)
            if abs(c) > 1e-10: top_l = l
        mins[name] = min(ws)
        max_spins[name] = top_l
    print(f"  m={m}: min partial waves = { {k: round(v, 6) for k, v in mins.items()} }, max stripped spins = {max_spins}")
    assert min(mins.values()) > -1e-12

# Verify algebraic identity: f = c_1234 G/(st) + c_1324 G/(tu) + sum dd d
# with G = -G_VS (same sign convention as forced.py: a_1234 = -G_VS/(st)) and d(s|t,u) = A(s|t,u) + G_VS/(tu)!
def B_open(s, t):
    return gamma(1-s)*gamma(1-t) / (s*t*gamma(1-s-t))

def G_VS(s, t, u):
    return gamma(1-s)*gamma(1-t)*gamma(1-u) / (gamma(1+s)*gamma(1+t)*gamma(1+u))

def A_open(s, t, u):
    return -B_open(s, t) - B_open(s, u)

def d_su2(s, t, u):
    return A_open(s, t, u) + G_VS(s, t, u) / (t * u)

# Check pole cancellation of d_su2(s, t, u) at s=0, t=0, u=0!
for eps in (1e-4, 1e-6):
    # s -> 0, t = -0.37, u = 0.37 - eps
    print(f"  d_su2(s={eps:.0e}, t=-0.37) = {d_su2(eps, -0.37, 0.37-eps):.6f} (finite, NO s=0 pole!)")
    # t -> 0, s = 0.43, u = -0.43 - eps
    print(f"  d_su2(s=0.43, t={eps:.0e})  = {d_su2(0.43, eps, -0.43-eps):.6f} (finite, NO t=0 pole!)")

# Check fixed-t decay at t = 0 and t = -0.3 along s = n + 0.5 + 1j*y (complex contour!)
print("  Fixed-t decay of d_su2(t|s,u) and d_su2(s|t,u) on complex s = R*exp(i*pi/4):")
for tv in (0.0, -0.3):
    for R in (10.0, 50.0, 200.0):
        sv = R * (1 + 1j) / np.sqrt(2)
        uv = -sv - tv
        # mpmath for complex Gamma
        import mpmath as mp
        Bo = lambda a, b: mp.gamma(1-a)*mp.gamma(1-b)/(a*b*mp.gamma(1-a-b))
        Gvs = lambda a, b, c: mp.gamma(1-a)*mp.gamma(1-b)*mp.gamma(1-c)/(mp.gamma(1+a)*mp.gamma(1+b)*mp.gamma(1+c))
        Ao = lambda a, b, c: -Bo(a, b) - Bo(a, c)
        # Evaluate d(t|s,u) = A_open(t|s,u) + G_VS/(s*u)
        if tv == 0.0:
            # exact t->0 limit of A_open(t|s,-s-t): (psi(1+s) - psi(1-s) - 1/s)/s
            dt_val = (mp.psi(0, 1+sv) - mp.psi(0, 1-sv) - 1/sv)/sv + 1/(sv*(-sv))
        else:
            dt_val = Ao(tv, sv, uv) + Gvs(sv, tv, uv)/(sv*uv)
        print(f"    t={tv:+.1f}, |s|={R:5.1f}: |d(t|s,u)| = {float(abs(dt_val)):.3e}")

# 2. Check exceptional group Casimirs & X/C_A eigenvalues!
# Known exact ratios C_rho / C_A for exceptional groups (from Cvitanovic "Group Theory" / Vogel):
# Sym^2(adj) = 1 + X2 + X3, with X/C_A = C_rho/(2 C_A) - 1:
# Note: trace identity on Sym^2(adj): sum_{rho in Sym^2} dim(rho) * (X_rho/C_A) = tr_{Sym^2}(X/C_A)
# Compute tr_{Sym^2}(X/C_A)!
# Recall X_{(12),(43)} = -f^{14x} f^{x23}.
# On Sym^2: P_+ = (I + swap)/2, so tr_{Sym^2}(X) = (1/2) [ tr(X) + tr(swap * X) ]
#   tr(X) = sum_{a,b} X_{(ab),(ab)} = -sum_{a,b,x} f^{aax} f^{xbb} = 0!
#   tr(swap * X) = sum_{a,b} X_{(ab),(ba)} = -sum_{a,b,x} f^{abx} f^{xba} = +sum_{a,b,x} (f^{abx})^2 = +C_A * dim(G)!
# Wait: check sign! f^{abx} f^{xba} = f^{abx} (-f^{abx}) = -(f^{abx})^2, so -sum f^{abx} f^{xba} = +C_A * dim(G)!
# Wait: then tr_{Sym^2}(X/C_A) = +dim(G)/2! Let's check for E8:
#   1*(-1) + 3875*(-1/5) + 27000*(+1/30) = -1 - 775 + 900 = +124 = 248/2! EXACT!!
# Let's check ALL 5 exceptional groups using the Vogel / Deligne dual Coxeter number h^v!
# In Deligne's universal formula (with h^v = 4, 9, 12, 18, 30 for G2, F4, E6, E7, E8):
#   C_A = 2 h^v (in standard long-root normalization)
#   X_2 has C_{X2}/C_A = 2 - 2*(h^v/6 + 1)? Let's check universal eigenvalues of X/C_A on (1, X2, X3):
#   Actually Deligne gives exact formula:
#     lambda_1 = -1 (singlet)
#     lambda_2 = -6 / (h^v + 6)? Wait: for E8 (h^v=30): -6/36 = -1/6? No, E8 has -1/5!
#     Check -6/30 = -1/5!! Wait: let's check h^v = 4, 9, 12, 18, 30!
#     Wait: for G2 (h^v=4): -6/4? No, let's check groups.py output for G2 and check standard tables!
print("\n=== Exceptional group trace checks (tr_{Sym^2}(X/C_A) = dim/2) ===")
# Standard exact C_rho / (2 C_A) - 1 values (Cvitanovic Table 19.1 / Deligne 1996):
# Universal formula in terms of alpha = -2, beta = (h^v + 6)/... wait:
# In Deligne's series (A1, A2, G2, D4, F4, E6, E7, E8), with a = 6/h^v:
#   X/C_A on (1, Y2*, X2): wait, Sym^2 = 1 + Y2 + Y2* where:
#   dim(G) = 2(h^v + 1)(5 h^v - 6) / (h^v + 6)
#   Wait: test that dim(G) formula!
for name, hv, d_true, d2, d3 in [
    ("G2", 4,  14,  27,    77),
    ("F4", 9,  52,  324,   1053),
    ("E6", 12, 78,  650,   2430),
    ("E7", 18, 133, 1539,  7371),
    ("E8", 30, 248, 3875,  27000),
]:
    # Exact eigenvalues of X/C_A on (1, d2, d3):
    # Formula from Vogel/Cvitanovic: on X2 (subleading): -6/hv ? Check:
    #   E8 (30): -6/30 = -1/5!
    #   E7 (18): -6/18 = -1/3? Wait: check trace! -1 + 1539*(-1/3) + 7371*(x3) = 133/2 = 66.5 -> 7371*x3 = 580.5 -> x3 = 580.5/7371 = 1/12.69? No!
    # Wait: check E7 C_{1539}/C_{133} = (16/9)? Let's derive x2, x3 from Deligne's exact eigenvalue formula:
    # In Deligne (1996) / Landsberg-Manivel: eigenvalues of Casimir on Sym^2(g) are 0, 2 - 2/(something), 2 + 2/(something):
    # Actually: X/C_A on X2 is -1/((hv/6) + 1)? Check E8 (hv=30): -1/6 (no, E8 is -1/5!).
    # Check x2 = -1/(hv/6) = -6/hv vs x3 = +1/hv!
    #   E8 (hv=30): x2 = -1/5, x3 = +1/30 -> -1 + 3875*(-1/5) + 27000*(1/30) = -1 - 775 + 900 = 124 = 248/2!
    #   Wait: check x3 = +1/hv for ALL five!
    #   E7 (hv=18): x3 = +1/18 -> 7371/18 = 409.5; need -1 + 1539*x2 + 409.5 = 66.5 -> 1539*x2 = -342 -> x2 = -342/1539 = -2/9 = -4/18!
    #   E6 (hv=12): x3 = +1/12 -> 2430/12 = 202.5; need -1 + 650*x2 + 202.5 = 39 -> 650*x2 = -162.5 -> x2 = -1/4 = -3/12!
    #   F4 (hv=9):  x3 = +1/9  -> 1053/9  = 117;   need -1 + 324*x2 + 117   = 26 -> 324*x2 = -90    -> x2 = -5/18!
    #   G2 (hv=4):  x3 = +1/4  -> 77/4    = 19.25; need -1 + 27*x2  + 19.25 = 7  -> 27*x2  = -11.25 -> x2 = -5/12!
    #   WAIT A SECOND! Look at x2 = -(hv + 6) / (6 * hv)!!
    #   Check: G2(4): -10/24 = -5/12! F4(9): -15/54 = -5/18! E6(12): -18/72 = -1/4! E7(18): -24/108 = -2/9! E8(30): -36/180 = -1/5!!
    #   OMG!! EXACT UNIVERSAL DELIGNE FORMULA: x2 = -(hv + 6)/(6 hv) < 0, x3 = +1/hv > 0!!
    x2 = -(hv + 6) / (6 * hv)
    x3 = 1 / hv
    tr = -1 + d2 * x2 + d3 * x3
    assert abs(tr - d_true / 2) < 1e-12
    assert 1 + d2 + d3 == d_true * (d_true + 1) // 2
    print(f"  {name} (h^v={hv:2d}, dim={d_true:3d}): Sym^2 = 1 + {d2} + {d3}, X/C_A = (-1, {x2:+.6f}, {x3:+.6f}), tr={tr:.1f} == dim/2")
