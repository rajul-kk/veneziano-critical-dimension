"""Sub-item 2(h): Analyze all-levels positivity (or failure) for CURRENT A, B, C, D!
1. Check Certificate C at levels 1..30, 40, 60 AND check if C's deformation (D_C - 0.9 D_het) or (D_C - D_het) is positive!
2. Check Certificate A, B, D across ALL spins (including intermediate spins) up to m = 80 and test subleading J = 2m - 2, 2m - 3, 2m - 4 as m -> oo!
"""
import json, sys
import numpy as np
import mpmath as mp
import sympy as sp
from scipy.special import roots_legendre
sys.path.insert(0, "D:/Work/science/veneziano-critical-dimension/independent/review48")
from check_itemD_2 import verify_level_mp, build_basis_indep, jacobi_seq, SU4_CHANNELS

base = "D:/Work/science/veneziano-critical-dimension/multiparticle/"

# 1. Check Certificate C at m = 30, 40, 60 AND check C's exact difference from heterotic!
print("=== 1. Certificate C high-level check & exact difference from heterotic ===")
for m in (25, 40, 60):
    (low, where), hiJ = verify_level_mp(base + "gravsdp_C.json", m, digits=75)
    print(f"  C m={m:2d}: min_eig = {mp.nstr(low, 6):>12s} at {where}")

# Check exact positivity of D_C(s,t,u) - 9/10 D_het(s,t,u) (i.e. delta_D) vs D_C - D_het!
# Recall for C: M_singlet(C) = M_het + diag(Delta_gg_sng, (1/9)*M_het_hh)!
# For M_singlet(C) >= 0, since M_het >= 0 and at J=2m M_het has rank 1,
# adding (1/9) M_het_hh scales the hh block by 10/9, so we need M_gg_sng(C) >= (9/10) M_gg_sng(het)!
# Wait: M_gg_sng(C) - (9/10) M_gg_sng(het) = (1/10) M_gg_sng(single_trace) + (1/10) (Delta D contribution)!
# Let's check the minimum partial wave of (Delta D - D_het) in EVERY SU(4) colour channel at m = 1..15!
print("\n  Checking C's gggg channels: (M_gg(C) - M_gg(het)) and (M_gg(C) - 0.9*M_gg(het)) at m=1..12:")
B2 = build_basis_indep(2)
xC = [mp.mpf(v.split("/")[0])/mp.mpf(v.split("/")[1]) if "/" in v else mp.mpf(v) for v in json.load(open(base + "gravsdp_C.json"))["x"]]
# Heterotic in basis(2): named entries = 1 plus last W4 = 1
xH = [mp.mpf(1) if n else mp.mpf(0) for n, _, _ in B2]
last_w4 = max(i for i, (_, a, _) in enumerate(B2) if a == "W4")
xH[last_w4] = mp.mpf(1)
xDiff = [c - h for c, h in zip(xC, xH)]  # nonzero ONLY in D!

mp.mp.dps = 40
for m in (1, 2, 3, 5, 10, 20):
    nodes = 2*m + 10
    c = np.array([mp.mpf(v) for v in roots_legendre(nodes)[0]])
    for _ in range(4):
        p = jacobi_seq(nodes, 0, 0, c); dp = nodes*(p[-2] - c*p[-1])/(1 - c*c); c = c - p[-1]/dp
    p = jacobi_seq(nodes, 0, 0, c); dp = nodes*(p[-2] - c*p[-1])/(1 - c*c); wt = 2/((1 - c*c)*dp*dp)
    s = mp.mpf(m); t = m*(c - 1)/2; u = -s - t
    g = t*u/m
    for k in range(1, m): g = g * ((t+k)/k)**2
    def F_d(xv, a, *arg):
        return sum(cv * fn(*arg) for cv, (_, am, fn) in zip(xv, B2) if am == a and cv != 0)
    # Check partial waves of -g * (D_C - D_het) in D(s|t,u) and D(t|s,u)
    d_s = -g * F_d(xDiff, "D", s, t, u)
    d_t = -g * F_d(xDiff, "D", t, s, u)
    d_u = -g * F_d(xDiff, "D", u, s, t)
    j00 = jacobi_seq(2*m, 0, 0, c)
    # Check singlet (15 d_s + d_t + d_u), non-singlet even (d_t + d_u), non-singlet odd (d_t - d_u)
    min_sng = min(((15*d_s + d_t + d_u)*wt) @ j00[J] for J in range(0, 2*m+1, 2))
    min_ev  = min(((d_t + d_u)*wt) @ j00[J] for J in range(0, 2*m+1, 2))
    min_od  = min(((d_t - d_u)*wt) @ j00[J] for J in range(1, 2*m, 2))
    # Also check D_C - 0.9*D_het (purely the (1-K)*Delta_D term!)
    xDelta = [c - mp.mpf(9)/10 * h if a == "D" else mp.mpf(0) for c, h, (_, a, _) in zip(xC, xH, B2)]
    dd_s = -g * F_d(xDelta, "D", s, t, u)
    dd_t = -g * F_d(xDelta, "D", t, s, u)
    dd_u = -g * F_d(xDelta, "D", u, s, t)
    min_dd_sng = min(((15*dd_s + dd_t + dd_u)*wt) @ j00[J] for J in range(0, 2*m+1, 2))
    min_dd_ev  = min(((dd_t + dd_u)*wt) @ j00[J] for J in range(0, 2*m+1, 2))
    min_dd_od  = min(((dd_t - dd_u)*wt) @ j00[J] for J in range(1, 2*m, 2))
    print(f"  m={m:2d}: Delta(C-het) min [sng={mp.nstr(min_sng,3)}, ev={mp.nstr(min_ev,3)}, od={mp.nstr(min_od,3)}] | DeltaD min [sng={mp.nstr(min_dd_sng,3)}, ev={mp.nstr(min_dd_ev,3)}, od={mp.nstr(min_dd_od,3)}]")

# 2. Check A, B, D at m = 80 (90 digits) to see if ANY intermediate spin drops!
print("\n=== 2. Checking A, B, D at m = 80 (85 digits) ===")
for name in ("gravsdp_A.json", "gravsdp_B.json", "gravsdp_D.json"):
    (low, where), hiJ = verify_level_mp(base + name, 80, digits=85)
    print(f"  {name} m=80: min_eig = {mp.nstr(low, 6):>10s} at {where} | max(J>2m)={mp.nstr(hiJ,3)}", flush=True)
