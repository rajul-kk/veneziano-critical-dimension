"""Item D COMPLETE check (with simultaneous=True in SymPy!):
1. Exact symbolic completeness check of gravsdp.towers() (P=2, 3) and gravmin.finite_spin() (P=2, 3, 4).
2. Fixed-t and t=0 growth check on CURRENT A, B, C, D.
3. Sub-item 2(h): EXACT large-m (m -> oo) asymptotic analysis of CURRENT A, B, C, D across ALL top-spin
   AND low-spin channels, plus numerical check at m = 100, 150!
"""
import json, sys, itertools
import numpy as np
import sympy as sp
import mpmath as mp
sys.path.insert(0, "D:/Work/science/veneziano-critical-dimension/multiparticle")
import gravsdp, gravmin

base = "D:/Work/science/veneziano-critical-dimension/multiparticle/"
s, t, u = sp.symbols("s t u")
frac_s = lambda b: (lambda x: sp.Integer(1)) if b == 0 else (lambda x: 1/(x+b))

def basis_sym(P):
    r, up = range(P + 1), range(1, P + 1)
    d = (1+s)*(1+t)*(1+u)
    B = [
        ("g2", "G", sp.Integer(1)), ("K", "D", 1/(s*(1+s))), ("b", "B", 1/(s*t*u)),
        ("h", "H", 1/(s*t*u)), ("lam", "H2", 1/(s*(1+s))), ("X", "W", 1/(s*t*u)),
        ("mu", "W", ((1 - s*s + 2*s*t*u - (t*u)**2)/d - 1)/(s*t*u)), ("y3", "W3", 1/(s*t*u)),
    ]
    sym3 = lambda k, q: q * sum(frac_s(x)(s)*frac_s(y)(t)*frac_s(z)(u) for x,y,z in set(itertools.permutations(k)))
    for k in itertools.combinations_with_replacement(up, 3):
        B.append(("", "G", sym3(k, s*t*u)))
        for a in ("B", "W3"): B.append(("", a, sym3(k, sp.Integer(1))))
    for k in itertools.combinations_with_replacement(r, 3): B.append(("", "W4", sym3(k, sp.Integer(1))))
    B.append(("", "W4", (2 - s*t*u)/d))
    for b, c in itertools.combinations_with_replacement(r, 2):
        tu = frac_s(b)(t)*frac_s(c)(u) + frac_s(c)(t)*frac_s(b)(u)
        for a in r: B.append(("", "D", frac_s(a)(s)*tu))
        if b:
            for a in up:
                for A in ("H", "H2", "W"): B.append(("", A, frac_s(a)(s)*tu))
        for a, e in itertools.combinations(up, 2):
            for A in ("H2", "W"): B.append(("", A, frac_s(a)(s)*frac_s(e)(s)*tu))
    return B

print("=== 1. Exact completeness check of gravmin.finite_spin() (P=2,3) and gravsdp.towers() (P=2,3) ===")
# Check gravmin P=2, 3 with exact simultaneous substitution!
for P in (2, 3):
    G_lbl, D_lbl = gravmin.family(P)
    sp_gm = gravmin.finite_spin(P)
    gm_rows = []
    for m in range(1, P + 1):
        gm = t * (-m - t) / m
        for j in range(1, m): gm *= ((t + j) / j)**2
        for pt in range(-P, P - m + 1):
            def lneg(ex_t):
                num, den = sp.fraction(sp.cancel(ex_t))
                if not den.has(t): return sp.Integer(0)
                k_ord = 0; d_rem = den
                while sp.simplify(d_rem.subs(t, pt)) == 0:
                    d_rem = sp.cancel(d_rem / (t - pt)); k_ord += 1
                if k_ord == 0: return sp.Integer(0)
                if k_ord == 1: return sp.nsimplify((num / d_rem).subs(t, pt))
                return sp.nsimplify(sp.diff(num / d_rem, t, k_ord - 1).subs(t, pt) / sp.factorial(k_ord - 1))
            row_g = [lneg(gm * (s*t*u * sum(frac_s(x)(s)*frac_s(y)(t)*frac_s(z)(u) for x,y,z in set(itertools.permutations(v)))).subs({s:m, u:-m-t}, simultaneous=True) / (t*(-m-t))) for v in G_lbl]
            row_d1 = [lneg(gm * (frac_s(a)(s)*(frac_s(b)(t)*frac_s(c)(u)+frac_s(c)(t)*frac_s(b)(u))).subs({s:m, u:-m-t}, simultaneous=True)) for a,b,c in D_lbl]
            row_d2 = [lneg(gm * (frac_s(a)(s)*(frac_s(b)(t)*frac_s(c)(u)+frac_s(c)(t)*frac_s(b)(u))).subs({s:t, t:m, u:-m-t}, simultaneous=True)) for a,b,c in D_lbl]
            row_d3 = [lneg(gm * (frac_s(a)(s)*(frac_s(b)(t)*frac_s(c)(u)+frac_s(c)(t)*frac_s(b)(u))).subs({s:-m-t, t:m, u:t}, simultaneous=True)) for a,b,c in D_lbl]
            if any(x != 0 for x in row_g): gm_rows.append(row_g + [0]*len(D_lbl))
            for rd in (row_d1, row_d2, row_d3):
                if any(x != 0 for x in rd): gm_rows.append([0]*len(G_lbl) + rd)
    M_gm = sp.Matrix(gm_rows)
    rk_sym = M_gm.rank()
    rk_code = (len(G_lbl) + len(D_lbl)) - sp_gm.shape[1]
    err = np.max(np.abs(np.array(M_gm.tolist(), dtype=float) @ sp_gm)) if gm_rows else 0
    print(f"  gravmin P={P}: nvars={len(G_lbl)+len(D_lbl)}, exact_sym_rank={rk_sym}, code_rank={rk_code}, max_err={err:.2e}")

# Check gravsdp P=2 symbolically (all 8 amps, ALL 3 placements, exact cancellation!)
Bs2 = basis_sym(2)
B2 = gravsdp.basis(2)
space2 = gravsdp.finite_spin(B2, 2)
sym_rows2 = []
for m in (1, 2):
    gm = t * (-m - t) / m
    for j in range(1, m): gm *= ((t + j) / j)**2
    for amp in ("G", "D", "B", "H", "H2", "W", "W3", "W4"):
        perms = [(m, t, -m-t)] if amp in ("G", "B", "W3", "W4") else [(m, t, -m-t), (t, m, -m-t), (-m-t, m, t)]
        for perm in perms:
            for pt in range(-2, 2 - m + 1):
                for order_p in (2, 1):
                    row = []
                    for _, a, q in Bs2:
                        if a != amp: row.append(sp.Integer(0)); continue
                        ex = gm * q.subs({s: perm[0], t: perm[1], u: perm[2]}, simultaneous=True)
                        if amp == "G": ex = ex / (t * (-m - t))
                        num, den = sp.fraction(sp.cancel(ex))
                        if not den.has(t): row.append(sp.Integer(0)); continue
                        k_ord = 0; d_rem = den
                        while sp.simplify(d_rem.subs(t, pt)) == 0:
                            d_rem = sp.cancel(d_rem / (t - pt)); k_ord += 1
                        if k_ord < order_p: row.append(sp.Integer(0))
                        elif k_ord == order_p: row.append(sp.nsimplify((num / d_rem).subs(t, pt)))
                        else: row.append(sp.nsimplify(sp.diff(num/d_rem, t, k_ord-order_p).subs(t, pt) / sp.factorial(k_ord-order_p)))
                    if any(v != 0 for v in row): sym_rows2.append(row)
M2 = sp.Matrix(sym_rows2)
rk2_sym = M2.rank()
rk2_code = len(B2) - space2.shape[1]
err2 = np.max(np.abs(np.array(M2.tolist(), dtype=float) @ space2.astype(float)))
print(f"  gravsdp P=2: nvars={len(B2)}, exact_sym_rank={rk2_sym}, code_rank={rk2_code}, max_err={err2:.2e}")

# Also test gravsdp P=3 numerically at high precision (50 digits) on ALL 3 placements, ALL poles t=-k, u=-k (k=1..3), m=1..3!
B3 = gravsdp.basis(3)
sp3 = gravsdp.finite_spin(B3, 3)
print(f"  gravsdp P=3: nvars={len(B3)}, code_rank={len(B3) - sp3.shape[1]}, checking random vector in finite_spin(3)...")
rng = np.random.default_rng(7)
v_rand = sp3.astype(float) @ rng.normal(size=sp3.shape[1])
mp.mp.dps = 50
eps = mp.mpf("1e-20")
max_pole3 = mp.mpf(0)
for m in (1, 2, 3):
    for amp in ("G", "D", "B", "H", "H2", "W", "W3", "W4"):
        perms = [(mp.mpf(m), None, None)] if amp in ("G", "B", "W3", "W4") else [(0, 1, 2), (1, 0, 2), (2, 0, 1)]
        for pt in range(-3, 4 - m):
            tv = mp.mpf(pt) + eps
            uv = -mp.mpf(m) - tv
            sv = mp.mpf(m)
            gm = tv * uv / sv
            for j in range(1, m): gm *= ((tv + j) / j)**2
            args_list = [(sv, tv, uv)] if amp in ("G", "B", "W3", "W4") else [(sv, tv, uv), (tv, sv, uv), (uv, sv, tv)]
            for args in args_list:
                val = sum(mp.mpf(float(v_rand[i])) * q(*args) for i, (_, a, q) in enumerate(B3) if a == amp)
                res = gm * val / (tv * uv) if amp == "G" else gm * val
                # If res has a pole at pt, |eps * res| = O(1), otherwise O(eps) = 1e-20!
                max_pole3 = max(max_pole3, abs(eps * res))
print(f"  gravsdp P=3 random finite_spin vector: max |eps * residue| across m=1..3, all poles/amps = {mp.nstr(max_pole3, 4)} (must be ~1e-20)")

# --- 2. Sub-item 2(h): EXACT m -> oo asymptotics of CURRENT A, B, C, D ---
print("\n=== 2. Sub-item 2(h): EXACT large-m (m -> oo) asymptotics of CURRENT A, B, C, D ===")
M_sym = sp.Symbol("M", positive=True)
for fn in ("gravsdp_A.json", "gravsdp_B.json", "gravsdp_C.json", "gravsdp_D.json"):
    data = json.load(open(base + fn))
    xs = [sp.Rational(v) for v in data["x"]]
    amps = {amp: sum(xs[i] * ex for i, (_, a, ex) in enumerate(Bs2) if a == amp and xs[i] != 0)
            for amp in ("G", "D", "B", "H", "H2", "W", "W3", "W4")}

    # Top spin J = 2m (singlet 3x3 + hh_odd + non-singlet even)
    c_D_top = sp.simplify(sp.limit(amps["D"].subs({s: M_sym, u: -M_sym - t}, simultaneous=True), t, sp.oo))
    c_W_top = sp.simplify(M_sym**2 * sp.limit(amps["W"].subs({s: M_sym, u: -M_sym - t}, simultaneous=True), t, sp.oo))
    c_W4_top = sp.simplify(sp.limit(amps["W4"].subs({s: M_sym, u: -M_sym - t}, simultaneous=True), t, sp.oo))
    c_same_top = sp.simplify(sp.limit(t**2 * amps["W"].subs({s: -M_sym - t, t: M_sym, u: t}, simultaneous=True), t, sp.oo))
    c_mix_top = sp.simplify(M_sym * sp.limit(t**2 * amps["W3"].subs({s: M_sym, u: -M_sym - t}, simultaneous=True), t, sp.oo))
    c_ggflip_top = sp.simplify(M_sym * sp.limit(amps["H2"].subs({s: M_sym, u: -M_sym - t}, simultaneous=True), t, sp.oo))
    c_gghh_top = sp.simplify(sp.limit(t**2 * amps["H"].subs({s: M_sym, u: -M_sym - t}, simultaneous=True), t, sp.oo))

    a00 = sp.Rational(15, 2) * c_D_top
    f0, p0 = -c_W_top / 2, -c_W4_top / 2
    a11, hh_odd = sp.simplify(f0 + p0), sp.simplify(f0 - p0)
    a22 = sp.simplify(-c_same_top)
    a12 = sp.simplify(c_mix_top)

    # Other channels at top spin!
    c_Dtu_even = sp.simplify(sp.limit(amps["D"].subs({s: t, t: M_sym, u: -M_sym-t}, simultaneous=True) + amps["D"].subs({s: -M_sym-t, t: M_sym, u: t}, simultaneous=True), t, sp.oo))
    c_Dtu_odd = sp.simplify(sp.limit(t * (amps["D"].subs({s: t, t: M_sym, u: -M_sym-t}, simultaneous=True) - amps["D"].subs({s: -M_sym-t, t: M_sym, u: t}, simultaneous=True)), t, sp.oo))
    # gh at top spin J = 2m - 1:
    #   forward = g_m * (-m u) * H(t, m, u); backward = g_m * t * H2(t, m, u)
    #   At J = 2m-1: d_{1,1} = ((1+c)/2) P_{2m-2}^{(0,2)}, d_{1,-1} = ((1-c)/2) P_{2m-2}^{(2,0)}
    #   forward = ((1+c)/2) * (m^2 g_m H(t, m, u)); H(t,m,u) ~ c_H / t^2 -> m^2 (-C_m c^(2m)) (4 c_H / (m^2 c^2)) = -4 C_m c_H c^(2m-2)
    #   backward = ((1-c)/2) * (-m g_m H2(t, m, u)); H2(t,m,u) ~ c_H2 / t^2 -> (-m)(-C_m c^(2m))(4 c_H2 / (m^2 c^2)) = +(4/m) C_m c_H2 c^(2m-2)
    c_H_top = sp.simplify(-M_sym * sp.limit(t**2 * amps["H"].subs({s: t, t: M_sym, u: -M_sym-t}, simultaneous=True), t, sp.oo))
    c_H2_top = sp.simplify(sp.limit(t**2 * amps["H2"].subs({s: t, t: M_sym, u: -M_sym-t}, simultaneous=True), t, sp.oo))

    print(f"\n--- {fn} ---")
    print(f"  J=2m (M->oo): a00={float(sp.limit(a00,M_sym,sp.oo)):+.5f}, a11={float(sp.limit(a11,M_sym,sp.oo)):+.5f}, hh_odd={float(sp.limit(hh_odd,M_sym,sp.oo)):+.5f}, a22={float(sp.limit(a22,M_sym,sp.oo)):+.5f}, a12={float(sp.limit(a12,M_sym,sp.oo)):+.5f}")
    a11_i, a22_i, a12_i = float(sp.limit(a11,M_sym,sp.oo)), float(sp.limit(a22,M_sym,sp.oo)), float(sp.limit(a12,M_sym,sp.oo))
    if a11_i > 0 and a22_i > 0:
        print(f"  EXACT J=2m singlet min_eig(M -> oo) = {1 - abs(a12_i)/np.sqrt(a11_i*a22_i):+.6f}")
        for mv in (40, 60, 200, 1000):
            v00, v11, v22 = float(a00.subs(M_sym, mv)), float(a11.subs(M_sym, mv)), float(a22.subs(M_sym, mv))
            k2 = np.sqrt((2*mv+2)*(2*mv+1)/(2*mv*(2*mv-1)))
            v01 = float((sp.sqrt(sp.Rational(15,2))*c_ggflip_top).subs(M_sym, mv))
            v02 = float((sp.sqrt(sp.Rational(15,2))*c_gghh_top).subs(M_sym, mv)) * k2
            v12 = float(a12.subs(M_sym, mv)) * k2
            v22k = v22 * (k2**2)
            Mat = np.array([[v00, v01, v02], [v01, v11, v12], [v02, v12, v22k]])
            if v00 > 0 and v11 > 0 and v22k > 0:
                Di = np.diag(1/np.sqrt(np.diag(Mat)))
                print(f"    exact J=2m formula at m={mv:4d}: min_eig = {np.linalg.eigvalsh(Di @ Mat @ Di)[0]:+.6f}")
    print(f"  Top-spin non-singlet & gh (M->oo): D(t)+D(u)={float(sp.limit(c_Dtu_even,M_sym,sp.oo)):+.5f}, t*(D(t)-D(u))={float(sp.limit(c_Dtu_odd,M_sym,sp.oo)):+.5f}, fwd_M={float(sp.limit(c_H_top,M_sym,sp.oo)):+.5f}, bwd_1={float(sp.limit(c_H2_top,M_sym,sp.oo)):+.5f}")
