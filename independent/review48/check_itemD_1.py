"""Item D Part 1:
1. Exact symbolic completeness check of finite_spin/towers in gravsdp.py and gravmin.py.
2. Exact fixed-t and t=0 growth check + massless pole check on NEW A, B, D (and C).
3. Completely independent mpmath verification (2c) of NEW A, B, D, C at levels 1,2,3,5,10,20,30,60,
   including explicit check that J > 2m vanishes identically (finite spin!).
"""
import json, sys, itertools
from fractions import Fraction
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.special import roots_legendre
sys.path.insert(0, "D:/Work/science/veneziano-critical-dimension/multiparticle")
import gravsdp, gravmin

# --- 1. Exact symbolic completeness of finite_spin / towers ---
s, t, u = sp.symbols("s t u")
def frac_s(b): return (lambda x: sp.Integer(1)) if b == 0 else (lambda x: 1/(x+b))

def basis_sym(P):
    r, up = range(P + 1), range(1, P + 1)
    d = (1+s)*(1+t)*(1+u)
    B = [
        ("g2", "G", sp.Integer(1)),
        ("K", "D", 1/(s*(1+s))),
        ("b", "B", 1/(s*t*u)),
        ("h", "H", 1/(s*t*u)),
        ("lam", "H2", 1/(s*(1+s))),
        ("X", "W", 1/(s*t*u)),
        ("mu", "W", ((1 - s*s + 2*s*t*u - (t*u)**2)/d - 1)/(s*t*u)),
        ("y3", "W3", 1/(s*t*u)),
    ]
    sym3 = lambda k, q: q * sum(frac_s(x)(s)*frac_s(y)(t)*frac_s(z)(u) for x,y,z in set(itertools.permutations(k)))
    for k in itertools.combinations_with_replacement(up, 3):
        B.append(("", "G", sym3(k, s*t*u)))
        for a in ("B", "W3"): B.append(("", a, sym3(k, sp.Integer(1))))
    for k in itertools.combinations_with_replacement(r, 3):
        B.append(("", "W4", sym3(k, sp.Integer(1))))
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

print("=== 1. Exact symbolic completeness check of towers() / finite_spin() ===")
for P in (2, 3):
    Bs = basis_sym(P)
    # Build exact symbolic pole-cancellation equations at EVERY level m=1..P and EVERY pole t=-k (k=1..P)
    # for EVERY channel evaluation of EVERY amplitude!
    sym_rows = []
    amps = sorted({a for _, a, _ in Bs})
    for m in range(1, P + 1):
        # g_m(t) = t*u/m * prod_{j=1}^{m-1} ((t+j)/j)^2, u = -m - t
        gm = t * (-m - t) / m
        for j in range(1, m):
            gm *= ((t + j) / j)**2
        # For each amplitude, check all actual channel expressions in gravsdp.py!
        # gggg: -gm*G/(m*t), -gm*G/(m*u), -gm*G/(t*u), -gm*D(m,t,u), -gm*D(t,m,u), -gm*D(u,m,t)
        # gh/hh: gm*(-m*u)*H(t,m,u), gm*t*H2(t,m,u), gm*sqrt(m*t*u)*B(m,t,u) -> poly*(sqrt(tu)),
        #        gm*m*H2(m,t,u), gm*(t*u)*H(m,t,u), gm*m^2*W(m,t,u), gm*W4(m,t,u), gm*u^2*W(u,m,t), gm*(m*t*u)*W3(m,t,u)
        # Note: for spin-1/2 or spin-2 Wigner factors, the required polynomial part is after stripping:
        #   gg_gh: sqrt(tu), gg_hh: tu, forward: u, backward: t, same: u^2, mixed: tu!
        # Let's check BOTH numerator pole cancellation AND divisibility by the Wigner prefactor!
        checks = [
            ("G", lambda q: gm * q.subs({s: m, u: -m-t}) / (m * t)),
            ("G", lambda q: gm * q.subs({s: m, u: -m-t}) / (t * (-m-t))),
            ("D", lambda q: gm * q.subs({s: m, u: -m-t})),
            ("D", lambda q: gm * q.subs({s: t, t: m, u: -m-t})),
            ("B", lambda q: gm * q.subs({s: m, u: -m-t})),  # since sqrt(tu) * B needs gm*B to be polynomial!
            ("H", lambda q: gm * q.subs({s: t, t: m, u: -m-t})),  # forward = gm*(-m*u)*H(t,m,u), strip u -> gm*H(t,m,u)
            ("H", lambda q: gm * q.subs({s: m, u: -m-t})),        # gg_hh = gm*(tu)*H(m,t,u), strip tu -> gm*H(m,t,u)
            ("H2", lambda q: gm * q.subs({s: t, t: m, u: -m-t})), # backward = gm*t*H2(t,m,u), strip t -> gm*H2(t,m,u)
            ("H2", lambda q: gm * q.subs({s: m, u: -m-t})),       # gg_flip = gm*m*H2(m,t,u)
            ("W", lambda q: gm * q.subs({s: m, u: -m-t})),        # flip = gm*m^2*W(m,t,u)
            ("W", lambda q: gm * q.subs({s: -m-t, t: m, u: t})),  # same = gm*u^2*W(u,m,t), strip u^2 -> gm*W(u,m,t)
            ("W3", lambda q: gm * q.subs({s: m, u: -m-t})),       # mixed = gm*(m*tu)*W3(m,t,u), strip tu -> gm*W3(m,t,u)
            ("W4", lambda q: gm * q.subs({s: m, u: -m-t})),
        ]
        for amp, fn in checks:
            # Check residues at t = -k (k = 0..P) AND u = -k (i.e. t = k - m, k = 0..P)!
            poles_t = set(range(-P, P - m + 1))
            for pt in sorted(poles_t):
                # Check both simple pole (t - pt)^1 and double pole (t - pt)^2!
                for order_p in (2, 1):
                    row = []
                    for _, a, q in Bs:
                        if a != amp:
                            row.append(sp.Integer(0))
                        else:
                            expr = sp.cancel(fn(q))
                            # Exact Laurent coeff of (t - pt)^(-order_p) via rational multiplication!
                            num, den = sp.fraction(expr)
                            if den == 1 or sp.Poly(den, t).degree() == 0:
                                row.append(sp.Integer(0))
                            else:
                                # Factor out (t - pt)^k from den
                                p_t = t - pt
                                k_ord = 0
                                d_rem = den
                                while sp.simplify(d_rem.subs(t, pt)) == 0:
                                    d_rem = sp.cancel(d_rem / p_t)
                                    k_ord += 1
                                if k_ord < order_p:
                                    row.append(sp.Integer(0))
                                elif k_ord == order_p:
                                    row.append(sp.nsimplify((num / d_rem).subs(t, pt)))
                                else:
                                    # k_ord > order_p (e.g. k_ord=2, order_p=1): derivative at pt
                                    f_reg = num / d_rem
                                    c = sp.diff(f_reg, t, k_ord - order_p).subs(t, pt) / sp.factorial(k_ord - order_p)
                                    row.append(sp.nsimplify(c))
                    if any(v != 0 for v in row):
                        sym_rows.append(row)
    M_sym = sp.Matrix(sym_rows)
    rank_sym = M_sym.rank()
    B_code = gravsdp.basis(P)
    sp_code = gravsdp.finite_spin(B_code, P)
    rank_code = len(B_code) - sp_code.shape[1]
    # Check if every column of sp_code is in nullspace of M_sym!
    sp_sym = sp.Matrix([[sp.Rational(v) if isinstance(v, (int, np.integer)) else sp.nsimplify(v) for v in row] for row in sp_code])
    prod = M_sym * sp_sym
    max_resid = max(abs(complex(v)) for v in prod) if prod.rows > 0 else 0
    print(f"  gravsdp P={P}: nvars={len(Bs)}, exact_sym_rank={rank_sym}, gravsdp_towers_rank={rank_code}, max|M_sym * space_code|={max_resid}")
    if rank_sym != rank_code or max_resid > 0:
        print("  !!! MISMATCH FOUND between exact symbolic polynomiality and gravsdp.towers() !!!")
        # Find which rows of M_sym are NOT annihilated by sp_code!
        for ri in range(M_sym.rows):
            v = M_sym.row(ri) * sp_sym
            if any(x != 0 for x in v):
                print(f"    violated sym row {ri}: nnz={sum(1 for x in M_sym.row(ri) if x!=0)}")
                break

# Also check gravmin.finite_spin(P) for P=2, 3!
for P in (2, 3):
    G_lbl, D_lbl = gravmin.family(P)
    sp_gm = gravmin.finite_spin(P)
    # Build symbolic check for G and D in gravmin
    gm_rows = []
    for m in range(1, P + 1):
        gm = t * (-m - t) / m
        for j in range(1, m): gm *= ((t + j) / j)**2
        for pt in range(-P, P - m + 1):
            def laurent_neg1(ex_t):
                num, den = sp.fraction(sp.cancel(ex_t))
                if den == 1 or sp.Poly(den, t).degree() == 0: return sp.Integer(0)
                k_ord = 0; d_rem = den
                while sp.simplify(d_rem.subs(t, pt)) == 0:
                    d_rem = sp.cancel(d_rem / (t - pt)); k_ord += 1
                if k_ord == 0: return sp.Integer(0)
                if k_ord == 1: return sp.nsimplify((num / d_rem).subs(t, pt))
                return sp.nsimplify(sp.diff(num / d_rem, t, k_ord - 1).subs(t, pt) / sp.factorial(k_ord - 1))
            row_g, row_d1, row_d2 = [], [], []
            for v in G_lbl:
                ex = s*t*u * sum(frac_s(x)(s)*frac_s(y)(t)*frac_s(z)(u) for x,y,z in set(itertools.permutations(v)))
                row_g.append(laurent_neg1(gm * ex.subs({s: m, u: -m-t}) / (t * (-m-t))))
            for a, b, c in D_lbl:
                ex = frac_s(a)(s) * (frac_s(b)(t)*frac_s(c)(u) + frac_s(c)(t)*frac_s(b)(u))
                row_d1.append(laurent_neg1(gm * ex.subs({s: m, u: -m-t})))
                row_d2.append(laurent_neg1(gm * ex.subs({s: t, t: m, u: -m-t})))
            if any(x != 0 for x in row_g): gm_rows.append(row_g + [0]*len(D_lbl))
            if any(x != 0 for x in row_d1): gm_rows.append([0]*len(G_lbl) + row_d1)
            if any(x != 0 for x in row_d2): gm_rows.append([0]*len(G_lbl) + row_d2)
    M_gm = sp.Matrix(gm_rows)
    rk_gm_sym = M_gm.rank()
    rk_gm_code = (len(G_lbl) + len(D_lbl)) - sp_gm.shape[1]
    err = np.max(np.abs(np.array(M_gm.tolist(), dtype=float) @ sp_gm)) if gm_rows else 0
    print(f"  gravmin P={P}: nvars={len(G_lbl)+len(D_lbl)}, exact_sym_rank={rk_gm_sym}, code_rank={rk_gm_code}, max_err={err:.2e}")

# --- 2. Growth & massless pole check on NEW A, B, D, C ---
print("\n=== 2. Fixed-t and t=0 growth check on CURRENT A, B, C, D ===")
B2s = basis_sym(2)
base = "D:/Work/science/veneziano-critical-dimension/multiparticle/"
for fn in ("gravsdp_A.json", "gravsdp_B.json", "gravsdp_C.json", "gravsdp_D.json"):
    data = json.load(open(base + fn))
    xs = [sp.Rational(v) for v in data["x"]]
    D_ex = sum(xs[i] * ex for i, (_, a, ex) in enumerate(B2s) if a == "D" and xs[i] != 0)
    D_t0 = sp.simplify(D_ex.subs({t: 0, u: -s}))
    lim_ft = sp.simplify(sp.limit(D_ex.subs(u, -s - t), s, sp.oo))
    lim_t0 = sp.limit(D_t0, s, sp.oo)
    # Check W4 at t=0 too
    W4_ex = sum(xs[i] * ex for i, (_, a, ex) in enumerate(B2s) if a == "W4" and xs[i] != 0)
    lim_W4_t0 = sp.limit(W4_ex.subs({t: 0, u: -s}), s, sp.oo) if W4_ex != 0 else 0
    # Check G(1, -1/4, -3/4) (level-1 single-trace residue!)
    G_ex = sum(xs[i] * ex for i, (_, a, ex) in enumerate(B2s) if a == "G" and xs[i] != 0)
    G_lvl1 = sp.simplify(G_ex.subs({s: 1, t: sp.Rational(-1, 4), u: sp.Rational(-3, 4)}))
    print(f"  {fn:15s} (K={data['K']}, X={data['X']}): lim_ft D(s|t,u)={lim_ft}, lim_t0 D(s|0,-s)={lim_t0} ({float(lim_t0):+.5f}), lim_t0 W4={float(lim_W4_t0):+.5f}, G_lvl1={float(G_lvl1):.6f}")
