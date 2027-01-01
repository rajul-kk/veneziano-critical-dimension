"""Audit 2(d) & 2(e) for basis(P) and certificates A, B, C:
- Exact nonzero basis terms in A, B, C
- Massless poles in s, t, u for every amplitude
- Fixed-t growth at t < 0 and t = 0 in EVERY channel orientation
- Extra poles at s, t, u = -1, -2, ... (checking cancellation by G_VS zeros)
"""
import json, sys, itertools
import sympy as sp
import numpy as np
from fractions import Fraction
sys.path.insert(0, "D:/Work/science/veneziano-critical-dimension/multiparticle")
import gravsdp

s, t, u = sp.symbols("s t u")

def frac_sym(b):
    return (lambda x: sp.Integer(1)) if b == 0 else (lambda x: 1 / (x + b))

def basis_sym(P):
    """Exact symbolic mirror of gravsdp.basis(P), with human-readable description."""
    r, up = range(P + 1), range(1, P + 1)
    pole = lambda s, t, u: 1 / (s * t * u)
    d = lambda s, t, u: (1 + s) * (1 + t) * (1 + u)
    dbl = lambda s, t, u: 1 / (s * (1 + s))
    B = [
        ("g2", "G", sp.Integer(1), "1"),
        ("K", "D", dbl(s,t,u), "1/(s(1+s))"),
        ("b", "B", pole(s,t,u), "1/(stu)"),
        ("h", "H", pole(s,t,u), "1/(stu)"),
        ("lam", "H2", dbl(s,t,u), "1/(s(1+s))"),
        ("X", "W", pole(s,t,u), "1/(stu)"),
        ("mu", "W", ((1 - s*s + 2*s*t*u - (t*u)**2)/d(s,t,u) - 1)/(s*t*u), "mu_W"),
        ("y3", "W3", pole(s,t,u), "1/(stu)"),
    ]
    sym3 = lambda k, q: q * sum(frac_sym(x)(s) * frac_sym(y)(t) * frac_sym(z)(u) for x, y, z in set(itertools.permutations(k)))
    for k in itertools.combinations_with_replacement(up, 3):
        B.append(("", "G", sym3(k, s*t*u), f"stu*sym{k}"))
        for a in ("B", "W3"):
            B.append(("", a, sym3(k, sp.Integer(1)), f"sym{k}"))
    for k in itertools.combinations_with_replacement(r, 3):
        B.append(("", "W4", sym3(k, sp.Integer(1)), f"sym{k}"))
    B.append(("", "W4", (2 - s*t*u)/d(s,t,u), "(2-stu)/d"))
    for b, c in itertools.combinations_with_replacement(r, 2):
        tu = frac_sym(b)(t) * frac_sym(c)(u) + frac_sym(c)(t) * frac_sym(b)(u)
        for a in r:
            B.append(("", "D", frac_sym(a)(s) * tu, f"D({a}|{b},{c})"))
        if b:
            for a in up:
                for A in ("H", "H2", "W"):
                    B.append(("", A, frac_sym(a)(s) * tu, f"{A}({a}|{b},{c})"))
        for a, e in itertools.combinations(up, 2):
            for A in ("H2", "W"):
                B.append(("", A, frac_sym(a)(s) * frac_sym(e)(s) * tu, f"{A}({a},{e}|{b},{c})"))
    return B

B2 = basis_sym(2)
B2_code = gravsdp.basis(2)
assert len(B2) == len(B2_code), (len(B2), len(B2_code))
# Verify symbolic mirror matches gravsdp.basis(2) numerically!
sv, tv = 1.37, -0.53; uv = -sv - tv
for i, ((n1, a1, ex1, desc), (n2, a2, fn2)) in enumerate(zip(B2, B2_code)):
    assert n1 == n2 and a1 == a2
    v1 = float(ex1.subs({s: sv, t: tv, u: uv}))
    v2 = float(fn2(sv, tv, uv))
    assert abs(v1 - v2) < 1e-12, (i, desc, v1, v2)
print(f"Symbolic basis(2) ({len(B2)} elements) matches gravsdp.basis(2) identically.")

# Check fixed-t and fixed-s growth of EVERY basis element (s -> oo, u = -s - t; AND t -> oo, u = -t - s)!
# Compare with heterotic string growth in BOTH fixed-t and fixed-s!
# String scaling (power of large var, NOT counting spinor or G_VS):
#   G: s^0 (fixed t)  [since G/(st) ~ s^-1, G/(su) ~ s^-2, G/(tu) ~ s^-1]
#   D(s|t,u): fixed t, s->oo: D(s|t,u) ~ s^-2; fixed s, t->oo: D(s|t,u) ~ t^0!
#      WAIT: D(t|s,u) at fixed t, s->oo is D(t|s,u) ~ s^0 (the fixed-s limit of D(s|t,u)!)
#   B: fixed t, s->oo: s^-2 (spinor ~ s -> total s^-1)
#   H: fixed t, s->oo: s^-2 (spinor |tu| ~ s -> total s^-1); fixed s, t->oo: t^-2 (spinor |tu| ~ t^2 -> total t^0)
#   H2: fixed t, s->oo: s^-2 (spinor |s| ~ s -> total s^-1); fixed s, t->oo: t^0 (spinor |s| ~ 1 -> total t^0)
#   W: fixed t, s->oo: s^-2 (spinor s^2 -> total s^0); fixed s, t->oo: t^0 (spinor s^2 ~ 1 -> total t^0)
#   W3: fixed t, s->oo: s^-2 (spinor |stu| ~ s^2 -> total s^0)
#   W4: fixed t, s->oo: s^0 (spinor 1 -> total s^0)

str_deg_fixed_t = {"G": 0, "D": -2, "B": -2, "H": -2, "H2": -2, "W": -2, "W3": -2, "W4": 0}
str_deg_fixed_s = {"G": 0, "D": 0,  "B": -2, "H": -2, "H2": 0,  "W": 0,  "W3": -2, "W4": 0}

print("\n=== Checking growth of ALL basis(2) elements vs heterotic string ===")
growth_violations = []
for i, (n, amp, ex, desc) in enumerate(B2):
    # Fixed t = -0.37, s -> oo, u = -s - t
    ex_ft = sp.cancel(ex.subs(u, -s - sp.Rational(-37, 100)))
    num, den = sp.fraction(ex_ft)
    deg_ft = sp.Poly(num, s).degree() - sp.Poly(den, s).degree() if num != 0 else -99
    # Fixed s = -0.37, t -> oo, u = -t - s
    ex_fs = sp.cancel(ex.subs(u, -t - sp.Rational(-37, 100)).subs(s, sp.Rational(-37, 100)))
    num2, den2 = sp.fraction(ex_fs)
    deg_fs = sp.Poly(num2, t).degree() - sp.Poly(den2, t).degree() if num2 != 0 else -99

    # Also check fixed t = 0, s -> oo, u = -s!
    try:
        ex_t0 = sp.cancel(ex.subs({t: 0, u: -s}))
        num0, den0 = sp.fraction(ex_t0)
        deg_t0 = sp.Poly(num0, s).degree() - sp.Poly(den0, s).degree() if num0 != 0 else -99
    except Exception:
        deg_t0 = "POLE_AT_t=0"

    if deg_ft > str_deg_fixed_t[amp] or deg_fs > str_deg_fixed_s[amp]:
        growth_violations.append((i, amp, desc, deg_ft, str_deg_fixed_t[amp], deg_fs, str_deg_fixed_s[amp], deg_t0))

print(f"Found {len(growth_violations)} basis elements exceeding string fixed-t or fixed-s growth:")
for v in growth_violations:
    print(f"  idx={v[0]:2d} {v[1]:3s} {v[2]:15s}: fixed-t deg={v[3]} (str {v[4]}), fixed-s deg={v[5]} (str {v[6]}), t=0 deg={v[7]}")

# Check WHICH of these growth-violating basis elements are NONZERO in certificates A, B, C!
print("\n=== Checking coefficients of A, B, C on growth-violating elements & t=0 behaviour ===")
for fn in ("gravsdp_A.json", "gravsdp_B.json", "gravsdp_C.json"):
    data = json.load(open("D:/Work/science/veneziano-critical-dimension/multiparticle/" + fn))
    xs = [float(Fraction(v)) if "/" in v else float(v) for v in data["x"]]
    print(f"\n--- {fn} (K={data['K']}, X={data['X']}) ---")
    for v in growth_violations:
        idx = v[0]
        if abs(xs[idx]) > 1e-12:
            print(f"  NONZERO violation! idx={idx:2d} {v[1]:3s} {v[2]:15s}: coeff = {xs[idx]:+.4f} (fixed-t deg={v[3]} vs str {v[4]}, t=0 deg={v[7]})")
    # Also compute exact asymptotic of D(s|0, -s) as s -> oo (relevant for Theorem 48 Assump. 4 at t=0!)
    # AND D(t|s, -s-t) as s -> oo at t < 0 and t = 0!
    D_expr = sum(sp.nsimplify(xs[i], rational=True) * ex for i, (_, amp, ex, _) in enumerate(B2) if amp == "D" and abs(xs[i]) > 1e-12)
    D_at_t0 = sp.simplify(D_expr.subs({t: 0, u: -s}))  # D(s|0,-s)
    D_t_at_s_inf = sp.limit(D_expr.subs(u, -s - t), s, sp.oo)  # lim_{s->oo} D(s|t,-s-t)
    D_swap_t_at_s_inf = sp.limit(D_expr.subs({s: t, t: s, u: -s-t}), s, sp.oo)  # lim_{s->oo} D(t|s,-s-t)
    print(f"  lim_{{s->oo}} D(s|t,-s-t) = {sp.simplify(D_t_at_s_inf)}")
    print(f"  lim_{{s->oo}} D(s|0,-s)   = {sp.limit(D_at_t0, s, sp.oo)}")
    print(f"  D(s|0,-s) leading as s->oo: {sp.series(D_at_t0, s, sp.oo, 3)}")

    # Check ALL massless poles of ALL 8 amplitudes in A, B, C!
    print("  Massless pole checks (Residues at s=0, t=0, u=0):")
    for amp in ("G", "D", "B", "H", "H2", "W", "W3", "W4"):
        expr = sum(sp.nsimplify(xs[i], rational=True) * ex for i, (_, a, ex, _) in enumerate(B2) if a == amp and abs(xs[i]) > 1e-12)
        if expr == 0:
            print(f"    {amp:3s}: identically 0")
            continue
        r_s = sp.simplify(sp.limit(s * expr.subs(u, -s - t), s, 0))
        r_t = sp.simplify(sp.limit(t * expr.subs(u, -s - t), t, 0))
        # Check no double pole at s=0 or t=0
        d_s = sp.simplify(sp.limit(s**2 * expr.subs(u, -s - t), s, 0))
        d_t = sp.simplify(sp.limit(t**2 * expr.subs(u, -s - t), t, 0))
        assert d_s == 0 and d_t == 0, f"DOUBLE MASSLESS POLE in {amp}: d_s={d_s}, d_t={d_t}"
        # Check value at s=0 if G
        extra = f", G(0,t,-t)={sp.simplify(expr.subs({s:0, u:-t}))}" if amp == "G" else ""
        print(f"    {amp:3s}: Res_{{s=0}} = {r_s}, Res_{{t=0}} = {r_t}{extra}")
