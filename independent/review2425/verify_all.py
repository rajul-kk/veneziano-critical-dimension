"""Independent verification of Theorems 24 and 25, satellite, and K>=1 levels <= 3."""
import sympy as sp
import mpmath as mp

print("=== 1. Check Theorem 25(a): residues and crossed integral ===")
u, x, Y13, Y24, Y35, c24, c_var = sp.symbols('u x Y13 Y24 Y35 c24 c')


def check_25a(name, Phi_u, h_val, a_max=3, d_max=3):
    print(f"\n--- {name} (h={h_val}, Phi(u)={Phi_u}) ---")
    # Compute B(Y13, Y24) = int_0^1 u^(Y13-1) (1-u)^(Y24-1) Phi(u) du
    # and B_-(Y13, Y24) = int_0^inf x^(Y13-1) (1+x)^(Y24-1) Phi(-x) dx
    Phi_poly = sp.Poly(Phi_u, u)
    B_expr = sp.Integer(0)
    Bm_expr = sp.Integer(0)
    for (k,), coeff in Phi_poly.terms():
        # int_0^1 u^(Y13+k-1) (1-u)^(Y24-1) du = Gamma(Y13+k) Gamma(Y24) / Gamma(Y13+Y24+k)
        B_expr += coeff * sp.gamma(Y13 + k) * sp.gamma(Y24) / sp.gamma(Y13 + Y24 + k)
        # int_0^inf x^(Y13+k-1) (1+x)^(Y24-1) (-1)^k dx
        # = (-1)^k Gamma(Y13+k) Gamma(1 - Y13 - Y24 - k) / Gamma(1 - Y24)
        Bm_expr += coeff * ((-1) ** k) * sp.gamma(Y13 + k) * sp.gamma(1 - Y13 - Y24 - k) / sp.gamma(1 - Y24)

    # Express Bm in terms of (c = Y13 + Y24 + h, Y24), so Y13 = c - h - Y24
    Bm_c = Bm_expr.subs(Y13, c_var - h_val - Y24)

    for a in range(a_max + 1):
        for d in range(d_max + 1):
            c_pt = -a - d + h_val
            # r0 = Res_{Y13=-a} B(Y13, -d) (take residue in Y13 first, then set Y24 = -d)
            r0_gen = sp.residue(B_expr, Y13, -a)
            r0 = sp.simplify(r0_gen.subs(Y24, -d))
            r1_gen = sp.residue(B_expr, Y24, -d)
            r1 = sp.simplify(r1_gen.subs(Y13, -a))
            diff = sp.simplify(r0 - r1)

            # Residue of rational form omega = u^(-a-1) (1-u)^(-d-1) Phi(u) du at u = inf
            # Put u = 1/w, du = -dw/w^2
            w = sp.Symbol('w')
            omega_w = sp.simplify((1/w)**(-a-1) * (1 - 1/w)**(-d-1) * Phi_u.subs(u, 1/w) * (-1/w**2))
            res_inf = sp.simplify(sp.residue(omega_w, w, 0))

            # Residue of Bm_c at c = c_pt AT GENERIC Y24, then set Y24 = -d
            res_Bm_gen = sp.simplify(sp.residue(Bm_c, c_var, c_pt))
            res_Bm_at_d = sp.simplify(res_Bm_gen.subs(Y24, -d))

            # Also check what happens if we set Y24 = -d FIRST in Bm_c and THEN take residue in c!
            Bm_at_d = sp.simplify(Bm_c.subs(Y24, -d))
            res_Bm_wrong_order = sp.simplify(sp.residue(Bm_at_d, c_var, c_pt))

            if sp.simplify(diff - (-res_inf)) != 0:
                print(f"  !!! DIFF MISMATCH at ({a},{d}): r0={r0}, r1={r1}, diff={diff}, res_inf={res_inf}")
            if sp.simplify(res_Bm_at_d - ((-1)**(a+1) * diff)) != 0:
                print(f"  !!! BM MISMATCH at ({a},{d}): diff={diff}, res_Bm_at_d={res_Bm_at_d}")
            if diff != 0 or res_Bm_gen != 0 or res_Bm_wrong_order != res_Bm_at_d:
                if a <= 2 and d <= 2:
                    print(
                        f"  (a={a},d={d},c={c_pt:+d}): r0-r1={diff}, -Res_inf={-res_inf}, "
                        f"Res_c(Bm)|_gen={res_Bm_gen}, eval(Y24=-d)={res_Bm_at_d}, "
                        f"WRONG_ORDER(Y24=-d first)={res_Bm_wrong_order}"
                    )


check_25a("Veneziano h=0", sp.Integer(1), 0)
check_25a("Satellite B(Y13+1,Y24+1)", u * (1 - u), 0)
check_25a("String 5pt h=1 residue", (1 - Y35) + c24 * u, 1)


print("\n=== 2. Check Theorem 25(b) monodromy algebra ===")
h = sp.Symbol('h', integer=True)
B, Bm, Bp = sp.symbols('B Bm Bp')
eq1 = B + sp.exp(sp.I * sp.pi * Y13) * Bm + sp.exp(-sp.I * sp.pi * (Y24 + h)) * Bp
eq2 = B + sp.exp(-sp.I * sp.pi * Y13) * Bm + sp.exp(sp.I * sp.pi * (Y24 + h)) * Bp
sol = sp.solve([eq1, eq2], [B, Bp])
B_sol = sp.simplify(sp.trigsimp(sol[B].rewrite(sp.sin)))
Bp_sol = sp.simplify(sp.trigsimp(sol[Bp].rewrite(sp.sin)))
print("Solved B  =", B_sol)
print("Solved Bp =", Bp_sol)
# Check B = -(-1)^h * Bm * sin(pi*(Y13+Y24+h)) / sin(pi*Y24)
expected_B = -((-1) ** h) * Bm * sp.sin(sp.pi * (Y13 + Y24 + h)) / sp.sin(sp.pi * Y24)
print("B - expected_B =", sp.simplify(B_sol - expected_B))


print("\n=== 3. Check 4-point family A_4(Y, -K - Y) at K = 0, 1 for r = 1/2 ===")
mp.mp.dps = 30
def A4_family(Ys, Yt, r_val):
    # A4(Ys, Yt) = Gamma(Ys)Gamma(Yt)/Gamma(Ys+Yt) * 3F2(Ys, Yt, r; Ys+Yt, 1+r; 1)
    # Use Eq. (13) of 2302.12263: sum_{n>=0} 1/n! * r/(r+n) * Gamma(Ys+n)Gamma(Yt+n)/Gamma(Ys+Yt+n)
    # Wait: for Ys+Yt = -K, 1/Gamma(n - K) = 0 for n <= K, nonzero for n >= K+1!
    total = mp.mpf(0)
    for n in range(0, 80):
        term = mp.mpf(r_val) / (mp.mpf(r_val) + n) / mp.factorial(n)
        denom = mp.rgamma(Ys + Yt + n)
        if denom != 0:
            total += term * mp.gamma(Ys + n) * mp.gamma(Yt + n) * denom
    return total

for K in [0, 1, 2]:
    val = A4_family(mp.mpf('0.37'), -K - mp.mpf('0.37'), mp.mpf('0.5'))
    print(f"  r=1/2, Ys=0.37, Yt={-K-0.37:.2f} (c=-{K}): A4 = {mp.nstr(val, 15)}")


print("\n=== 4. Check Limits bullet 3: K >= 1 only at r = 1/2, levels <= 3 ===")
from step1_independent import solve_case
unknowns, n_eqs, sol, A, b_vec, F = solve_case(
    s0_val=1, use_h4=True, max_level=3, allow_c_zero=False, r_val=sp.Rational(1, 2)
)
status = "EMPTY" if sol == sp.EmptySet else f"EXISTS (dim={len(sol.args[0].free_symbols)})"
print(f"  H4=True, r=1/2, max_level=3, K>=1 only: unknowns={len(unknowns)}, eqs={n_eqs}, {status}")
# Also check WITHOUT H4? Wait: with H4=True, if a solution EXISTS, it also exists with H4=False!
# Let's also check max_level=3 with K>=1 for r=1/2 and s0=-1!
_, _, sol_m, _, _, _ = solve_case(
    s0_val=-1, use_h4=True, max_level=3, allow_c_zero=False, r_val=sp.Rational(1, 2)
)
status_m = "EMPTY" if sol_m == sp.EmptySet else f"EXISTS (dim={len(sol_m.args[0].free_symbols)})"
print(f"  H4=True, r=1/2, s0=-1, max_level=3, K>=1 only: {status_m}")
