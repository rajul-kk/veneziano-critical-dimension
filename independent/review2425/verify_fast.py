"""Fast verification of K>=1 at levels <= 3 under all variants, plus fixed 25(a) & 25(b)."""
import sympy as sp
from step1_independent import rho, poly_ansatz, p, q, c, u, v, r

# 1. Fixed 25(a) check using sp.gammasimp
Y13, Y24, Y35, c24, c_var = sp.symbols('Y13 Y24 Y35 c24 c')

def check_25a_clean(name, Phi_u, h_val, a_max=3, d_max=3):
    print(f"\n--- {name} (h={h_val}, Phi(u)={Phi_u}) ---")
    Phi_poly = sp.Poly(Phi_u, u)
    B_expr = sp.Integer(0)
    Bm_expr = sp.Integer(0)
    for (k,), coeff in Phi_poly.terms():
        B_expr += coeff * sp.gamma(Y13 + k) * sp.gamma(Y24) / sp.gamma(Y13 + Y24 + k)
        Bm_expr += coeff * ((-1) ** k) * sp.gamma(Y13 + k) * sp.gamma(1 - Y13 - Y24 - k) / sp.gamma(1 - Y24)
    Bm_c = Bm_expr.subs(Y13, c_var - h_val - Y24)

    all_ok = True
    for a in range(a_max + 1):
        for d in range(d_max + 1):
            c_pt = -a - d + h_val
            # Exact Taylor coeff for r0 = [u^a] ((1-u)^(-d-1) Phi(u))
            t = sp.Symbol('t')
            r0 = sp.simplify(sp.series((1 - t)**(-d - 1) * Phi_u.subs(u, t), t, 0, a + 1).coeff(t, a))
            r1 = sp.simplify(sp.series((1 - t)**(-a - 1) * Phi_u.subs(u, 1 - t), t, 0, d + 1).coeff(t, d))
            diff = sp.simplify(r0 - r1)
            w = sp.Symbol('w')
            omega_w = sp.simplify((1/w)**(-a - 1) * (1 - 1/w)**(-d - 1) * Phi_u.subs(u, 1/w) * (-1/w**2))
            res_inf = sp.simplify(sp.residue(omega_w, w, 0))
            res_Bm_gen = sp.simplify(sp.gammasimp(sp.residue(Bm_c, c_var, c_pt)))
            res_Bm_at_d = sp.simplify(res_Bm_gen.subs(Y24, -d))
            if sp.simplify(diff + res_inf) != 0 or sp.simplify(res_Bm_at_d - ((-1)**(a+1) * diff)) != 0:
                print(f"  MISMATCH ({a},{d}): diff={diff}, -res_inf={-res_inf}, res_Bm_at_d={res_Bm_at_d}")
                all_ok = False
            elif diff != 0 or res_Bm_gen != 0:
                print(f"  NONZERO ({a},{d},c={c_pt:+d}): r0-r1={diff}, -Res_inf={-res_inf}, Res_c(Bm)|_gen={res_Bm_gen}, at Y24=-d: {res_Bm_at_d}")
    print(f"  All {a_max+1}x{d_max+1} pairs verified: {all_ok}")

check_25a_clean("Veneziano h=0", sp.Integer(1), 0)
check_25a_clean("Satellite B(Y13+1,Y24+1)", u * (1 - u), 0)
check_25a_clean("String 5pt h=1 residue", (1 - Y35) + c24 * u, 1)

# 2. Fixed 25(b) trig identity check
h = sp.Symbol('h', integer=True)
B, Bm, Bp = sp.symbols('B Bm Bp')
eq1 = B + sp.exp(sp.I * sp.pi * Y13) * Bm + sp.exp(-sp.I * sp.pi * (Y24 + h)) * Bp
eq2 = B + sp.exp(-sp.I * sp.pi * Y13) * Bm + sp.exp(sp.I * sp.pi * (Y24 + h)) * Bp
sol = sp.solve([eq1, eq2], [B, Bp])
expected_B = -((-1) ** h) * Bm * sp.sin(sp.pi * (Y13 + Y24 + h)) / sp.sin(sp.pi * Y24)
diff_B = sp.simplify((sol[B] - expected_B).rewrite(sp.exp))
print("\n25(b) algebra check: B - (-(-1)^h * Bm * sin(pi*c)/sin(pi*Y24)) =", diff_B)

# 3. Check ALL variants of K >= 1 at r = 1/2, max_level = 3!
def test_k_ge_1(r_val, max_level, use_h4, include_q_minus, s0_val=1):
    rho_fn = lambda n, Y: rho(n, Y).subs(r, r_val)
    n_charts = 1 if use_h4 else 5
    F = [{} for _ in range(n_charts)]
    unknowns = []
    for ch in range(n_charts):
        for a in range(max_level + 1):
            for b in range(max_level + 1):
                if a == 0 and b == 0:
                    F[ch][(0, 0)] = sp.Integer(s0_val)
                elif a == 0:
                    F[ch][(0, b)] = sp.expand(s0_val * rho_fn(b, q))
                elif b == 0:
                    F[ch][(a, 0)] = sp.expand(s0_val * rho_fn(a, p))
                else:
                    if use_h4 and a > b:
                        F[ch][(a, b)] = F[ch][(b, a)].subs({p: q, q: p}, simultaneous=True)
                    else:
                        expr, syms = poly_ansatz(a, b, f"c{ch}_{a}_{b}")
                        F[ch][(a, b)] = expr
                        unknowns.extend(syms)
    eqs = []
    if use_h4:
        for a in range(1, max_level + 1):
            diff = sp.Poly(F[0][(a, a)] - F[0][(a, a)].subs({p: q, q: p}, simultaneous=True), p, q, c)
            eqs.extend(diff.coeffs())
    for ch in range(n_charts):
        ch_next = 0 if use_h4 else (ch + 1) % 5
        for h_lvl in range(max_level + 1):
            for m in range(max_level + 1):
                for mp in range(max_level + 1):
                    # Q+: c13 = -(m + mp - h_lvl) = -k, k >= 1
                    k_plus = m + mp - h_lvl
                    if k_plus >= 1:
                        lhs = F[ch][(m, h_lvl)].subs({p: -mp, q: u, c: -mp + u - v})
                        rhs = F[ch_next][(h_lvl, mp)].subs({p: v, q: -m, c: v - m - u})
                        poly = sp.Poly(sp.expand(lhs - rhs), u, v)
                        eqs.extend(poly.coeffs())
                    if include_q_minus:
                        # Q-: k1 >= 1, k2 >= 1, k1 + k2 = m + mp
                        for k1 in range(1, m + mp):
                            k2 = m + mp - k1
                            lhs = F[ch][(m, h_lvl)].subs({p: -mp, q: u, c: -k1})
                            rhs = F[ch_next][(h_lvl, mp)].subs({p: u - mp + k1, q: -m, c: -k2})
                            poly = sp.Poly(sp.expand(lhs - rhs), u)
                            eqs.extend(poly.coeffs())
    A, b_vec = sp.linear_eq_to_matrix(eqs, unknowns)
    # Fast exact rank check over Q using DomainMatrix!
    from sympy.polys.matrices import DomainMatrix
    DM_A = DomainMatrix.from_Matrix(A).convert_to(sp.QQ)
    DM_Ab = DomainMatrix.from_Matrix(A.row_join(b_vec)).convert_to(sp.QQ)
    rA = DM_A.rank()
    rAb = DM_Ab.rank()
    consistent = (rA == rAb)
    dim = len(unknowns) - rA if consistent else -1
    print(f"  r={r_val}, lvl<={max_level}, H4={use_h4}, Q-={include_q_minus}: unknowns={len(unknowns)}, rankA={rA}, rankAb={rAb}, consistent={consistent}, dim={dim}")

print("\n=== 3. Checking K >= 1 variants at r = 1/2 ===")
for max_lvl in [2, 3]:
    for use_h4 in [True, False]:
        for inc_qm in [True, False]:
            test_k_ge_1(sp.Rational(1, 2), max_lvl, use_h4, inc_qm)
print("--- Also check r = 0 at lvl <= 3 with K >= 1 ---")
test_k_ge_1(sp.Rational(0), 3, True, True)
