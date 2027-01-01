"""Check whether full pairing with K >= 1 (strictly negative c_ij) forces r = 0 at levels <= 3."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from step1_independent import rho, poly_ansatz, p, q, c, u, v, r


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
                    k_plus = m + mp - h_lvl
                    if k_plus >= 1:
                        lhs = F[ch][(m, h_lvl)].subs({p: -mp, q: u, c: -mp + u - v})
                        rhs = F[ch_next][(h_lvl, mp)].subs({p: v, q: -m, c: v - m - u})
                        poly = sp.Poly(sp.expand(lhs - rhs), u, v)
                        eqs.extend(poly.coeffs())
                    if include_q_minus:
                        for k1 in range(1, m + mp):
                            k2 = m + mp - k1
                            lhs = F[ch][(m, h_lvl)].subs({p: -mp, q: u, c: -k1})
                            rhs = F[ch_next][(h_lvl, mp)].subs({p: u - mp + k1, q: -m, c: -k2})
                            poly = sp.Poly(sp.expand(lhs - rhs), u)
                            eqs.extend(poly.coeffs())
    A, b_vec = sp.linear_eq_to_matrix(eqs, unknowns)
    DM_A = DomainMatrix.from_Matrix(A).convert_to(sp.QQ)
    DM_Ab = DomainMatrix.from_Matrix(A.row_join(b_vec)).convert_to(sp.QQ)
    rA = DM_A.rank()
    rAb = DM_Ab.rank()
    consistent = (rA == rAb)
    dim = len(unknowns) - rA if consistent else -1
    print(f"  r={str(r_val):>4s}, lvl<={max_level}, H4={use_h4}, Q-={include_q_minus}: unknowns={len(unknowns)}, rankA={rA}, rankAb={rAb}, consistent={consistent}, dim={dim}")


print("=== Full pairing (Q+ and Q-) with strictly negative c_ij (K >= 1) at levels <= 3 ===")
for rv in [sp.Rational(-3, 4), sp.Rational(-1, 2), sp.Rational(-1, 4), sp.Rational(0), sp.Rational(1, 3), sp.Rational(1, 2), sp.Rational(1), sp.Rational(2)]:
    test_k_ge_1(rv, max_level=3, use_h4=True, include_q_minus=True)

print("\n=== Single-constant (Q+ only) with K >= 1 at levels <= 3 & 4 for r = 1/2 ===")
test_k_ge_1(sp.Rational(1, 2), max_level=3, use_h4=True, include_q_minus=False)
test_k_ge_1(sp.Rational(1, 2), max_level=4, use_h4=True, include_q_minus=False)
