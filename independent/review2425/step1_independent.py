"""Independent derivation of 5-point pairing constraints at levels <= 2."""
import sympy as sp

r = sp.Symbol('r')
p, q, c, u, v = sp.symbols('p q c u v')


def rho(n, Y):
    """Four-point residue rho_n(Y) = (1 - Y + r)_n / (1 + r)_n."""
    num = sp.Integer(1)
    den = sp.Integer(1)
    for k in range(n):
        num *= (1 - Y + r + k)
        den *= (1 + r + k)
    return sp.simplify(num / den)


def poly_ansatz(a, b, prefix):
    """General polynomial in (p, q, c) with deg_{p,c} <= a and deg_{q,c} <= b."""
    expr = sp.Integer(0)
    syms = []
    for i in range(a + 1):
        for j in range(b + 1):
            for k in range(min(a - i, b - j) + 1):
                s = sp.Symbol(f"{prefix}_{i}_{j}_{k}")
                syms.append(s)
                expr += s * (p ** i) * (q ** j) * (c ** k)
    return expr, syms


def solve_case(s0_val, use_h4=True, max_level=2, allow_c_zero=True, r_val=None):
    """Build and solve pairing equations at 5 points for levels <= max_level."""
    rho_fn = lambda n, Y: (rho(n, Y).subs(r, r_val) if r_val is not None else rho(n, Y))
    # F[chart][(a, b)] is polynomial in (p, q, c)
    # If use_h4: single family F[0], with F[chart] = F[0] and reflection R_{a,b}(p,q,c) = R_{b,a}(q,p,c)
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
                        # Reflection symmetry: R_{a,b}(p,q,c) = R_{b,a}(q,p,c)
                        F[ch][(a, b)] = F[ch][(b, a)].subs({p: q, q: p}, simultaneous=True)
                    else:
                        expr, syms = poly_ansatz(a, b, f"c{ch}_{a}_{b}")
                        F[ch][(a, b)] = expr
                        unknowns.extend(syms)

    # If use_h4 and a == b, impose reflection symmetry R_{a,a}(p,q,c) = R_{a,a}(q,p,c)
    eqs = []
    if use_h4:
        for a in range(1, max_level + 1):
            diff = sp.Poly(F[0][(a, a)] - F[0][(a, a)].subs({p: q, q: p}, simultaneous=True), p, q, c)
            eqs.extend(diff.coeffs())

    # Pairing equations for flip chart -> (chart + 1) % 5
    # Common channel at level h, exchanged channels at levels m and m'
    for ch in range(n_charts):
        ch_next = 0 if use_h4 else (ch + 1) % 5
        for h in range(max_level + 1):
            for m in range(max_level + 1):
                for mp in range(max_level + 1):
                    # Q+: c13 = -(m + m' - h) = -k, k >= 0 (or k >= 1 if not allow_c_zero)
                    k_plus = m + mp - h
                    min_k = 0 if allow_c_zero else 1
                    if k_plus >= min_k:
                        lhs = F[ch][(m, h)].subs({p: -mp, q: u, c: -mp + u - v})
                        rhs = F[ch_next][(h, mp)].subs({p: v, q: -m, c: v - m - u})
                        poly = sp.Poly(sp.expand(lhs - rhs), u, v)
                        eqs.extend(poly.coeffs())

                    # Q-: c24 = -k1, c25 = -k2, k1 + k2 = m + m', k1, k2 >= min_k
                    for k1 in range(min_k, m + mp - min_k + 1):
                        k2 = m + mp - k1
                        lhs = F[ch][(m, h)].subs({p: -mp, q: u, c: -k1})
                        rhs = F[ch_next][(h, mp)].subs({p: u - mp + k1, q: -m, c: -k2})
                        poly = sp.Poly(sp.expand(lhs - rhs), u)
                        eqs.extend(poly.coeffs())

    # Deduplicate linear equations
    # Solve linear system for unknowns (over Q(r) or Q)
    eqs_clean = [sp.cancel(e) for e in eqs if sp.simplify(e) != 0]
    A, b_vec = sp.linear_eq_to_matrix(eqs_clean, unknowns)
    # Augmented matrix
    M = A.row_join(b_vec)
    # Solve
    sol = sp.linsolve((A, b_vec), unknowns)
    return unknowns, len(eqs_clean), sol, A, b_vec, F


def check_consistency_symbolic(s0_val, use_h4=True, max_level=2, allow_c_zero=True):
    unknowns, n_eqs, sol, A, b_vec, F = solve_case(
        s0_val, use_h4=use_h4, max_level=max_level, allow_c_zero=allow_c_zero, r_val=None
    )
    print(f"=== s0={s0_val:+d}, H4={use_h4}, max_lvl={max_level}, c=0:{allow_c_zero} ===")
    print(f"  unknowns={len(unknowns)}, nonzero_eqs={n_eqs}, generic_sol={sol}")

    # Test specific rational values of r
    for rv in [sp.Rational(0), sp.Rational(1, 2), sp.Rational(1), sp.Rational(-1, 2), sp.Rational(-3, 4), sp.Rational(2)]:
        _, _, sol_r, _, _, _ = solve_case(
            s0_val, use_h4=use_h4, max_level=max_level, allow_c_zero=allow_c_zero, r_val=rv
        )
        status = "EMPTY" if sol_r == sp.EmptySet else f"EXISTS (dim={len(sol_r.args[0].free_symbols)})"
        print(f"    r = {str(rv):>4s}: {status}")


if __name__ == "__main__":
    for s0 in [1, -1]:
        check_consistency_symbolic(s0, use_h4=True, max_level=2, allow_c_zero=True)
    for s0 in [1, -1]:
        check_consistency_symbolic(s0, use_h4=False, max_level=2, allow_c_zero=True)
    print("\n--- Also check levels <= 1 ---")
    for s0 in [1, -1]:
        check_consistency_symbolic(s0, use_h4=True, max_level=1, allow_c_zero=True)
    print("\n--- Also check WITHOUT c = 0 (strictly negative c_ij only) ---")
    for s0 in [1, -1]:
        check_consistency_symbolic(s0, use_h4=True, max_level=2, allow_c_zero=False)
