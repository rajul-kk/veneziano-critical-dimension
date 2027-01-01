"""Independent exact rational solver & open superstring residue verification for Theorem 33."""
from fractions import Fraction
import math
import time
import numpy as np

# ============================================================
# Part 0: Quick spinor check for E on [24]=0, [25]=0, <51>=0, and move-leg-2 monodromy at s24=0, s25=K2
# ============================================================
def ang(lam, i, j):
    return lam[i, 0]*lam[j, 1] - lam[i, 1]*lam[j, 0]

def sq(tlam, i, j):
    return tlam[i, 0]*tlam[j, 1] - tlam[i, 1]*tlam[j, 0]

def get_s(lam, tlam):
    s = np.zeros((5, 5), dtype=complex)
    for i in range(5):
        for j in range(5):
            s[i, j] = ang(lam, i, j) * sq(tlam, j, i)
    return s

def get_TE(lam, tlam):
    s = get_s(lam, tlam)
    Zp = ang(lam, 0, 1) * sq(tlam, 1, 3) * ang(lam, 3, 2) * sq(tlam, 2, 0)
    T = 0.5 * (s[0, 1]*s[2, 3] - s[0, 3]*s[1, 2] + s[0, 2]*s[1, 3])
    return T, Zp - T, s

def check_extra_spinor_branches():
    print("=== Spinor checks for [24]=0, [25]=0, <51>=0 ===")
    rng = np.random.default_rng(123)
    # 1. [24] = 0: set tlam[3] = c * tlam[1], solve for tlam[2], tlam[4]
    lam = rng.normal(size=(5, 2)) + 1j * rng.normal(size=(5, 2))
    tlam = np.zeros((5, 2), dtype=complex)
    tlam[0] = rng.normal(size=2) + 1j*rng.normal(size=2)
    tlam[1] = rng.normal(size=2) + 1j*rng.normal(size=2)
    tlam[3] = 1.7 * tlam[1]
    rhs = -(np.outer(lam[0], tlam[0]) + np.outer(lam[1], tlam[1]) + np.outer(lam[3], tlam[3]))
    sol = np.linalg.solve(np.column_stack([lam[2], lam[4]]), rhs)
    tlam[2], tlam[4] = sol[0], sol[1]
    T, E, s = get_TE(lam, tlam)
    print(f"  [24]=0: |s24|={abs(s[1,3]):.1e}, |E + T|={abs(E+T):.2e}, |E - T|={abs(E-T):.2e}")

    # 2. [25] = 0: set tlam[4] = c * tlam[1], solve for tlam[2], tlam[3]
    tlam = np.zeros((5, 2), dtype=complex)
    tlam[0] = rng.normal(size=2) + 1j*rng.normal(size=2)
    tlam[1] = rng.normal(size=2) + 1j*rng.normal(size=2)
    tlam[4] = 1.7 * tlam[1]
    rhs = -(np.outer(lam[0], tlam[0]) + np.outer(lam[1], tlam[1]) + np.outer(lam[4], tlam[4]))
    sol = np.linalg.solve(np.column_stack([lam[2], lam[3]]), rhs)
    tlam[2], tlam[3] = sol[0], sol[1]
    T, E, s = get_TE(lam, tlam)
    # By cyclic shift of [13]=0 (where E = -T(12345)), [25] is cyclic image of [14] which is reflection of [25]
    # Let's check E against (s12 s34 - s14 s23 + s13 s24)/2 and against cyclic images of -T!
    # Wait: E on [25]=0: shift (1,2,3,4,5) -> (5,1,2,3,4) sends [13] -> [52] = -[25]!
    # So T(5,1,2,3,4) = (s51 s23 - s53 s12 + s52 s13)/2 = (s51 s23 - s35 s12)/2!
    T_shift = 0.5 * (s[4, 0]*s[1, 2] - s[4, 2]*s[0, 1])
    print(f"  [25]=0: |s25|={abs(s[1,4]):.1e}, |E + T_shift|={abs(E+T_shift):.2e}, |E - T_shift|={abs(E-T_shift):.2e}")

    # 3. <51> = 0: set lam[4] = c * lam[0], solve for tlam[3], tlam[4]
    lam = rng.normal(size=(5, 2)) + 1j * rng.normal(size=(5, 2))
    lam[4] = 1.7 * lam[0]
    tlam = np.zeros((5, 2), dtype=complex)
    tlam[:3] = rng.normal(size=(3, 2)) + 1j*rng.normal(size=(3, 2))
    rhs = -sum(np.outer(lam[i], tlam[i]) for i in range(3))
    sol = np.linalg.solve(np.column_stack([lam[3], lam[4]]), rhs)
    tlam[3], tlam[4] = sol[0], sol[1]
    T, E, s = get_TE(lam, tlam)
    # Shift (1,2,3,4,5) -> (4,5,1,2,3) sends <23> -> <51>, and E(<23>=0) = (s13 s24 - s12 s34)/2 -> (s41 s52 - s45 s12)/2!
    E_pred = 0.5 * (s[3, 0]*s[4, 1] - s[3, 4]*s[0, 1])
    print(f"  <51>=0: |s51|={abs(s[4,0]):.1e}, |E - E_pred|={abs(E-E_pred):.2e}, |E + E_pred|={abs(E+E_pred):.2e}")

# ============================================================
# Part 1: Exact polynomial algebra over Q in (p, q, c)
# ============================================================
def poly_add(A, B, scale=Fraction(1)):
    out = dict(A)
    for k, v in B.items():
        nv = out.get(k, Fraction(0)) + scale * v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out

def poly_mul(A, B):
    out = {}
    for (i1, j1, k1), v1 in A.items():
        for (i2, j2, k2), v2 in B.items():
            key = (i1+i2, j1+j2, k1+k2)
            out[key] = out.get(key, Fraction(0)) + v1 * v2
    return {k: v for k, v in out.items() if v != 0}

def poly_const(val):
    val = Fraction(val)
    return {} if val == 0 else {(0, 0, 0): val}

def poly_var(idx):
    # idx: 0->p, 1->q, 2->c
    k = [0, 0, 0]
    k[idx] = 1
    return {tuple(k): Fraction(1)}

def pochhammer_poly(base_poly, n):
    """Compute (base_poly)_n = base * (base+1) * ... * (base+n-1)."""
    res = poly_const(1)
    for m in range(n):
        res = poly_mul(res, poly_add(base_poly, poly_const(m)))
    return res

def R_KN_poly(a, b):
    """
    Exact polynomial R^KN_{a,b}(p, q, c) = sum_{r=0}^{min(a,b)} (1-p)_{a-r} (1-q)_{b-r} (c)_r / ((a-r)!(b-r)!r!)
    in variables (p=Y24, q=Y35, c=c24^Y).
    """
    P = poly_var(0)
    Q = poly_var(1)
    C = poly_var(2)
    one_m_p = poly_add(poly_const(1), P, Fraction(-1))
    one_m_q = poly_add(poly_const(1), Q, Fraction(-1))
    res = {}
    for r in range(min(a, b) + 1):
        denom = Fraction(math.factorial(a - r) * math.factorial(b - r) * math.factorial(r))
        term = poly_mul(pochhammer_poly(one_m_p, a - r), pochhammer_poly(one_m_q, b - r))
        term = poly_mul(term, pochhammer_poly(C, r))
        res = poly_add(res, term, Fraction(1) / denom)
    return res

def poly_subst_linear(P_dict, sub_p, sub_q, sub_c):
    """
    Substitute p -> sub_p, q -> sub_q, c -> sub_c (each a polynomial dict in new variables (u, v, w)).
    """
    # Precompute powers
    max_i = max((k[0] for k in P_dict), default=0)
    max_j = max((k[1] for k in P_dict), default=0)
    max_k = max((k[2] for k in P_dict), default=0)
    pows_p = [poly_const(1)]
    for _ in range(max_i):
        pows_p.append(poly_mul(pows_p[-1], sub_p))
    pows_q = [poly_const(1)]
    for _ in range(max_j):
        pows_q.append(poly_mul(pows_q[-1], sub_q))
    pows_c = [poly_const(1)]
    for _ in range(max_k):
        pows_c.append(poly_mul(pows_c[-1], sub_c))
    out = {}
    for (i, j, k), coeff in P_dict.items():
        term = poly_mul(poly_mul(pows_p[i], pows_q[j]), pows_c[k])
        out = poly_add(out, term, coeff)
    return out

def superstring_residues(a, b):
    """
    Compute EXACT open superstring maximal residues R_e^{str}(a, b), R_o^{str}(a, b)
    at X13 = -a, X14 = -b (a >= 1, b >= 1) in variables (p=X24, q=X35, c=c24=X24+X35-X25).
    Recall:
      M_o^{str} = -A^{KN}(X+1) => R_o^{str}(a, b) = -R^{KN}_{a-1, b-1}(p+1, q+1, c+1)
      M_e^{str} = F_1 + T * M_o^{str}
        where F_1 = X13 * X35 * A^{KN}(X13, X24+1, X35, X14+1, X25+1)
        At X13 = -a, X14 = -b:
          Y'13 = X13 = -a (level a)
          Y'14 = X14 + 1 = -(b-1) (level b-1)
          p' = Y'24 = X24 + 1 = p + 1
          q' = Y'35 = X35 = q
          c' = Y'24 + Y'35 - Y'25 = (p+1) + q - (X25+1) = p + q - X25 = c!
        So Res(F_1) = (-a) * q * R^{KN}_{a, b-1}(p+1, q, c).
        And T = (s12 s34 - s14 s23 + s13 s24)/2:
          s12 = -a, s23 = p, s34 = q, s45 = -b, s51 = p + q - c
          s13 = -b - (-a) - p = a - b - p
          s24 = -c
          s14 = p - (-b) - (p + q - c) = b - q + c
          T = ( (-a)*q - (b - q + c)*p + (a - b - p)*(-c) ) / 2
            = ( -a q - b p + p q - p c - a c + b c + p c ) / 2
            = ( -a q - b p + p q - a c + b c ) / 2 !
        (WHOA! Notice p*c cancels in T!! Let's check!)
    """
    P, Q, C = poly_var(0), poly_var(1), poly_var(2)
    p1 = poly_add(P, poly_const(1))
    q1 = poly_add(Q, poly_const(1))
    c1 = poly_add(C, poly_const(1))

    # R_o = -R^KN_{a-1, b-1}(p+1, q+1, c+1)
    R_o = poly_subst_linear(R_KN_poly(a - 1, b - 1), p1, q1, c1)
    R_o = {k: -v for k, v in R_o.items()}

    # Res(F_1) = (-a) * q * R^KN_{a, b-1}(p+1, q, c)
    R_F1_base = poly_subst_linear(R_KN_poly(a, b - 1), p1, Q, C)
    R_F1 = poly_mul(poly_mul(poly_const(-a), Q), R_F1_base)

    # T = (-a q - b p + p q - a c + b c) / 2
    T = {}
    T = poly_add(T, Q, Fraction(-a, 2))
    T = poly_add(T, P, Fraction(-b, 2))
    T = poly_add(T, poly_mul(P, Q), Fraction(1, 2))
    T = poly_add(T, C, Fraction(b - a, 2))

    R_e = poly_add(R_F1, poly_mul(T, R_o))
    return R_e, R_o

def verify_superstring_exact(max_lvl=4):
    print(f"\n=== Verifying open superstring exact residues up to level {max_lvl} ===")
    Re_map, Ro_map = {}, {}
    for a in range(1, max_lvl + 1):
        for b in range(1, max_lvl + 1):
            Re_map[(a, b)], Ro_map[(a, b)] = superstring_residues(a, b)

    # 1. Check degree bounds & reflection symmetry!
    for a in range(1, max_lvl + 1):
        for b in range(1, max_lvl + 1):
            Re, Ro = Re_map[(a, b)], Ro_map[(a, b)]
            for (i, j, k) in Re:
                assert i + k <= a and j + k <= b, f"Re degree violated at ({a},{b}): {(i,j,k)}"
            for (i, j, k) in Ro:
                assert i + k <= a - 1 and j + k <= b - 1, f"Ro degree violated at ({a},{b}): {(i,j,k)}"
            # Reflection: R(b, a)(p, q, c) == R(a, b)(q, p, c)
            Re_ref = {(j, i, k): v for (i, j, k), v in Re_map[(b, a)].items()}
            Ro_ref = {(j, i, k): v for (i, j, k), v in Ro_map[(b, a)].items()}
            assert Re == Re_ref, f"Re reflection failed at ({a},{b})"
            assert Ro == Ro_ref, f"Ro reflection failed at ({a},{b})"
    print("  [PASS] G4 degree bounds and G1 reflection symmetry exact for all 1 <= a,b <=", max_lvl)

    # 2. Check Step 1 (Q_+: K >= 1 and K = 0) AND Q_- (K1, K2 >= 1 and boundary K1=0, K2=0)!
    Q_var, C_var = poly_var(1), poly_var(2)
    for h in range(1, max_lvl + 1):
        for a in range(1, max_lvl + 1):
            for d in range(1, max_lvl + 1):
                # LHS = R_{a,h}(-d, q, c); RHS = R_{d,h}(-a, -d+q-c, -a-d-c)
                subL = (poly_const(-d), Q_var, C_var)
                subR = (poly_const(-a),
                        poly_add(poly_add(poly_const(-d), Q_var), C_var, Fraction(-1)),
                        poly_add(poly_const(-a - d), C_var, Fraction(-1)))
                dRe = poly_add(poly_subst_linear(Re_map[(a, h)], *subL),
                               poly_subst_linear(Re_map[(d, h)], *subR), Fraction(-1))
                dRo = poly_add(poly_subst_linear(Ro_map[(a, h)], *subL),
                               poly_subst_linear(Ro_map[(d, h)], *subR), Fraction(-1))
                K = a + d - h
                if K >= 1:
                    assert dRe == {} and dRo == {}, f"Q+ K>=1 failed at a={a},d={d},h={h}"
                elif K == 0:
                    # T|_{s13=0} = (h(d - q) + d c) / 2
                    T0 = poly_add(poly_add(poly_const(Fraction(h*d, 2)), Q_var, Fraction(-h, 2)), C_var, Fraction(d, 2))
                    diff = poly_add(dRe, poly_mul(T0, dRo), Fraction(-1))
                    assert diff == {}, f"Q+ K=0 failed at a={a},d={d},h={h}"
                # Now check Q_- for EVERY K1 in 0..a+d (c = -K1)!
                for K1 in range(0, a + d + 1):
                    K2 = a + d - K1
                    dRe_c = poly_subst_linear(dRe, poly_const(0), Q_var, poly_const(-K1))
                    dRo_c = poly_subst_linear(dRo, poly_const(0), Q_var, poly_const(-K1))
                    if K1 >= 1 and K2 >= 1:
                        assert dRe_c == {} and dRo_c == {}, f"Q- K1,K2>=1 failed at a={a},d={d},h={h},K1={K1}"
                    elif K1 == 0:
                        # [24] = 0: E = -T, T = (d h - (a+d) q) / 2
                        T24 = poly_add(poly_const(Fraction(d*h, 2)), Q_var, Fraction(-(a+d), 2))
                        diff = poly_add(dRe_c, poly_mul(T24, dRo_c), Fraction(-1))
                        assert diff == {}, f"Q- K1=0 failed at a={a},d={d},h={h}"
                    elif K2 == 0:
                        # [25] = 0: E = -T_shift where T_shift = (s51 s23 - s35 s12)/2
                        # At X13=-a, X24=-d, X14=-h, c=-(a+d): X25 = -d+q-c = a+q; s35 = -a - q + h
                        # T_shift = ((a+q)(-d) - (-a-q+h)(-a))/2 = (-a d - d q - a^2 - a q + a h)/2
                        #         = (a(h - a - d) - (a+d) q)/2
                        T25 = poly_add(poly_const(Fraction(a*(h - a - d), 2)), Q_var, Fraction(-(a+d), 2))
                        diff = poly_add(dRe_c, poly_mul(T25, dRo_c), Fraction(-1))
                        assert diff == {}, f"Q- K2=0 failed at a={a},d={d},h={h}"
    print("  [PASS] Step 1 (Q+: K>=1, K=0) AND Q- (K1,K2>=1, K1=0, K2=0) exact!")

    # 3. Check Step 2 (massless edges X24=0, X35=0, X25=0) AND Step 6 (a > h normalisation)!
    P_var = poly_var(0)
    for a in range(1, max_lvl + 1):
        for h in range(1, max_lvl + 1):
            Re, Ro = Re_map[(a, h)], Ro_map[(a, h)]
            # At X24 = 0 (p = 0): E|_{<23>=0} = (a X25 + h c)/2 = (a(q - c) + h c)/2 = (a q + (h - a) c)/2
            E24 = poly_add(poly_mul(poly_const(Fraction(a, 2)), Q_var), C_var, Fraction(h - a, 2))
            Re_p0 = poly_subst_linear(Re, poly_const(0), Q_var, C_var)
            Ro_p0 = poly_subst_linear(Ro, poly_const(0), Q_var, C_var)
            assert poly_add(Re_p0, poly_mul(E24, Ro_p0)) == {}, f"Step 2 X24=0 failed at ({a},{h})"

            # At X35 = 0 (q = 0): E|_{<34>=0} = (h p + (a - h) c)/2
            E35 = poly_add(poly_mul(poly_const(Fraction(h, 2)), P_var), C_var, Fraction(a - h, 2))
            Re_q0 = poly_subst_linear(Re, P_var, poly_const(0), C_var)
            Ro_q0 = poly_subst_linear(Ro, P_var, poly_const(0), C_var)
            assert poly_add(Re_q0, poly_mul(E35, Ro_q0)) == {}, f"Step 2 X35=0 failed at ({a},{h})"

            # At X25 = 0 (c = p + q): E|_{<51>=0} = (s41 s52 - s45 s12)/2
            # At X13=-a, X14=-h, X25=0: s41 = p + h, s52 = q + a, s45 = -h, s12 = -a
            # E51 = ((p+h)(q+a) - h a)/2 = (p q + a p + h q)/2!
            E51 = poly_add(poly_add(poly_mul(P_var, Q_var), P_var, Fraction(a)), Q_var, Fraction(h))
            E51 = {k: v * Fraction(1, 2) for k, v in E51.items()}
            c_sub = poly_add(P_var, Q_var)
            Re_r0 = poly_subst_linear(Re, P_var, Q_var, c_sub)
            Ro_r0 = poly_subst_linear(Ro, P_var, Q_var, c_sub)
            assert poly_add(Re_r0, poly_mul(E51, Ro_r0)) == {}, f"Step 2 X25=0 failed at ({a},{h})"

            # Step 6 normalisation for a > h:
            # Check R_e(0) = R_o(0) = 0, and (d/dp Re + E24 * d/dp Ro)|_{p=0} == R_h^{(4)}(X25 = q - c)!
            if a > h:
                assert Re_p0 == {} and Ro_p0 == {}, f"a>h vanishing failed at ({a},{h})"
                # d/dp at p=0 is just the coefficient of p^1!
                dRe_dp0 = {(0, j, k): v for (i, j, k), v in Re.items() if i == 1}
                dRo_dp0 = {(0, j, k): v for (i, j, k), v in Ro.items() if i == 1}
                lhs = poly_add(dRe_dp0, poly_mul(E24, dRo_dp0))
                # R_h^{(4)}(Y) = (-1)^{h-1}/(h-1)! * Y(Y-1)...(Y-h+1) at Y = X25 = q - c!
                Y_poly = poly_add(Q_var, C_var, Fraction(-1))
                rhs = poly_const(Fraction((-1)**(h - 1), math.factorial(h - 1)))
                for m in range(h):
                    rhs = poly_mul(rhs, poly_add(Y_poly, poly_const(-m)))
                assert lhs == rhs, f"Step 6 norm failed at a={a}, h={h}: {lhs} vs {rhs}"
    print("  [PASS] Step 2 (X24=0, X35=0, X25=0) AND Step 6 (5-pt normalisation) exact!")

# ============================================================
# Part 2: Exact sparse Gaussian elimination over Q
# ============================================================
def nullspace_dim_Q(rows, num_vars):
    """Exact rank and nullspace dimension over Q of a list of sparse dict rows {col: Fraction}."""
    pivots = {}  # col -> row dict (normalized so row[col] = 1)
    for row in rows:
        r = {c: v for c, v in row.items() if v != 0}
        while r:
            # Pick smallest column index for pivot
            col = min(r.keys())
            if col in pivots:
                piv = pivots[col]
                factor = r[col]
                for pc, pv in piv.items():
                    nv = r.get(pc, Fraction(0)) - factor * pv
                    if nv == 0:
                        r.pop(pc, None)
                    else:
                        r[pc] = nv
            else:
                inv = Fraction(1) / r[col]
                pivots[col] = {c: v * inv for c, v in r.items()}
                break
    rank = len(pivots)
    return rank, num_vars - rank, pivots

def solve_system_Q(max_lvl, use_Q_plus=True, use_Q_minus=False, use_edge=True, use_X25_edge=False,
                   even_deg_boost=0, use_reflection=True, use_cyclic=True):
    """
    Build the exact linear system over Q for unknown residues (R_e, R_o) at levels 1..max_lvl.
    If use_cyclic=True: single function pair (R_e, R_o) for all 5 triangulations.
    If use_reflection=True: R(b,a)(p,q,c) = R(a,b)(q,p,c).
    Returns (num_vars, rank, null_dim, elapsed).
    """
    t0 = time.time()
    # Assign variable indices
    var_idx = {}
    def get_var_list(a, b, is_even):
        d1 = (a + even_deg_boost) if is_even else (a - 1)
        d2 = (b + even_deg_boost) if is_even else (b - 1)
        mons = []
        for k in range(min(d1, d2) + 1):
            for i in range(d1 - k + 1):
                for j in range(d2 - k + 1):
                    mons.append((i, j, k))
        return mons

    # For cyclic=True, reflection=True: canonical key is (min(a,b), max(a,b), is_even)
    # Wait: if a == b and reflection=True, canonical monomial is (min(i,j), max(i,j), k)!
    def lookup_var(a, b, is_even, i, j, k):
        if use_reflection:
            if a > b:
                a, b, i, j = b, a, j, i
            elif a == b and i > j:
                i, j = j, i
        key = (a, b, is_even, i, j, k)
        if key not in var_idx:
            var_idx[key] = len(var_idx)
        return var_idx[key]

    # Pre-register all variables so num_vars is complete even if some don't appear in equations
    for a in range(1, max_lvl + 1):
        for b in range(1, max_lvl + 1):
            for is_even in (True, False):
                for (i, j, k) in get_var_list(a, b, is_even):
                    lookup_var(a, b, is_even, i, j, k)
    num_vars = len(var_idx)

    # Helper: represent a polynomial in (p, q, c) whose coefficients are linear combinations of unknowns:
    # dict: (i_p, j_q, k_c) -> {var_id: Fraction}
    def lin_add(target, mon, vec, scale=Fraction(1)):
        if scale == 0 or not vec:
            return
        cur = target.setdefault(mon, {})
        for vid, c in vec.items():
            nv = cur.get(vid, Fraction(0)) + scale * c
            if nv == 0:
                cur.pop(vid, None)
            else:
                cur[vid] = nv
        if not cur:
            target.pop(mon, None)

    def eval_unknown_poly(a, b, is_even, sub_p, sub_q, sub_c):
        """Evaluate unknown R_{a,b}(sub_p, sub_q, sub_c) as dict mon -> {var_id: Fraction}."""
        mons = get_var_list(a, b, is_even)
        max_i = max((m[0] for m in mons), default=0)
        max_j = max((m[1] for m in mons), default=0)
        max_k = max((m[2] for m in mons), default=0)
        pows_p = [poly_const(1)]
        for _ in range(max_i):
            pows_p.append(poly_mul(pows_p[-1], sub_p))
        pows_q = [poly_const(1)]
        for _ in range(max_j):
            pows_q.append(poly_mul(pows_q[-1], sub_q))
        pows_c = [poly_const(1)]
        for _ in range(max_k):
            pows_c.append(poly_mul(pows_c[-1], sub_c))
        out = {}
        for (i, j, k) in mons:
            vid = lookup_var(a, b, is_even, i, j, k)
            prod = poly_mul(poly_mul(pows_p[i], pows_q[j]), pows_c[k])
            for m, val in prod.items():
                lin_add(out, m, {vid: Fraction(1)}, val)
        return out

    def mul_known_lin(known_poly, lin_poly):
        out = {}
        for (i1, j1, k1), v1 in known_poly.items():
            for (i2, j2, k2), vec in lin_poly.items():
                lin_add(out, (i1+i2, j1+j2, k1+k2), vec, v1)
        return out

    def sub_lin(A, B):
        out = {m: dict(v) for m, v in A.items()}
        for m, vec in B.items():
            lin_add(out, m, vec, Fraction(-1))
        return out

    P_var, Q_var, C_var = poly_var(0), poly_var(1), poly_var(2)
    rows = []

    def add_poly_zero(lin_poly):
        for vec in lin_poly.values():
            if vec:
                rows.append(vec)

    # 1. Step 2: Massless edges
    if use_edge:
        for a in range(1, max_lvl + 1):
            for h in range(1, max_lvl + 1):
                # X24 = 0 (p = 0)
                E24 = poly_add(poly_mul(poly_const(Fraction(a, 2)), Q_var), C_var, Fraction(h - a, 2))
                Re_p0 = eval_unknown_poly(a, h, True, poly_const(0), Q_var, C_var)
                Ro_p0 = eval_unknown_poly(a, h, False, poly_const(0), Q_var, C_var)
                eq = {m: dict(v) for m, v in Re_p0.items()}
                for m, vec in mul_known_lin(E24, Ro_p0).items():
                    lin_add(eq, m, vec, Fraction(1))
                add_poly_zero(eq)

                # X35 = 0 (q = 0) -- redundant if reflection=True, include anyway
                if not use_reflection:
                    E35 = poly_add(poly_mul(poly_const(Fraction(h, 2)), P_var), C_var, Fraction(a - h, 2))
                    Re_q0 = eval_unknown_poly(a, h, True, P_var, poly_const(0), C_var)
                    Ro_q0 = eval_unknown_poly(a, h, False, P_var, poly_const(0), C_var)
                    eq2 = {m: dict(v) for m, v in Re_q0.items()}
                    for m, vec in mul_known_lin(E35, Ro_q0).items():
                        lin_add(eq2, m, vec, Fraction(1))
                    add_poly_zero(eq2)

                if use_X25_edge:
                    E51 = poly_add(poly_add(poly_mul(P_var, Q_var), P_var, Fraction(a)), Q_var, Fraction(h))
                    E51 = {k: v * Fraction(1, 2) for k, v in E51.items()}
                    c_sub = poly_add(P_var, Q_var)
                    Re_r0 = eval_unknown_poly(a, h, True, P_var, Q_var, c_sub)
                    Ro_r0 = eval_unknown_poly(a, h, False, P_var, Q_var, c_sub)
                    eq3 = {m: dict(v) for m, v in Re_r0.items()}
                    for m, vec in mul_known_lin(E51, Ro_r0).items():
                        lin_add(eq3, m, vec, Fraction(1))
                    add_poly_zero(eq3)

    # 2. Step 1: Pairing Q_+ and optionally Q_-
    if use_Q_plus or use_Q_minus:
        for h in range(1, max_lvl + 1):
            for a in range(1, max_lvl + 1):
                for d in range(1, max_lvl + 1):
                    K = a + d - h
                    need_plus = use_Q_plus and (K >= 0)
                    need_minus = use_Q_minus
                    if not (need_plus or need_minus):
                        continue
                    subL = (poly_const(-d), Q_var, C_var)
                    # RHS is R_{h,d}(p'=X25=-d+q-c, q'=X13=-a, c'=-a-d-c)!
                    # Note: without reflection we must use R_{h, d}(p', q', c') directly!
                    subR = (poly_add(poly_add(poly_const(-d), Q_var), C_var, Fraction(-1)),
                            poly_const(-a),
                            poly_add(poly_const(-a - d), C_var, Fraction(-1)))
                    dRe = sub_lin(eval_unknown_poly(a, h, True, *subL),
                                  eval_unknown_poly(h, d, True, *subR))
                    dRo = sub_lin(eval_unknown_poly(a, h, False, *subL),
                                  eval_unknown_poly(h, d, False, *subR))
                    if need_plus:
                        if K >= 1:
                            add_poly_zero(dRe)
                            add_poly_zero(dRo)
                        elif K == 0:
                            T0 = poly_add(poly_add(poly_const(Fraction(h*d, 2)), Q_var, Fraction(-h, 2)), C_var, Fraction(d, 2))
                            add_poly_zero(sub_lin(dRe, mul_known_lin(T0, dRo)))
                    if need_minus:
                        for K1 in range(0, a + d + 1):
                            K2 = a + d - K1
                            # Substitute c = -K1 into dRe, dRo
                            def subst_c_lin(lp, cval):
                                out = {}
                                for (i, j, k), vec in lp.items():
                                    lin_add(out, (i, j, 0), vec, Fraction(cval)**k)
                                return out
                            dRe_c = subst_c_lin(dRe, -K1)
                            dRo_c = subst_c_lin(dRo, -K1)
                            if K1 >= 1 and K2 >= 1:
                                add_poly_zero(dRe_c)
                                add_poly_zero(dRo_c)
                            elif K1 == 0:
                                T24 = poly_add(poly_const(Fraction(d*h, 2)), Q_var, Fraction(-(a+d), 2))
                                add_poly_zero(sub_lin(dRe_c, mul_known_lin(T24, dRo_c)))
                            elif K2 == 0:
                                T25 = poly_add(poly_const(Fraction(a*(h - a - d), 2)), Q_var, Fraction(-(a+d), 2))
                                add_poly_zero(sub_lin(dRe_c, mul_known_lin(T25, dRo_c)))

    rank, null_dim, _ = nullspace_dim_Q(rows, num_vars)
    return num_vars, rank, null_dim, time.time() - t0

def solve_scalar_Q(max_lvl, use_Q_plus=True, use_Q_minus=True, zero_boundary=False):
    """
    Solve the PURE SCALAR 5-pt pairing problem of 2610.01101 (levels 0..max_lvl) over Q,
    testing whether Q_+ ALONE suffices or whether Q_- is ACTUALLY REQUIRED!
    If zero_boundary=True, set R_{a,0} = R_{0,b} = 0 (this is the Step 4 delta problem!).
    """
    t0 = time.time()
    var_idx = {}
    def get_mons(a, b):
        if zero_boundary and (a == 0 or b == 0):
            return []
        mons = []
        for k in range(min(a, b) + 1):
            for i in range(a - k + 1):
                for j in range(b - k + 1):
                    mons.append((i, j, k))
        return mons

    def lookup(a, b, i, j, k):
        if a > b:
            a, b, i, j = b, a, j, i
        elif a == b and i > j:
            i, j = j, i
        key = (a, b, i, j, k)
        if key not in var_idx:
            var_idx[key] = len(var_idx)
        return var_idx[key]

    for a in range(0, max_lvl + 1):
        for b in range(0, max_lvl + 1):
            for (i, j, k) in get_mons(a, b):
                lookup(a, b, i, j, k)
    num_vars = len(var_idx)

    def lin_add(target, mon, vec, scale=Fraction(1)):
        if scale == 0 or not vec:
            return
        cur = target.setdefault(mon, {})
        for vid, c in vec.items():
            nv = cur.get(vid, Fraction(0)) + scale * c
            if nv == 0:
                cur.pop(vid, None)
            else:
                cur[vid] = nv
        if not cur:
            target.pop(mon, None)

    def eval_u(a, b, sp, sq, sc):
        mons = get_mons(a, b)
        if not mons:
            return {}
        mi = max(m[0] for m in mons)
        mj = max(m[1] for m in mons)
        mk = max(m[2] for m in mons)
        pp, pq, pc = [poly_const(1)], [poly_const(1)], [poly_const(1)]
        for _ in range(mi): pp.append(poly_mul(pp[-1], sp))
        for _ in range(mj): pq.append(poly_mul(pq[-1], sq))
        for _ in range(mk): pc.append(poly_mul(pc[-1], sc))
        out = {}
        for (i, j, k) in mons:
            vid = lookup(a, b, i, j, k)
            prod = poly_mul(poly_mul(pp[i], pq[j]), pc[k])
            for m, val in prod.items():
                lin_add(out, m, {vid: Fraction(1)}, val)
        return out

    Q_var, C_var = poly_var(1), poly_var(2)
    rows = []
    for h in range(0, max_lvl + 1):
        for a in range(0, max_lvl + 1):
            for d in range(0, max_lvl + 1):
                subL = (poly_const(-d), Q_var, C_var)
                subR = (poly_add(poly_add(poly_const(-d), Q_var), C_var, Fraction(-1)),
                        poly_const(-a),
                        poly_add(poly_const(-a - d), C_var, Fraction(-1)))
                diff = eval_u(a, h, *subL)
                for m, vec in eval_u(h, d, *subR).items():
                    lin_add(diff, m, vec, Fraction(-1))
                if use_Q_plus and (a + d - h >= 0):
                    for vec in diff.values():
                        if vec: rows.append(vec)
                if use_Q_minus:
                    for k1 in range(0, a + d + 1):
                        out = {}
                        for (i, j, k), vec in diff.items():
                            lin_add(out, (i, j, 0), vec, Fraction(-k1)**k)
                        for vec in out.values():
                            if vec: rows.append(vec)

    rank, null_dim, _ = nullspace_dim_Q(rows, num_vars)
    return num_vars, rank, null_dim, time.time() - t0

if __name__ == "__main__":
    check_extra_spinor_branches()
    verify_superstring_exact(max_lvl=4)

    print("\n=== Exact rational (Q) solves for Theorem 33 (Step 5 & necessity tests) ===")
    configs = [
        ("Lvl<=2, Steps 1+2 ONLY (Q+ & edges, refl)",   2, True,  False, True,  False, 0, True),
        ("Lvl<=2, Steps 1+2 ONLY (no refl)",            2, True,  False, True,  False, 0, False),
        ("Lvl<=2, Steps 1+2 + Q- + X25",                2, True,  True,  True,  True,  0, True),
        ("Lvl<=3, Steps 1+2 ONLY (Q+ & edges, refl)",   3, True,  False, True,  False, 0, True),
        ("Lvl<=3, Steps 1+2 + Q- (refl)",               3, True,  True,  True,  False, 0, True),
        ("Lvl<=3, NO pairing (edges ONLY, refl)",       3, False, False, True,  False, 0, True),
        ("Lvl<=3, even deg + 1 (Q+ & edges, refl)",     3, True,  False, True,  False, 1, True),
        ("Lvl<=3, even deg + 1 (Q+ & Q- & edges, refl)",3, True,  True,  True,  False, 1, True),
    ]
    for label, ml, qp, qm, ed, x25, boost, refl in configs:
        nv, rk, nd, dt = solve_system_Q(ml, qp, qm, ed, x25, boost, refl)
        print(f"  {label:47s}: vars={nv:3d}, rank={rk:3d}, null_dim={nd:2d}  ({dt:.2f}s)")

    print("\n=== Exact rational (Q) solves for pure scalar 2610.01101 (Q+ ONLY vs Q+ & Q-) ===")
    sconfigs = [
        ("Scalar Lvl<=2, Q+ ONLY",             2, True,  False, False),
        ("Scalar Lvl<=2, Q+ AND Q-",           2, True,  True,  False),
        ("Scalar Lvl<=3, Q+ ONLY",             3, True,  False, False),
        ("Scalar Lvl<=3, Q+ AND Q-",           3, True,  True,  False),
        ("Delta (0 bdry) Lvl<=2, Q+ ONLY",     2, True,  False, True),
        ("Delta (0 bdry) Lvl<=2, Q+ AND Q-",   2, True,  True,  True),
        ("Delta (0 bdry) Lvl<=3, Q+ ONLY",     3, True,  False, True),
        ("Delta (0 bdry) Lvl<=3, Q+ AND Q-",   3, True,  True,  True),
    ]
    for label, ml, qp, qm, zb in sconfigs:
        nv, rk, nd, dt = solve_scalar_Q(ml, qp, qm, zb)
        print(f"  {label:40s}: vars={nv:3d}, rank={rk:3d}, null_dim={nd:2d}  ({dt:.2f}s)")
