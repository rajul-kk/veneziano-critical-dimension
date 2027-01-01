"""Independent derivation of the six-point Koba-Nielsen level-2 scalar Gram matrix."""
import sympy as sp


def build_kn_integrand_check():
    """Verify the u-variable Koba-Nielsen integrand in multiplicative coordinates (z2, z3, z4)."""
    z2, z3, z4 = sp.symbols("z2 z3 z4", positive=True)
    m2 = sp.Symbol("m2")
    # Express x2, x3, x4 with x1=0, x5=1, x6=oo
    x4 = z4
    x3 = z3 * z4
    x2 = z2 * z3 * z4
    # Cross-ratios u_{ij} = (x_j - x_{i-1})(x_{j-1} - x_i) / ((x_{j-1} - x_{i-1})(x_j - x_i))
    u13 = sp.simplify(x2 / x3)
    u14 = sp.simplify(x3 / x4)
    u15 = sp.simplify(x4)
    u24 = sp.simplify(x4 * (x3 - x2) / (x3 * (x4 - x2)))
    u35 = sp.simplify((1 - x2) * (x4 - x3) / ((x4 - x2) * (1 - x3)))
    u46 = sp.simplify((1 - x4) / (1 - x3))
    u25 = sp.simplify((x4 - x2) / (x4 * (1 - x2)))
    u36 = sp.simplify((1 - x3) / (1 - x2))
    u26 = sp.simplify(1 - x2)

    # Check ABHY u-equations: u_{ij} + prod_{kl crossing ij} u_{kl} = 1
    assert sp.simplify(u13 + u24 * u25 * u26 - 1) == 0
    assert sp.simplify(u14 + u25 * u26 * u35 * u36 - 1) == 0
    assert sp.simplify(u15 + u26 * u36 * u46 - 1) == 0
    assert sp.simplify(u24 + u13 * u35 * u36 - 1) == 0
    assert sp.simplify(u35 + u14 * u24 * u46 - 1) == 0
    assert sp.simplify(u46 + u15 * u25 * u35 - 1) == 0
    assert sp.simplify(u25 + u13 * u14 * u36 * u46 - 1) == 0
    assert sp.simplify(u36 + u14 * u15 * u24 * u25 - 1) == 0
    assert sp.simplify(u26 + u13 * u14 * u15 - 1) == 0

    # Check measure Jacobian: dx2 dx3 dx4 / (x2 (x3-x2) (x4-x3) (1-x4))
    J = sp.Matrix([[sp.diff(x, z) for z in (z2, z3, z4)] for x in (x2, x3, x4)]).det()
    meas = sp.simplify(J / (x2 * (x3 - x2) * (x4 - x3) * (1 - x4)))
    expected_meas = 1 / (z2 * z3 * z4 * (1 - z2) * (1 - z3) * (1 - z4))
    assert sp.simplify(meas - expected_meas) == 0

    # Express exponents of (1-z2), (1-z3), (1-z4), (1-z2 z3), (1-z3 z4), (1-z2 z3 z4)
    # Using X_ij = (p_i + ... + p_{j-1})^2, p_i^2 = -m2
    p23, p24, p25, p34, p35, p45 = sp.symbols("p23 p24 p25 p34 p35 p45")
    X24 = -2 * m2 + 2 * p23
    X35 = -2 * m2 + 2 * p34
    X46 = -2 * m2 + 2 * p45
    X25 = -3 * m2 + 2 * p23 + 2 * p24 + 2 * p34
    X36 = -3 * m2 + 2 * p34 + 2 * p35 + 2 * p45
    X26 = -4 * m2 + 2 * p23 + 2 * p24 + 2 * p25 + 2 * p34 + 2 * p35 + 2 * p45

    c = 1 + m2
    # Check each factor exponent
    exp_1mz2 = sp.simplify((X24 + m2) - 1)
    exp_1mz3 = sp.simplify((X35 + m2) - 1)
    exp_1mz4 = sp.simplify((X46 + m2) - 1)
    exp_1mz23 = sp.simplify(-(X24 + m2) - (X35 + m2) + (X25 + m2))
    exp_1mz34 = sp.simplify(-(X35 + m2) - (X46 + m2) + (X36 + m2))
    exp_1mz234 = sp.simplify((X35 + m2) - (X25 + m2) - (X36 + m2) + (X26 + m2))

    assert sp.simplify(exp_1mz2 - (2 * p23 - c)) == 0
    assert sp.simplify(exp_1mz3 - (2 * p34 - c)) == 0
    assert sp.simplify(exp_1mz4 - (2 * p45 - c)) == 0
    assert sp.simplify(exp_1mz23 - 2 * p24) == 0
    assert sp.simplify(exp_1mz34 - 2 * p35) == 0
    assert sp.simplify(exp_1mz234 - 2 * p25) == 0
    print("[OK] Koba-Nielsen u-variable integrand and exponents verified.")


def derive_gram_matrix():
    """Derive the 3x3 level-2 scalar Gram matrix from scratch using rest-frame kinematics."""
    m2, D = sp.symbols("m2 D")
    c = 1 + m2
    e = 2 + m2
    z2, z3, z4 = sp.symbols("z2 z3 z4")
    p23, p24, p25, p34, p35, p45 = sp.symbols("p23 p24 p25 p34 p35 p45")

    # Non-pole part of Koba-Nielsen integrand
    F = (
        (1 - z2) ** (2 * p23 - c)
        * (1 - z3) ** (2 * p34 - c)
        * (1 - z4) ** (2 * p45 - c)
        * (1 - z2 * z3) ** (2 * p24)
        * (1 - z3 * z4) ** (2 * p35)
        * (1 - z2 * z3 * z4) ** (2 * p25)
    )

    # Extract coefficient of z3^2 (level 2 in X14)
    # Use log-derivative expansion: F = exp(sum a_k log(1 - u_k))
    # Easier: expand F in z3 to order 2 directly
    F_z3_2 = sp.simplify(sp.series(F, z3, 0, 3).removeO().coeff(z3, 2))
    # Extract coefficients of z2^{n2} z4^{n4} for n2, n4 in {0, 1}
    res = {}
    for n2 in (0, 1):
        for n4 in (0, 1):
            t = sp.series(F_z3_2, z2, 0, n2 + 1).removeO().coeff(z2, n2)
            t = sp.series(t, z4, 0, n4 + 1).removeO().coeff(z4, n4)
            res[(n2, n4)] = sp.expand(t)

    # Express dot products in rest frame of p = p1+p2+p3 = (sqrt(e), 0)
    # Mostly-plus metric: u.v = -u0*v0 + vec(u).vec(v)
    # Left side (level n2 on X13):
    #   q = p1 + p2, q^2 = -(m2 + n2), p3 = p - q, p3^2 = -m2
    #   p3 = (E3, v3), q = (Eq, -v3), Eq + E3 = sqrt(e)
    #   k = (p2 - p1)/2, p2 = q/2 + k, p1 = q/2 - k, k.q = 0, k^2 = (n2 - 3*m2)/4
    #   kappa = k.p = -k0 * sqrt(e) => k0 = -kappa / sqrt(e)
    #   k.q = 0 => -k0*Eq - vk.v3 = 0 => vk.v3 = -k0*Eq = kappa*Eq/sqrt(e)
    # Right side (level n4 on X15), mirrored parameterization:
    #   p4 + p5 + p6 = -p = (-sqrt(e), 0)
    #   q' = p5 + p6, q'^2 = -(m2 + n4), p4 = -p - q'
    #   p4 = (-E3', -v3'), q' = (-Eq', +v3')   [mirror of p3=(E3,v3), q=(Eq,-v3)]
    #   k' = (p6 - p5)/2, so p5 = q'/2 - k', p6 = q'/2 + k'
    #   [At mirror point p4=-p3, p5=-p2, p6=-p1: v3'=v3, k'=k, kappa'=k'.p = kappa]
    #   k'.q' = 0 => -k0'*(-Eq') + vk'.v3' = 0 => vk'.v3' = -k0'*Eq' = kappa'*Eq'/sqrt(e)
    #   Note: k'.p = -k0' * sqrt(e) = kappa' => k0' = -kappa' / sqrt(e)
    #   Check p5 = q'/2 - k' = (-Eq'/2 - k0', v3'/2 - vk')
    #   At mirror point: p5 = (-Eq/2 + kappa/sqrt(e), v3/2 - vk) = - (Eq/2 - kappa/sqrt(e), -v3/2 + vk) = -(q/2 + k) = -p2! EXACT!

    kap, kap_p = sp.symbols("kap kap_p")
    # Spatial dot products between left {v3, vk} and right {v3', vk'}
    # Let's name them:
    d_33, d_3k, d_k3, d_kk = sp.symbols("d_33 d_3k d_k3 d_kk")

    def left_kin(n2):
        # 2*sqrt(e)*E3 = e - n2
        E3_se = (e - n2) / 2  # E3 * sqrt(e)
        Eq_se = (e + n2) / 2  # Eq * sqrt(e)
        k0_se = -kap  # k0 * sqrt(e)
        # Spatial norms (bilinear v.v):
        v3_sq = E3_se**2 / e - m2
        vk_sq = k0_se**2 / e + (n2 - 3 * m2) / 4
        vk_v3 = kap * Eq_se / e
        # Energies * sqrt(e):
        E2_se = Eq_se / 2 + k0_se
        # p2.p3 = -E2*E3 + (-v3/2 + vk).v3 = -E2*E3 - v3^2/2 + vk.v3
        p23_val = sp.simplify(-E2_se * E3_se / e - v3_sq / 2 + vk_v3)
        # Double check via (p2+p3)^2 = (p - p1)^2 = -e - m2 + 2 p.p1:
        # p1 = q/2 - k => E1*sqrt(e) = Eq_se/2 - k0_se => p.p1 = -E1*sqrt(e)
        # (p2+p3)^2 = (p - p1)^2 = p^2 + p1^2 - 2 p.p1 = -e - m2 + 2*E1*sqrt(e)
        # E1*sqrt(e) = Eq_se/2 - k0_se
        # 2*p23 = (p2+p3)^2 + 2*m2 = -e + m2 + Eq_se - 2*k0_se
        p23_check = sp.simplify((-e + m2 + Eq_se - 2 * k0_se) / 2)
        assert sp.simplify(p23_val - p23_check) == 0, f"p23 mismatch: {p23_val} vs {p23_check}"
        return {
            "E3_se": E3_se,
            "Eq_se": Eq_se,
            "E2_se": E2_se,
            "k0_se": k0_se,
            "v3_sq": v3_sq,
            "vk_sq": vk_sq,
            "vk_v3": vk_v3,
            "p23": p23_val,
        }

    def avg_O_Dm1(expr, L, R):
        """Average a polynomial of degree <= 2 in {d_33, d_3k, d_k3, d_kk} over O(D-1).
        Here d_ab = vec(a_L) . (R vec(b_R)), with a_L in {v3, vk}, b_R in {v3', vk'}.
        <d_ab> = 0, <d_ab d_cd> = (vec(a_L).vec(c_L)) * (vec(b_R).vec(d_R)) / (D - 1).
        """
        poly = sp.Poly(sp.expand(expr), d_33, d_3k, d_k3, d_kk)
        dots_L = {
            ("3", "3"): L["v3_sq"],
            ("3", "k"): L["vk_v3"],
            ("k", "3"): L["vk_v3"],
            ("k", "k"): L["vk_sq"],
        }
        dots_R = {
            ("3", "3"): R["v3_sq"],
            ("3", "k"): R["vk_v3"],
            ("k", "3"): R["vk_v3"],
            ("k", "k"): R["vk_sq"],
        }
        idx_map = [("3", "3"), ("3", "k"), ("k", "3"), ("k", "k")]
        out = sp.Integer(0)
        for monom, coeff in poly.terms():
            deg = sum(monom)
            if deg == 0:
                out += coeff
            elif deg == 1:
                continue  # odd degree averages to 0
            elif deg == 2:
                # Find the two factors (may be same)
                factors = []
                for pos, power in enumerate(monom):
                    for _ in range(power):
                        factors.append(idx_map[pos])
                (a, b), (c_idx, d_idx) = factors
                out += coeff * dots_L[(a, c_idx)] * dots_R[(b, d_idx)] / (D - 1)
            else:
                raise ValueError(f"Unexpected degree {deg} in spatial dot products!")
        return sp.simplify(out)

    L_kin = {n2: left_kin(n2) for n2 in (0, 1)}
    R_kin = {
        n4: {
            k: v.subs(kap, kap_p) if isinstance(v, sp.Basic) else v
            for k, v in left_kin(n4).items()
        }
        for n4 in (0, 1)
    }

    avg_res = {}
    for n2 in (0, 1):
        for n4 in (0, 1):
            L = L_kin[n2]
            R = R_kin[n4]
            # Dot products between left (p2, p3) and right (p4, p5):
            # p3 = (E3, v3), p2 = (E2, -v3/2 + vk)
            # p4 = (-E3', -v3'), p5 = (-E2', v3'/2 - vk')
            # Mostly-plus u.v = -u0*v0 + vec(u).vec(v):
            sub_dict = {
                p23: L["p23"],
                p45: R["p23"],  # p4.p5 = (-p3').(-p2') = p2'.p3'
                p34: L["E3_se"] * R["E3_se"] / e - d_33,
                p35: L["E3_se"] * R["E2_se"] / e + d_33 / 2 - d_3k,
                p24: L["E2_se"] * R["E3_se"] / e + d_33 / 2 - d_k3,
                p25: L["E2_se"] * R["E2_se"] / e - d_33 / 4 + d_3k / 2 + d_k3 / 2 - d_kk,
            }
            expr = res[(n2, n4)].subs(sub_dict)
            avg_res[(n2, n4)] = avg_O_Dm1(expr, L, R)

    # Check that (0,0) is independent of kap, kap_p; (1,0) is linear in kap; (0,1) linear in kap_p;
    # (1,1) bilinear in (kap, kap_p)!
    assert sp.diff(avg_res[(0, 0)], kap) == 0 and sp.diff(avg_res[(0, 0)], kap_p) == 0
    assert sp.diff(avg_res[(1, 0)], kap_p) == 0 and sp.diff(avg_res[(1, 0)], kap, 2) == 0
    assert sp.diff(avg_res[(0, 1)], kap) == 0 and sp.diff(avg_res[(0, 1)], kap_p, 2) == 0
    assert sp.diff(avg_res[(1, 1)], kap, 2) == 0 and sp.diff(avg_res[(1, 1)], kap_p, 2) == 0
    print("[OK] Degrees in kappa and kappa' verified: (0,0) const, (1,0) lin in kap, (1,1) bilin.")

    # Assemble 3x3 Gram matrix in basis (v, u, w):
    # v: n2=0 (const)
    # u: n2=1, coeff of kap^0
    # w: n2=1, coeff of kap^1
    G00 = sp.factor(avg_res[(0, 0)])
    G10 = sp.factor(avg_res[(1, 0)].subs(kap, 0))
    G20 = sp.factor(sp.diff(avg_res[(1, 0)], kap))
    G01 = sp.factor(avg_res[(0, 1)].subs(kap_p, 0))
    G02 = sp.factor(sp.diff(avg_res[(0, 1)], kap_p))
    G11 = sp.factor(avg_res[(1, 1)].subs({kap: 0, kap_p: 0}))
    G12 = sp.factor(sp.diff(avg_res[(1, 1)], kap_p).subs(kap, 0))
    G21 = sp.factor(sp.diff(avg_res[(1, 1)], kap).subs(kap_p, 0))
    G22 = sp.factor(sp.diff(avg_res[(1, 1)], kap, kap_p))

    G = sp.Matrix([[G00, G01, G02], [G10, G11, G12], [G20, G21, G22]])
    assert G == G.T, "Gram matrix is not symmetric!"
    print("[OK] Gram matrix G is symmetric.")
    print("\nG00 (4-pt level-2 scalar residue) =", G00)
    print("G00 factored in (D, m2):", sp.factor(G00))
    detG = sp.factor(G.det())
    print("\ndet(G) =", detG)

    # Check the D-independent vector y0 from combination of (v, u, w)
    # Let's find the null vector of the D-dependent part of G directly!
    # Separate G = G_indep + (1/(D-1)) * G_dep
    G_dep = sp.Matrix([[sp.simplify(sp.limit((D - 1) * G[i, j], D, 1)) for j in range(3)] for i in range(3)])
    G_indep = sp.Matrix([[sp.simplify(G[i, j] - G_dep[i, j] / (D - 1)) for j in range(3)] for i in range(3)])
    print("\nRank of D-dependent part G_dep:", G_dep.rank())
    # Wait: compute nullspace of G_dep!
    ns = G_dep.nullspace()
    print("Nullspace of G_dep (vectors whose norm is D-independent):")
    for vec in ns:
        v_clean = sp.simplify(vec)
        norm_v = sp.factor((v_clean.T * G * v_clean)[0])
        print("  vec =", list(v_clean), "-> norm =", norm_v)

    # Evaluate numerically for several (m2, D), including control m2=-1
    print("\n--- Numerical eigenvalue checks ---")
    tests = [
        (sp.Rational(-1, 1), 3, "CONTROL bosonic string D=3"),
        (sp.Rational(-1, 1), 4, "CONTROL bosonic string D=4"),
        (sp.Rational(-1, 1), 10, "CONTROL bosonic string D=10"),
        (sp.Rational(-1, 1), 25, "CONTROL bosonic string D=25"),
        (sp.Rational(-1, 1), 26, "CONTROL bosonic string D=26"),
        (sp.Rational(-1, 1), 27, "CONTROL bosonic string D=27 (ghost!)"),
        (sp.Rational(-1, 2), 3, "m2=-1/2, D=3 (real kinematics)"),
        (sp.Rational(-1, 2), 4, "m2=-1/2, D=4 (real kinematics)"),
        (sp.Rational(-1, 2), 26, "m2=-1/2, D=26 (real kinematics)"),
        (sp.Integer(0), 3, "m2=0, D=3 (real kinematics)"),
        (sp.Integer(0), 4, "m2=0, D=4 (real kinematics)"),
        (sp.Integer(0), 10, "m2=0, D=10 (real kinematics)"),
        (sp.Rational(1, 4), 4, "m2=1/4, D=4 (p3 imaginary at n2=1, k real)"),
        (sp.Integer(1), 4, "m2=1, D=4 (all spatial momenta imaginary)"),
        (sp.Integer(1), 10, "m2=1, D=10 (all spatial momenta imaginary)"),
        (sp.Integer(5), 4, "m2=5, D=4 (deep below threshold)"),
    ]
    import numpy as np
    for m2_val, D_val, label in tests:
        G_num = np.array(G.subs({m2: m2_val, D: D_val}).evalf(), dtype=float)
        evals = np.linalg.eigvalsh(G_num)
        print(f"  {label:42s}: eigvals = {np.round(evals, 6)}, det = {np.linalg.det(G_num):.6e}")

    # Also check explicit G at m2 = -1
    print("\nG at m2 = -1 (bosonic string):")
    sp.pprint(sp.simplify(G.subs(m2, -1)))
    print("Rank of G at m2 = -1 (general D):", sp.simplify(G.subs(m2, -1)).rank())
    print("Leading minor G00 at m2=-1:", sp.factor(G00.subs(m2, -1)))
    print("2x2 minor (v,w) at m2=-1:", sp.factor(G.extract([0, 2], [0, 2]).det().subs(m2, -1)))

    return G


def numerical_kinematics_check():
    """Verify the O(D-1) average numerically on explicit 4D real/complex momenta."""
    import numpy as np
    rng = np.random.default_rng(42)

    def kn_res_z3_2(p23, p24, p25, p34, p35, p45, m2):
        """Return dict of (n2, n4) residues for n2,n4 in {0,1} numerically from Taylor expansion."""
        c = 1.0 + m2
        # F(z2, z3, z4) = exp(sum a_k log(1 - u_k))
        # Expand log F in z3:
        # log F = L0(z2, z4) + z3 * L1(z2, z4) + z3^2 * L2(z2, z4) + ...
        # L0 = (2*p23 - c)*log(1-z2) + (2*p45 - c)*log(1-z4)
        # L1 = -(2*p34 - c) - 2*p24*z2 - 2*p35*z4 - 2*p25*z2*z4
        # L2 = -(2*p34 - c)/2 - p24*z2^2 - p35*z4^2 - p25*z2^2*z4^2
        # Coeff of z3^2 in F is exp(L0) * (L1^2 / 2 + L2)
        # Expand exp(L0) to order 1 in z2, z4:
        # (1 - (2*p23 - c)*z2) * (1 - (2*p45 - c)*z4)
        # Expand L1^2/2 + L2 to order 1 in z2, z4:
        # Note L2 has NO z2^1 or z4^1 terms! Only constant -(2*p34 - c)/2!
        a0 = -(2 * p34 - c)
        a2 = -2 * p24
        a4 = -2 * p35
        a24 = -2 * p25
        # L1 = a0 + a2*z2 + a4*z4 + a24*z2*z4
        # L1^2/2 + L2 up to z2^1 z4^1:
        c00 = a0 * a0 / 2 + a0 / 2
        c10 = a0 * a2
        c01 = a0 * a4
        c11 = a0 * a24 + a2 * a4
        # Multiply by (1 - b2*z2)*(1 - b4*z4) where b2 = 2*p23-c, b4 = 2*p45-c
        b2 = 2 * p23 - c
        b4 = 2 * p45 - c
        return {
            (0, 0): c00,
            (1, 0): c10 - b2 * c00,
            (0, 1): c01 - b4 * c00,
            (1, 1): c11 - b2 * c01 - b4 * c10 + b2 * b4 * c00,
        }

    def make_side(m2, n_sub, kap, D=4):
        """Construct explicit (p1, p2, p3) in rest frame of p=(sqrt(e), 0) with p_i^2=-m2, (p1+p2)^2=-(m2+n_sub)."""
        e = 2.0 + m2
        se = np.sqrt(e)
        E3 = (e - n_sub) / (2 * se)
        Eq = (e + n_sub) / (2 * se)
        v3_sq = E3**2 - m2
        # Put v3 along axis 0 (may be complex if v3_sq < 0)
        v3 = np.zeros(D - 1, dtype=complex)
        v3[0] = np.sqrt(complex(v3_sq))
        k0 = -kap / se
        # vk . v3 = -k0 * Eq = kap * Eq / se => vk[0] = kap * Eq / (se * v3[0])
        vk = np.zeros(D - 1, dtype=complex)
        vk[0] = (kap * Eq / se) / v3[0]
        vk_sq = k0**2 + (n_sub - 3 * m2) / 4.0
        rem = vk_sq - vk[0] ** 2
        vk[1] = np.sqrt(complex(rem))
        p3 = np.concatenate([[E3], v3])
        q = np.concatenate([[Eq], -v3])
        k = np.concatenate([[k0], vk])
        p2 = q / 2 + k
        p1 = q / 2 - k
        # Verify on-shell conditions
        eta = np.diag([-1.0] + [1.0] * (D - 1))
        for pi in (p1, p2, p3):
            assert abs(pi @ eta @ pi + m2) < 1e-11
        assert abs((p1 + p2) @ eta @ (p1 + p2) + (m2 + n_sub)) < 1e-11
        assert abs((p1 + p2 + p3) @ eta @ (p1 + p2 + p3) + e) < 1e-11
        return p1, p2, p3

    # Test with real kinematics (m2=0, D=4) and complex kinematics (m2=1, D=4) using exact Haar-random O(3)
    # Wait: even better, use a 24-element octahedral subgroup of O(3) (exact 2-design for O(3)!)
    # Wait: signed permutations of 3 axes (48 elements = hyperoctahedral group B_3):
    # Check if B_3 is an exact 2-design for O(3): <R_ab> = 0, <R_ab R_cd> = (1/3) delta_ac delta_bd!
    import itertools
    B3 = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((-1.0, 1.0), repeat=3):
            R = np.zeros((3, 3))
            for i in range(3):
                R[i, perm[i]] = signs[i]
            B3.append(R)
    # Verify exact 2-design property of B3 for O(3)
    avg2 = np.mean([np.einsum("ab,cd->abcd", R, R) for R in B3], axis=0)
    expected2 = np.einsum("ac,bd->abcd", np.eye(3), np.eye(3)) / 3.0
    assert np.allclose(avg2, expected2), "B3 is not an exact 2-design!"

    eta = np.diag([-1.0, 1.0, 1.0, 1.0])
    for m2_val, kap_step in ((0.0, 0.1), (-0.5, 0.1), (1.0, 1.0), (-1.0, 0.1)):
        # Check if momenta are strictly real for (n2=1, kap=kap_step)
        p1t, p2t, p3t = make_side(m2_val, 1, kap_step, D=4)
        is_real = max(np.max(np.abs(x.imag)) for x in (p1t, p2t, p3t)) < 1e-12
        # Compute 3x3 Gram matrix by evaluating (n2, n4) at kap in {0, kap_step}
        def eval_avg(n2, n4, kap_val, kapp_val):
            p1, p2, p3 = make_side(m2_val, n2, kap_val, D=4)
            p1p, p2p, p3p = make_side(m2_val, n4, kapp_val, D=4)
            vals = []
            for R in B3:
                # Mirror and rotate right side: p4 = (-E3', -R v3'), p5 = (-E2', -R v2')
                R4 = np.eye(4)
                R4[1:, 1:] = R
                p4 = -(R4 @ p3p)
                p5 = -(R4 @ p2p)
                p23 = p2 @ eta @ p3
                p24 = p2 @ eta @ p4
                p25 = p2 @ eta @ p5
                p34 = p3 @ eta @ p4
                p35 = p3 @ eta @ p5
                p45 = p4 @ eta @ p5
                vals.append(kn_res_z3_2(p23, p24, p25, p34, p35, p45, m2_val)[(n2, n4)])
            return np.mean(vals)

        M00 = eval_avg(0, 0, 0.0, 0.0)
        M10_0 = eval_avg(1, 0, 0.0, 0.0)
        M10_1 = (eval_avg(1, 0, kap_step, 0.0) - M10_0) / kap_step
        M01_0 = eval_avg(0, 1, 0.0, 0.0)
        M01_1 = (eval_avg(0, 1, 0.0, kap_step) - M01_0) / kap_step
        M11_00 = eval_avg(1, 1, 0.0, 0.0)
        M11_10 = (eval_avg(1, 1, kap_step, 0.0) - M11_00) / kap_step
        M11_01 = (eval_avg(1, 1, 0.0, kap_step) - M11_00) / kap_step
        M11_11 = (eval_avg(1, 1, kap_step, kap_step) - M11_00 - M11_10 * kap_step - M11_01 * kap_step) / (kap_step**2)

        G_num = np.array([
            [M00, M01_0, M01_1],
            [M10_0, M11_00, M11_01],
            [M10_1, M11_10, M11_11],
        ])
        assert np.max(np.abs(G_num.imag)) < 1e-11
        G_num = G_num.real
        evals = np.linalg.eigvalsh(G_num)
        print(f"[EXACT B3 O(3) AVG] m2={m2_val:5.1f} (n2=1 real={is_real}), D=4: eigvals={np.round(evals, 6)}, det={np.linalg.det(G_num):.6e}")


if __name__ == "__main__":
    build_kn_integrand_check()
    derive_gram_matrix()
    numerical_kinematics_check()
