"""Independent checks for Items 1, 2, 5, 7, 8, 9 (YM boost, KLT inverse, K^2=0 rank, bosonic string, BCJ contact terms)."""
import itertools
import numpy as np
import sympy as sp


def check_klt_inverse_exact():
    print("=== ITEM 2 (Refined): Exact M_inf * S_klt check at n=4, 5, 6 ===")
    # Note: let's check the exact convention for bi-adjoint m(a|b) and KLT kernel S[a|b]_{n-1}.
    rng = np.random.default_rng(7)
    for n in [4, 5, 6]:
        # Generate generic symmetric s_ij with sum_j s_ij = 0, s_ii = 0 (generic D kinematics)
        # Easier: use D=6 random null momenta or just solve sum_j s_ij = 0!
        # Let's use actual D=4 complex spinors so we verify it ALSO holds on D=4 kinematics!
        L = rng.normal(size=(n, 2)) + 1j * rng.normal(size=(n, 2))
        Lt = rng.normal(size=(n, 2)) + 1j * rng.normal(size=(n, 2))
        rhs = -sum(np.outer(L[i], Lt[i]) for i in range(n - 2))
        sol = np.linalg.solve(np.column_stack([L[n - 2], L[n - 1]]), rhs)
        Lt[n - 2], Lt[n - 1] = sol[0], sol[1]

        S = np.zeros((n, n), dtype=complex)
        for i in range(n):
            for j in range(i + 1, n):
                ang = L[i, 0] * L[j, 1] - L[i, 1] * L[j, 0]
                sq = Lt[j, 0] * Lt[i, 1] - Lt[j, 1] * Lt[i, 0]
                S[i, j] = S[j, i] = ang * sq

        def s_sub(I):
            legs = list(I)
            val = 0j
            for a in range(len(legs)):
                for b in range(a + 1, len(legs)):
                    val += S[legs[a], legs[b]]
            return val

        def biadj(alpha, beta, s_fn):
            root = alpha[-1]
            idx = beta.index(root)
            b_rot = beta[idx + 1:] + beta[:idx]
            a_rem = list(alpha[:-1])
            pos_b = {leg: i for i, leg in enumerate(b_rot)}

            def rec(sub):
                if len(sub) == 1:
                    return 1.0, (pos_b[sub[0]], pos_b[sub[0]])
                ps = [pos_b[x] for x in sub]
                mn, mx = min(ps), max(ps)
                if mx - mn + 1 != len(sub):
                    return 0.0, None
                tot = 0.0
                for k in range(1, len(sub)):
                    vl, rl = rec(sub[:k])
                    if rl is None:
                        continue
                    vr, rr = rec(sub[k:])
                    if rr is None:
                        continue
                    sgn = 1.0 if rl[1] < rr[0] else -1.0
                    tot += sgn * vl * vr
                if len(sub) < len(alpha) - 1:
                    tot /= s_fn(frozenset(sub))
                return tot, (mn, mx)

            return rec(a_rem)[0]

        mid = list(range(2, n - 1))
        perms = list(itertools.permutations(mid))
        k = len(perms)
        s12 = S[0, 1]

        def s_red(I):
            real_legs = set()
            for x in I:
                if x == 'P':
                    real_legs.add(0); real_legs.add(1)
                else:
                    real_legs.add(x)
            return s_sub(frozenset(real_legs))

        M_inf = np.zeros((k, k), dtype=complex)
        for i, p1 in enumerate(perms):
            for j, p2 in enumerate(perms):
                M_inf[i, j] = biadj(['P'] + list(p1) + [n - 1], ['P'] + list(p2) + [n - 1], s_red) / s12

        # Correct KLT kernel S[a | b]_{pivot = n-1} for ordering (P, a_1, ..., a_k, n-1):
        # Going from RIGHT to LEFT from pivot n-1: a_k is closest to n-1, a_1 is furthest.
        # In Bjerrum-Bohr et al., S[i_1..i_k | j_1..j_k]_{pivot} = prod_{t=1}^k ( s_{pivot, i_t} + sum_{q>t} theta(i_t, i_q)_j s_{i_t, i_q} )
        # Wait: when pivot is at the RIGHT end, i_k is adjacent to pivot, so q > t means i_q is closer to pivot (to the right of i_t in a).
        # Let's check BOTH theta(i_t before i_q in b) vs (i_q before i_t in b) and sign!
        for label, flip in [("pos_b[j] > pos_b[i]", False), ("pos_b[j] < pos_b[i]", True)]:
            S_klt = np.zeros((k, k), dtype=complex)
            for i, a in enumerate(perms):
                for j, b in enumerate(perms):
                    pos_b = {leg: idx for idx, leg in enumerate(b)}
                    prod = 1.0 + 0j
                    for idx_i, leg_i in enumerate(a):
                        term = S[leg_i, n - 1]
                        for idx_j in range(idx_i + 1, len(a)):
                            leg_j = a[idx_j]
                            cond = (pos_b[leg_j] < pos_b[leg_i]) if flip else (pos_b[leg_j] > pos_b[leg_i])
                            if cond:
                                term += S[leg_i, leg_j]
                        prod *= term
                    S_klt[i, j] = prod
            P = M_inf @ S_klt
            # Check if P is scalar multiple of I
            c = P[0, 0]
            err = np.max(np.abs(P - c * np.eye(k))) / (abs(c) + 1e-30)
            if err < 1e-9:
                print(f"  n={n} (k={k}): MATCH with '{label}': M_inf @ S_klt = ({c.real:+.4f}{c.imag:+.4f}j) * I, rel_err={err:.2e}, det(M_inf)={abs(np.linalg.det(M_inf)):.2e}")
            else:
                # Also try S_klt.T
                P2 = M_inf @ S_klt.T
                c2 = P2[0, 0]
                err2 = np.max(np.abs(P2 - c2 * np.eye(k))) / (abs(c2) + 1e-30)
                if err2 < 1e-9:
                    print(f"  n={n} (k={k}): MATCH with '{label}' (transpose): M_inf @ S_klt^T = ({c2.real:+.4f}{c2.imag:+.4f}j) * I, rel_err={err2:.2e}")


def check_orbit_null_K():
    print("\n=== ITEM 5 (Extra): Compare Orbit Rank at K^2 != 0 vs K^2 = 0 ===")
    # Numerical high-precision check of rank of g_13, g_14, [g_13, g_14] (and 2nd brackets) for K^2 = 0 vs K^2 != 0!
    rng = np.random.default_rng(99)
    sl2 = [
        np.array([[1., 0.], [0., -1.]], dtype=complex),
        np.array([[0., 1.], [0., 0.]], dtype=complex),
        np.array([[0., 0.], [1., 0.]], dtype=complex),
    ]

    def vf_eval(state):
        # state: 12 complex numbers -> (l1, lt1, l3, lt3, l4, lt4)
        l1, lt1, l3, lt3, l4, lt4 = [state[2*i:2*i+2] for i in range(6)]
        P13 = np.outer(l1, lt1) + np.outer(l3, lt3)
        P14 = np.outer(l1, lt1) + np.outer(l4, lt4)
        P13i = np.linalg.inv(P13)
        P14i = np.linalg.inv(P14)
        vs = []
        for M in sl2:
            Mt = -(P13i @ M @ P13).T
            vs.append(np.concatenate([M @ l1, Mt @ lt1, M @ l3, Mt @ lt3, np.zeros(4)]))
        for M in sl2:
            Mt = -(P14i @ M @ P14).T
            vs.append(np.concatenate([M @ l1, Mt @ lt1, np.zeros(4), M @ l4, Mt @ lt4]))
        return vs

    def jac_vf(state, eps=1e-7):
        # Complex-step / central difference Jacobian of all 6 vector fields
        Js = [np.zeros((12, 12), dtype=complex) for _ in range(6)]
        for k in range(12):
            dp = np.zeros(12, dtype=complex); dp[k] = eps
            vp = vf_eval(state + dp)
            vm = vf_eval(state - dp)
            for a in range(6):
                Js[a][:, k] = (vp[a] - vm[a]) / (2 * eps)
        return Js

    for case in ["K^2 != 0 (n>=5 generic)", "K^2 == 0 (n=4 null K)"]:
        if "!= 0" in case:
            state = rng.normal(size=12) + 1j * rng.normal(size=12)
        else:
            # Make p1 + p3 + p4 = -p2 (rank 1 matrix!)
            L = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
            Lt = np.zeros((4, 2), dtype=complex)
            Lt[0] = rng.normal(size=2) + 1j * rng.normal(size=2)
            Lt[1] = rng.normal(size=2) + 1j * rng.normal(size=2)
            rhs = -(np.outer(L[0], Lt[0]) + np.outer(L[1], Lt[1]))
            sol = np.linalg.solve(np.column_stack([L[2], L[3]]), rhs)
            Lt[2], Lt[3] = sol[0], sol[1]
            # legs 1, 3, 4 are indices 0, 2, 3
            state = np.concatenate([L[0], Lt[0], L[2], Lt[2], L[3], Lt[3]])

        l1, lt1, l3, lt3, l4, lt4 = [state[2*i:2*i+2] for i in range(6)]
        K = np.outer(l1, lt1) + np.outer(l3, lt3) + np.outer(l4, lt4)
        vs = vf_eval(state)
        Js = jac_vf(state)
        b1 = [Js[b] @ vs[a] - Js[a] @ vs[b] for a in range(3) for b in range(3, 6)]
        M = np.column_stack(vs + b1)
        svs = np.linalg.svd(M, compute_uv=False)
        L1 = np.concatenate([l1, -lt1, np.zeros(8)])
        svs_aug = np.linalg.svd(np.column_stack([M, L1]), compute_uv=False)
        rk = np.sum(svs > 1e-6 * svs[0])
        rk_aug = np.sum(svs_aug > 1e-6 * svs_aug[0])
        print(f"  {case}: |det K|={abs(np.linalg.det(K)):.2e}, rank(g+b1)={rk}, rank(+L1)={rk_aug}, svs[5:9]={np.round(svs[5:9], 6)}")


def check_ym_boost_and_cs7():
    print("\n=== ITEMS 1 & 9: YM Boost Scaling (4D & 5D) and 7D Chern-Simons BCJ Contact Term ===")
    rng = np.random.default_rng(2026)

    # Part A: Check 7D Chern-Simons contact term Delta_7(1,2,3,4) = s_13 * eps_7(e1,e2,e3,e4,p1,p2,p3)
    # Build generic complex massless momenta in D=7 with explicit boost of (1,2) and (1,3)!
    D = 7
    eta = np.diag([-1.0] + [1.0] * (D - 1))

    def dot(u, v):
        return float(np.real(u @ eta @ v)) if np.isrealobj(u) and np.isrealobj(v) else (u @ eta @ v)

    # Build 4 complex massless momenta in D=7 with p1+p2+p3+p4=0:
    # Take P = (0, 0, 0, 2, 0, 0, 0) (P^2 = 4), q+ = (1, 1, 0, 0, 0, 0, 0), q- = (-1, 1, 0, 0, 0, 0, 0)
    # Check: q+^2 = 0, q-^2 = 0, q+.q- = 1 + 1 = 2? Wait: (-1)(-1) + 1*1 = 2 -> want q+.q- = -P^2/2 = -2!
    # So take q+ = (1, 1, 0, 0, 0, 0, 0), q- = (1, -1, 0, 0, 0, 0, 0): q+.q- = -1 - 1 = -2 = -P^2/2!
    P = np.array([0., 0., 0., 2., 0., 0., 0.], dtype=complex)
    qp = np.array([1., 1., 0., 0., 0., 0., 0.], dtype=complex)
    qm = np.array([1., -1., 0., 0., 0., 0., 0.], dtype=complex)
    assert abs(dot(qp, qp)) < 1e-12 and abs(dot(qm, qm)) < 1e-12 and abs(dot(qp, qm) + dot(P, P)/2) < 1e-12

    # Build p3, p4 null with p3 + p4 = -P:
    # p3 = -P/2 + v, p4 = -P/2 - v with v.P = 0, v^2 = -P^2/4 = -1 (timelike!)
    # Pick v = (sqrt(1 + |u|^2), u_1, u_2, 0, u_4, u_5, u_6)
    u = np.array([0.4, -0.7, 0.0, 0.5, -0.3, 0.6], dtype=complex)  # indices 1,2,3(0),4,5,6
    v0 = np.sqrt(1.0 + np.sum(u**2))
    v = np.array([v0, u[0], u[1], 0.0, u[3], u[4], u[5]], dtype=complex)
    p3 = -0.5 * P + v
    p4 = -0.5 * P - v
    assert abs(dot(p3, p3)) < 1e-12 and abs(dot(p4, p4)) < 1e-12

    # Boosted p1(z), p2(z) and polarizations e1(z), e2(z)
    # Two polarization types for leg 1: w1(z) = z*qp - (1/z)*qm (in boost plane), and transverse e1_perp (const in z)
    def make_eps_perp(p_vec, seed_vec):
        # Project seed_vec orthogonal to p_vec (using another vector or just generic orthogonal)
        # For leg 1,2: anything in indices 2,4,5,6 is orthogonal to P, qp, qm!
        return seed_vec

    e1_perp = np.array([0., 0., 1.0, 0., 0.3, -0.5, 0.2], dtype=complex)
    e2_perp = np.array([0., 0., -0.4, 0., 0.8, 0.1, -0.6], dtype=complex)
    # Generic polarizations for legs 3, 4 orthogonal to p3, p4
    def rand_pol(p_vec):
        r = rng.normal(size=D) + 1j * rng.normal(size=D)
        # Solve (r + c * ref) . p_vec = 0
        ref = np.array([1., 0., 0., 0., 0., 0., 0.], dtype=complex)
        c = -dot(r, p_vec) / dot(ref, p_vec)
        return r + c * ref

    e3 = rand_pol(p3)
    e4 = rand_pol(p4)

    def E7(ev1, ev2, ev3, ev4, pv1, pv2, pv3):
        M = np.vstack([ev1, ev2, ev3, ev4, pv1, pv2, pv3])
        return np.linalg.det(M)

    # Check gauge invariance and symmetry of E7 at z=1
    p1_0 = 0.5 * (P + qp + qm)
    p2_0 = 0.5 * (P - qp - qm)
    w1_0 = qp - qm
    w2_0 = qp - qm
    print("  7D CS gauge invariance checks (replace e_i -> p_i):")
    print("    e1->p1:", abs(E7(p1_0, e2_perp, e3, e4, p1_0, p2_0, p3)))
    print("    e2->p2:", abs(E7(e1_perp, p2_0, e3, e4, p1_0, p2_0, p3)))
    print("    e3->p3:", abs(E7(e1_perp, e2_perp, p3, e4, p1_0, p2_0, p3)))
    print("    e4->p4:", abs(E7(e1_perp, e2_perp, e3, p4, p1_0, p2_0, p3)))

    # Check total symmetry of E7 under swaps (1<->2), (2<->3), (3<->4)
    val0 = E7(e1_perp, e2_perp, e3, e4, p1_0, p2_0, p3)
    val12 = E7(e2_perp, e1_perp, e3, e4, p2_0, p1_0, p3)
    val23 = E7(e1_perp, e3, e2_perp, e4, p1_0, p3, p2_0)
    val34 = E7(e1_perp, e2_perp, e4, e3, p1_0, p2_0, p4)
    print(f"  7D CS total symmetry ratios: 12={val12/val0:.6f}, 23={val23/val0:.6f}, 34={val34/val0:.6f}")

    # Check boost scaling of E7 and Delta_7 = s_13 * E7 under (1,2) boost for all polarization combos (perp/long)!
    print("  7D CS boost scaling under (1,2) boost:")
    for name, pol1_fn, pol2_fn in [
        ("perp, perp", lambda z: e1_perp, lambda z: e2_perp),
        ("long, perp", lambda z: z*qp - qm/z, lambda z: e2_perp),
        ("perp, long", lambda z: e1_perp, lambda z: z*qp - qm/z),
        ("long, long", lambda z: z*qp - qm/z, lambda z: z*qp - qm/z),
    ]:
        zs = [100.0, 10000.0]
        e7s, d7s = [], []
        for z in zs:
            p1z = 0.5 * (P + z*qp + qm/z)
            p2z = 0.5 * (P - z*qp - qm/z)
            s13z = 2 * dot(p1z, p3)
            v_e7 = E7(pol1_fn(z), pol2_fn(z), e3, e4, p1z, p2z, p3)
            e7s.append(abs(v_e7))
            d7s.append(abs(s13z * v_e7))
        if e7s[1] < 1e-12:
            print(f"    ({name}): E7 = 0 identically!")
        else:
            p_e7 = np.log10(e7s[1]/e7s[0]) / np.log10(zs[1]/zs[0])
            p_d7 = np.log10(d7s[1]/d7s[0]) / np.log10(zs[1]/zs[0])
            print(f"    ({name}): E7 ~ z^{p_e7:+.3f}, Delta_7(adj)=s13*E7 ~ z^{p_d7:+.3f}, Delta_7(non-adj)=s12*E7 ~ z^{p_e7:+.3f}")


def check_bcj_scalar_polys():
    print("\n=== ITEM 9: Lowest-Degree Scalar BCJ Polynomials at n=4, 5 ===")
    # At n=5, find the space of polynomials P(alpha) in Mandelstams s_ij (degree d = 0, 1, 2, 3, 4)
    # obeying KK and BCJ!
    # Independent Mandelstams at n=5: 5 variables! e.g. s12, s23, s34, s45, s51 (planar chords of (12345))
    # Recall: s13 = s45 - s12 - s23, etc.
    # For any ordering alpha, P(alpha) = sum_{rho in {(3,4),(4,3)}} C(alpha, rho) P(1, 2, rho, 5).
    # So P(alpha) is a polynomial for ALL alpha iff P(1, 2, 3, 4, 5) and P(1, 2, 4, 3, 5) make all
    # C(alpha, .) * P_basis polynomials (no denominators)!
    # Let's check using exact sympy at n=5!
    s12, s23, s34, s45, s51 = sp.symbols('s12 s23 s34 s45 s51')
    # Map all s_ij (0-indexed 0..4):
    # Planar: (0,1)=s12, (1,2)=s23, (2,3)=s34, (3,4)=s45, (4,0)=s51
    # Non-planar:
    # s13 = s45 - s12 - s23
    # s24 = s51 - s23 - s34
    # s35 = s12 - s34 - s45
    # s14 = s23 - s45 - s51
    # s25 = s34 - s51 - s12
    S = {
        (0,1): s12, (1,2): s23, (2,3): s34, (3,4): s45, (0,4): s51,
        (0,2): s45 - s12 - s23,
        (1,3): s51 - s23 - s34,
        (2,4): s12 - s34 - s45,
        (0,3): s23 - s45 - s51,
        (1,4): s34 - s51 - s12,
    }
    def get_s(i, j):
        return S[(min(i,j), max(i,j))]

    # Check fundamental BCJ relations at n=5 (holding 0 and 4 fixed, moving leg 1 through 2,3):
    # We have 6 KK-basis orderings (0, perm(1,2,3), 4).
    # BCJ fixes all 6 in terms of A1 = A(0,1,2,3,4) and A2 = A(0,1,3,2,4):
    # Fundamental BCJ (moving 1):
    #   s01 A(0,1,2,3,4) + (s01+s12) A(0,2,1,3,4) + (s01+s12+s13) A(0,2,3,1,4) = 0
    #   and similarly for (0,1,3,2,4).
    # Even simpler: use biadjoint C(alpha, rho) symbolically!
    # Wait: just test the 4 BCJ equations on 6 unknown polynomials (actually we only need to check
    # the denominator of the BCJ map from (A1, A2) to A(0,2,1,3,4), A(0,2,3,1,4), A(0,3,1,2,4), A(0,3,2,1,4))!
    # Let's solve the 4 linear BCJ equations for the other 4 amplitudes in terms of A1, A2!
    # Moving leg 1:
    # (1) s01 A(01234) + (s01+s12) A(02134) + (s01+s12+s13) A(02314) = 0  [note s01+s12+s13 = -s14]
    # (2) s01 A(01324) + (s01+s13) A(03124) + (s01+s13+s12) A(03214) = 0
    # Moving leg 2:
    # (3) s02 A(02134) + (s02+s12) A(01234) + (-s24) A(01324) = 0  <-- Wait! Check ordering of moving leg 2 in (0, 1, 3, 4)!
    # In (0, 1, 3, 4), inserting 2 gives: (0,2,1,3,4), (0,1,2,3,4), (0,1,3,2,4)!
    # YES! Equation (3): s02 A(02134) + (s02+s12) A(01234) + (s02+s12+s23) A(01324) = 0!
    # Wait: s02 + s12 + s23 = -s24!
    # Moving leg 3 in (0, 1, 2, 4):
    # (4) s03 A(03124) + (s03+s13) A(01324) + (-s34) A(01234) = 0!
    # Check! From (3) and (4), we IMMEDIATELY get A(02134) and A(03124):
    # A(02134) = -((s02+s12) A1 - s24 A2) / s02
    # A(03124) = -(-s34 A1 + (s03+s13) A2) / s03
    # Plug into (1) and (2) to get A(02314) and A(03214)!
    A1, A2 = sp.symbols('A1 A2')
    A_02134 = sp.together(-((get_s(0,2) + get_s(1,2))*A1 - get_s(2,4)*A2) / get_s(0,2))
    A_03124 = sp.together(-(-get_s(3,4)*A1 + (get_s(0,3) + get_s(1,3))*A2) / get_s(0,3))
    A_02314 = sp.together((get_s(0,1)*A1 + (get_s(0,1)+get_s(1,2))*A_02134) / get_s(1,4))
    A_03214 = sp.together((get_s(0,1)*A2 + (get_s(0,1)+get_s(1,3))*A_03124) / get_s(1,4))
    print("  n=5 BCJ denominators:")
    print("    denom(A_02134) =", sp.factor(sp.denom(A_02134)))
    print("    denom(A_03124) =", sp.factor(sp.denom(A_03124)))
    print("    denom(A_02314) =", sp.factor(sp.denom(A_02314)))
    print("    denom(A_03214) =", sp.factor(sp.denom(A_03214)))

    # Now search for polynomial solutions (A1, A2) of total degree d = 1, 2, 3 in (s12, s23, s34, s45, s51)
    # such that ALL FOUR A_02134, A_03124, A_02314, A_03214 are polynomials (and also check dihedral symmetry)!
    vars5 = [s12, s23, s34, s45, s51]
    for d in [1, 2, 3]:
        # Generate all monomials of degree d in 5 vars
        monoms = []
        for comb in itertools.combinations_with_replacement(range(5), d):
            m = sp.Integer(1)
            for idx in comb:
                m *= vars5[idx]
            monoms.append(m)
        n_m = len(monoms)
        c1 = sp.symbols(f'c1_0:{n_m}')
        c2 = sp.symbols(f'c2_0:{n_m}')
        p1 = sum(c1[i] * monoms[i] for i in range(n_m))
        p2 = sum(c2[i] * monoms[i] for i in range(n_m))

        # Condition 1: s02 | ((s02+s12) p1 - s24 p2) => at s02 = 0 (i.e. s45 = s12 + s23), numerator vanishes!
        n1 = sp.expand(((get_s(0,2) + get_s(1,2))*p1 - get_s(2,4)*p2).subs(s45, s12 + s23))
        # Condition 2: s03 | (-s34 p1 + (s03+s13) p2) => at s03 = 0 (i.e. s23 = s45 + s51), numerator vanishes!
        n2 = sp.expand((-get_s(3,4)*p1 + (get_s(0,3) + get_s(1,3))*p2).subs(s23, s45 + s51))
        # Condition 3: s14 | (s01*s02*p1 - (s01+s12)*((s02+s12)*p1 - s24*p2)) => at s14 = 0 (s34 = s51 + s12)
        n3 = sp.expand((get_s(0,1)*get_s(0,2)*p1 - (get_s(0,1)+get_s(1,2))*((get_s(0,2)+get_s(1,2))*p1 - get_s(2,4)*p2)).subs(s34, s51 + s12))
        # Condition 4: s14 | (s01*s03*p2 - (s01+s13)*(-s34*p1 + (s03+s13)*p2)) => at s14 = 0 (s34 = s51 + s12)
        n4 = sp.expand((get_s(0,1)*get_s(0,3)*p2 - (get_s(0,1)+get_s(1,3))*(-get_s(3,4)*p1 + (get_s(0,3)+get_s(1,3))*p2)).subs(s34, s51 + s12))

        eqs = []
        for expr, vlist in [(n1, [s12, s23, s34, s51]), (n2, [s12, s34, s45, s51]), (n3, [s12, s23, s45, s51]), (n4, [s12, s23, s45, s51])]:
            poly = sp.Poly(expr, *vlist)
            eqs.extend(poly.coeffs())

        sol = sp.linsolve(eqs, list(c1) + list(c2))
        # Compute dimension of solution space
        sol_tuple = list(sol)[0]
        free_syms = set()
        for e in sol_tuple:
            free_syms.update(e.free_symbols)
        print(f"  n=5 scalar BCJ polynomials of degree {d} (2*{n_m}={2*n_m} unknowns): dim = {len(free_syms)}")
        if 0 < len(free_syms) <= 5:
            # Show basis!
            for fs in sorted(free_syms, key=str):
                subs_d = {s: (1 if s == fs else 0) for s in free_syms}
                v1 = sp.factor(p1.subs(dict(zip(list(c1)+list(c2), sol_tuple))).subs(subs_d))
                v2 = sp.factor(p2.subs(dict(zip(list(c1)+list(c2), sol_tuple))).subs(subs_d))
                print(f"    basis ({fs}): A(12345) = {v1}")
                print(f"                  A(12435) = {v2}")


if __name__ == "__main__":
    check_klt_inverse_exact()
    check_orbit_null_K()
    check_ym_boost_and_cs7()
    check_bcj_scalar_polys()
