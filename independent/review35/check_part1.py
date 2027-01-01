"""Independent verification of Lemma C, D=4 orbit argument, and n=4 D=4 kinematics."""
import itertools
import numpy as np
import sympy as sp

def part_orbit_d4():
    print("=== ITEM 5: D=4 Orbit / Lie Algebra of G_13 and G_14 on X_K ===")
    # Represent 3 spinor pairs (l1, lt1, l3, lt3, l4, lt4) in C^12, constraint l1*lt1^T + l3*lt3^T + l4*lt4^T = K.
    # Use exact rational point (over Q or finite field / high-precision floats AND exact Q).
    # First: exact rational point with K = p1 + p3 + p4, det K != 0, s13 != 0, s14 != 0, s34 != 0.
    from fractions import Fraction as F

    def mat_mul(A, B):
        return [[sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]

    def mat_inv(A):
        det = A[0][0]*A[1][1] - A[0][1]*A[1][0]
        return [[A[1][1]/det, -A[0][1]/det], [-A[1][0]/det, A[0][0]/det]]

    def mat_T(A):
        return [[A[0][0], A[1][0]], [A[0][1], A[1][1]]]

    def outer(l, lt):
        return [[l[0]*lt[0], l[0]*lt[1]], [l[1]*lt[0], l[1]*lt[1]]]

    def mat_add(A, B):
        return [[A[i][j] + B[i][j] for j in range(2)] for i in range(2)]

    # Vector fields as functions of state x = (l10, l11, lt10, lt11, l30, l31, lt30, lt31, l40, l41, lt40, lt41)
    # Basis of sl(2): H = [[1,0],[0,-1]], E = [[0,1],[0,0]], Fm = [[0,0],[1,0]]
    sl2 = [
        sp.Matrix([[1, 0], [0, -1]]),
        sp.Matrix([[0, 1], [0, 0]]),
        sp.Matrix([[0, 0], [1, 0]]),
    ]

    x = sp.symbols('l10 l11 lt10 lt11 l30 l31 lt30 lt31 l40 l41 lt40 lt41')
    l1 = sp.Matrix([x[0], x[1]])
    lt1 = sp.Matrix([x[2], x[3]])
    l3 = sp.Matrix([x[4], x[5]])
    lt3 = sp.Matrix([x[6], x[7]])
    l4 = sp.Matrix([x[8], x[9]])
    lt4 = sp.Matrix([x[10], x[11]])

    P13 = l1 * lt1.T + l3 * lt3.T
    P14 = l1 * lt1.T + l4 * lt4.T
    P13_inv = P13.inv()
    P14_inv = P14.inv()

    # Wait: check infinitesimal action of A = I + eps M in SL(2):
    # (I + eps M) P (I + eps Mtilde)^T = P => M P + P Mtilde^T = 0 => Mtilde^T = -P^{-1} M P => Mtilde = -(P^{-1} M P)^T.
    # Let's verify: delta(l1 * lt1^T + l3 * lt3^T) = M P13 + P13 Mtilde^T = M P13 - P13 P13^{-1} M P13 = 0!
    vfs = []
    for M in sl2:
        Mt = -(P13_inv * M * P13).T
        v = sp.Matrix([
            *(M * l1), *(Mt * lt1),
            *(M * l3), *(Mt * lt3),
            0, 0, 0, 0
        ])
        vfs.append(v)
    for M in sl2:
        Mt = -(P14_inv * M * P14).T
        v = sp.Matrix([
            *(M * l1), *(Mt * lt1),
            0, 0, 0, 0,
            *(M * l4), *(Mt * lt4)
        ])
        vfs.append(v)

    # Check tangent to K = P13 + l4*lt4^T at a concrete rational point AND compute exact Lie brackets!
    # Wait: symbolic Lie brackets of 12-dim rational vector fields are fast if we evaluate Jacobian at a rational point?
    # Careful: to evaluate [V, W] at x0, we need dW at x0 (first derivatives).
    # To evaluate [U, [V, W]] at x0, we need 2nd derivatives of W and 1st of V, U.
    # Let's do exact symbolic [X_i, Y_j] first? Or use truncated Taylor jets (dual/jet numbers) at a rational point!
    # Even better: compute 1st brackets [X_a, Y_b] symbolically? Actually let's check if 6 + [X_a, Y_b] ALREADY has rank 8!
    pt = {
        x[0]: sp.Rational(1), x[1]: sp.Rational(2),
        x[2]: sp.Rational(3), x[3]: sp.Rational(-1),
        x[4]: sp.Rational(-1), x[5]: sp.Rational(3),
        x[6]: sp.Rational(2), x[7]: sp.Rational(5),
        x[8]: sp.Rational(4), x[9]: sp.Rational(1),
        x[10]: sp.Rational(-2), x[11]: sp.Rational(3),
    }

    # Check det K, det P13, det P14 at pt
    K_mat = (P13 + l4 * lt4.T).subs(pt)
    print(f"det K = {K_mat.det()}, det P13 = {P13.subs(pt).det()}, det P14 = {P14.subs(pt).det()}")

    # Evaluate vfs and their Jacobians at pt
    v_vals = [v.subs(pt) for v in vfs]
    J_vals = [v.jacobian(x).subs(pt) for v in vfs]

    # Check rank of the 6 base vector fields
    M6 = sp.Matrix.hstack(*v_vals)
    print(f"Rank of 6 generators (g_13 + g_14): {M6.rank()}")

    # Compute first brackets [X_a, Y_b](pt) = J_Y(pt) X(pt) - J_X(pt) Y(pt)
    b1_vals = []
    for a in range(3):
        for b in range(3, 6):
            br = J_vals[b] * v_vals[a] - J_vals[a] * v_vals[b]
            b1_vals.append(br)

    M_all = sp.Matrix.hstack(*(v_vals + b1_vals))
    rk = M_all.rank()
    print(f"Rank of generators + 1st brackets [g_13, g_14] (exact Q): {rk}")

    # Verify all vectors are indeed tangent to X_K (i.e. dK * v = 0)
    K_vec = sp.Matrix([(P13 + l4 * lt4.T)[i, j] for i in range(2) for j in range(2)])
    JK = K_vec.jacobian(x).subs(pt)
    max_err = max(abs(e) for e in (JK * M_all))
    print(f"Tangency check dK * M_all max entry: {max_err}")
    print(f"Rank of dK: {JK.rank()} (so dim T_x X_K = {12 - JK.rank()})")

    # Check specifically whether little-group scaling L1 = (l1, -lt1, 0, 0, 0, 0) is in the column space of M_all!
    L1 = sp.Matrix([x[0], x[1], -x[2], -x[3], 0, 0, 0, 0, 0, 0, 0, 0]).subs(pt)
    M_aug = sp.Matrix.hstack(M_all, L1)
    print(f"Rank of [M_all | L1]: {M_aug.rank()} (L1 in span iff == {rk})")

    # Also check: what about L1 + L3 + L4 (total scaling)?
    Ltot = sp.Matrix([x[0], x[1], -x[2], -x[3], x[4], x[5], -x[6], -x[7], x[8], x[9], -x[10], -x[11]]).subs(pt)
    print(f"Rank of [M_all | Ltot]: {sp.Matrix.hstack(M_all, Ltot).rank()}")

    # Also check if we test the actual finite group orbit on a second random rational point
    # AND check if there is ANY 1-form annihilating M_all in T* X_K
    print("Done Item 5 exact Lie bracket check.\n")


def part_n4_d4():
    print("=== ITEMS 6 & 7: n=4 D=4 Spinor Identities, Poles, and Boost Scaling ===")
    # Check 4-point spinor helicity identities and boost of (2,3) and (1,2)
    rng = np.random.default_rng(42)

    def rand_4pt_kinematics():
        # Generate generic complex 4D massless momenta p1+p2+p3+p4=0
        # Pick l1, l2, l3, l4 random complex 2-vectors; lt1, lt2 random; solve l3 lt3^T + l4 lt4^T = -(l1 lt1^T + l2 lt2^T)
        L = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
        Lt = np.zeros((4, 2), dtype=complex)
        Lt[0] = rng.normal(size=2) + 1j * rng.normal(size=2)
        Lt[1] = rng.normal(size=2) + 1j * rng.normal(size=2)
        rhs = -(np.outer(L[0], Lt[0]) + np.outer(L[1], Lt[1]))
        # [l3, l4] * [lt3^T; lt4^T] = rhs
        M34 = np.column_stack([L[2], L[3]])
        sol = np.linalg.solve(M34, rhs)
        Lt[2], Lt[3] = sol[0], sol[1]
        return L, Lt

    def ang(L, i, j):
        return L[i, 0]*L[j, 1] - L[i, 1]*L[j, 0]

    def sq(Lt, i, j):
        return Lt[i, 0]*Lt[j, 1] - Lt[i, 1]*Lt[j, 0]

    def s_ij(L, Lt, i, j):
        # Convention: s_ij = <ij>[ji] = -<ij>[ij]
        return ang(L, i, j) * sq(Lt, j, i)

    L, Lt = rand_4pt_kinematics()
    # Verify momentum conservation
    Ptot = sum(np.outer(L[i], Lt[i]) for i in range(4))
    assert np.max(np.abs(Ptot)) < 1e-12

    s12 = s_ij(L, Lt, 0, 1)
    s23 = s_ij(L, Lt, 1, 2)
    s13 = s_ij(L, Lt, 0, 2)
    print(f"s12+s23+s13 = {s12+s23+s13:.2e}")

    # Check Y_allplus = [12][34]/(<12><34>) symmetry and identities
    Y12 = sq(Lt, 0, 1)*sq(Lt, 2, 3) / (ang(L, 0, 1)*ang(L, 2, 3))
    Y13 = sq(Lt, 0, 2)*sq(Lt, 1, 3) / (ang(L, 0, 2)*ang(L, 1, 3))
    Y23 = sq(Lt, 1, 2)*sq(Lt, 0, 3) / (ang(L, 1, 2)*ang(L, 0, 3))
    print(f"Y12/Y13 = {Y12/Y13:.12f}, Y12/Y23 = {Y12/Y23:.12f}")

    # Check Delta = s13 * Y12 vs ([12]^2[34]^2/s12 + [23]^2[41]^2/s23) and [13]^2[24]^2/s13
    Delta = s13 * Y12
    alt1 = sq(Lt, 0, 2)**2 * sq(Lt, 1, 3)**2 / s13
    alt2 = -(sq(Lt, 0, 1)**2 * sq(Lt, 2, 3)**2 / s12 + sq(Lt, 1, 2)**2 * sq(Lt, 3, 0)**2 / s23)
    print(f"Delta/alt1 = {Delta/alt1:.12f}, Delta/alt2 = {Delta/alt2:.12f}")

    # Test ALL 4 components of s12 = 0 for Delta = s13 * Y12:
    print("Testing behavior of Delta = s13 * [12][34]/(<12><34>) near all 4 components of s12 = 0:")
    for eps in [1e-3, 1e-6]:
        # Comp A: <12> ~ eps, [34] ~ eps, s13 ~ O(1)
        L_A = L.copy(); Lt_A = Lt.copy()
        L_A[1] = L_A[0] + eps * np.array([1.0, 0.3j])
        # Solve momentum conservation for Lt[2], Lt[3]:
        rhs = -(np.outer(L_A[0], Lt_A[0]) + np.outer(L_A[1], Lt_A[1]))
        sol = np.linalg.solve(np.column_stack([L_A[2], L_A[3]]), rhs)
        Lt_A[2], Lt_A[3] = sol[0], sol[1]
        val_A = s_ij(L_A, Lt_A, 0, 2) * sq(Lt_A, 0, 1)*sq(Lt_A, 2, 3)/(ang(L_A, 0, 1)*ang(L_A, 2, 3))
        print(f"  Comp A (<12>~eps, [34]~eps), eps={eps}: |s12|={abs(s_ij(L_A,Lt_A,0,1)):.2e}, |s13|={abs(s_ij(L_A,Lt_A,0,2)):.2e}, |Delta|={abs(val_A):.6f}")

        # Comp B: [12] ~ eps, <34> ~ eps, s13 ~ O(1)
        L_B = L.copy(); Lt_B = Lt.copy()
        Lt_B[1] = Lt_B[0] + eps * np.array([1.0, -0.7j])
        rhs = -(np.outer(L_B[0], Lt_B[0]) + np.outer(L_B[1], Lt_B[1]))
        # Solve L[2] Lt[2]^T + L[3] Lt[3]^T = rhs for L[2], L[3]
        sol = np.linalg.solve(np.column_stack([Lt_B[2], Lt_B[3]]), rhs.T).T
        L_B[2], L_B[3] = sol[:, 0], sol[:, 1]
        val_B = s_ij(L_B, Lt_B, 0, 2) * sq(Lt_B, 0, 1)*sq(Lt_B, 2, 3)/(ang(L_B, 0, 1)*ang(L_B, 2, 3))
        print(f"  Comp B ([12]~eps, <34>~eps), eps={eps}: |s12|={abs(s_ij(L_B,Lt_B,0,1)):.2e}, |s13|={abs(s_ij(L_B,Lt_B,0,2)):.2e}, |Delta|={abs(val_B):.6f}")

        # Comp C: ALL <ij> ~ eps (all lambda_i near lambda_0)
        l0 = np.array([1.0, 0.5 + 0.2j])
        eta = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
        L_C = np.array([l0 + eps * eta[i] for i in range(4)])
        # Pick Lt_C[0], Lt_C[1] generic, solve for Lt_C[2], Lt_C[3]
        Lt_C = Lt.copy()
        rhs = -(np.outer(L_C[0], Lt_C[0]) + np.outer(L_C[1], Lt_C[1]))
        #Wait: momentum conservation l0 * sum Lt_i = O(eps), so choose sum Lt_i = O(eps) first!
        # Better: solve exact momentum conservation!
        # L_C[0] Lt[0]^T + ... + L_C[3] Lt[3]^T = 0 -> 4 eqs in 8 unknowns Lt
        M_sys = np.zeros((4, 8), dtype=complex)
        for i in range(4):
            M_sys[0, 2*i] = L_C[i, 0]; M_sys[1, 2*i+1] = L_C[i, 0]
            M_sys[2, 2*i] = L_C[i, 1]; M_sys[3, 2*i+1] = L_C[i, 1]
        # Nullspace of M_sys
        _, _, Vh = np.linalg.svd(M_sys)
        v_null = Vh[4:].T @ np.array([1.0, 0.5j, -0.3, 0.8])
        Lt_C = v_null.reshape(4, 2)
        val_C = s_ij(L_C, Lt_C, 0, 2) * sq(Lt_C, 0, 1)*sq(Lt_C, 2, 3)/(ang(L_C, 0, 1)*ang(L_C, 2, 3))
        print(f"  Comp C (all <ij>~eps), eps={eps}: |s12|={abs(s_ij(L_C,Lt_C,0,1)):.2e}, |s13|={abs(s_ij(L_C,Lt_C,0,2)):.2e}, |Delta|={abs(val_C):.2e} (eps*|Delta|={eps*abs(val_C):.4f})")

    # Check boost scaling of A4_YM(--++) = <12>^2 [34]^2 / (s12 s23) under (2,3) boost and (1,2) boost!
    print("\nBoost scaling of A4_YM(1- 2- 3+ 4+) = <12>^2 [34]^2 / (s12 s23):")
    for pair_name, (i, j) in [("(1,2) boost", (0, 1)), ("(2,3) boost", (1, 2)), ("(1,3) non-adj boost", (0, 2))]:
        # Construct boost fixing P = p_i + p_j: in basis (|i>, |j>), L_boost(z) = 1/2 [[z^1/2+z^-1/2, z^1/2-z^-1/2], [z^1/2-z^-1/2, z^1/2+z^-1/2]]
        # Wait: exact Lorentz transformation in spinor space:
        # Let U = [|i>, |j>], Utilde = [|i], |j]]. Then P = U * I * Utilde^T.
        # Map U -> U * B(z), Utilde -> Utilde * (B(z)^{-1})^T => P unchanged!
        vals = []
        zs = [10.0, 100.0, 1000.0]
        for z in zs:
            sqz = np.sqrt(z)
            B = 0.5 * np.array([[sqz + 1/sqz, sqz - 1/sqz], [sqz - 1/sqz, sqz + 1/sqz]])
            Bt = np.linalg.inv(B).T
            Lz = L.copy(); Ltz = Lt.copy()
            U = np.column_stack([L[i], L[j]]) @ B
            Ut = np.column_stack([Lt[i], Lt[j]]) @ Bt
            Lz[i], Lz[j] = U[:, 0], U[:, 1]
            Ltz[i], Ltz[j] = Ut[:, 0], Ut[:, 1]
            # Verify P_ij unchanged
            assert np.max(np.abs(np.outer(Lz[i], Ltz[i]) + np.outer(Lz[j], Ltz[j]) - np.outer(L[i], Lt[i]) - np.outer(L[j], Lt[j]))) < 1e-10
            num = ang(Lz, 0, 1)**2 * sq(Ltz, 2, 3)**2
            den = s_ij(Lz, Ltz, 0, 1) * s_ij(Lz, Ltz, 1, 2)
            vals.append((abs(num), abs(den), abs(num/den)))
        p_num = np.log10(vals[2][0] / vals[1][0])
        p_den = np.log10(vals[2][1] / vals[1][1])
        p_tot = np.log10(vals[2][2] / vals[1][2])
        print(f"  {pair_name}: num=<12>^2[34]^2 ~ z^{p_num:.3f}, den=s12*s23 ~ z^{p_den:.3f}, A4_YM ~ z^{p_tot:.3f}")


def biadjoint_m(alpha, beta, s_func):
    """Compute bi-adjoint scalar amplitude m(alpha|beta) by recursive Berends-Giele / Catalan triangulation."""
    # Exact tree sum using planar cubic trees compatible with alpha and beta!
    # Simpler: recursive formula for m(alpha|beta) using off-shell currents, or enumerating binary trees of alpha
    # and checking compatibility with beta + relative sign!
    n = len(alpha)
    # Fix leg alpha[-1] as root; remaining n-1 legs are alpha[:-1].
    root = alpha[-1]
    # Rotate beta so root is at the end
    idx = beta.index(root)
    beta_rot = beta[idx+1:] + beta[:idx]
    alpha_rem = list(alpha[:-1])

    # Recursive function returning list of (frozenset_of_channels, sign) for all binary trees on a list
    # Actually: a binary tree on alpha_rem corresponds to parenthesizations.
    # It is compatible with beta_rot iff every subtree's leaf set is contiguous in beta_rot!
    # And the relative sign is (-1)^(number of internal vertices where left/right order in alpha_rem is reversed in beta_rot)!
    pos_b = {leg: i for i, leg in enumerate(beta_rot)}

    def sum_trees(sub):
        if len(sub) == 1:
            return 1.0, (pos_b[sub[0]], pos_b[sub[0]])
        # Check if sub is contiguous in beta_rot
        ps = [pos_b[x] for x in sub]
        mn, mx = min(ps), max(ps)
        if mx - mn + 1 != len(sub):
            return 0.0, None
        total = 0.0
        for k in range(1, len(sub)):
            left = sub[:k]
            right = sub[k:]
            val_l, rng_l = sum_trees(left)
            if rng_l is None:
                continue
            val_r, rng_r = sum_trees(right)
            if rng_r is None:
                continue
            # Check relative order in beta_rot
            sign = 1.0 if rng_l[1] < rng_r[0] else -1.0
            total += sign * val_l * val_r
        if len(sub) < n - 1:
            total /= s_func(frozenset(sub))
        return total, (mn, mx)

    val, _ = sum_trees(alpha_rem)
    return val


def part_lemma_c():
    print("\n=== ITEM 2: Lemma C (Bi-adjoint matrix M, inverse, C(alpha, rho), z->inf and z->0) ===")
    rng = np.random.default_rng(123)
    for n in [4, 5, 6]:
        # Build D=5 (or D=4) generic massless momenta with explicit boost of (1, 2)
        D = 4
        # Metric signature (-, +, +, +) -> mostly plus
        eta = np.diag([-1.0, 1.0, 1.0, 1.0])
        # Build P = (0, 0, 0, 2) (spacelike! s12 = P^2 = 4 > 0)
        # Wait: let's build p3..pn massless with sum = -P!
        # Take p3..p_{n-1} random real null with E>0, then solve for p_n? Easier: complex null vectors!
        # Let's construct generic complex momenta in D=4 using spinors, then boost (1,2)!
        L = rng.normal(size=(n, 2)) + 1j * rng.normal(size=(n, 2))
        Lt = rng.normal(size=(n, 2)) + 1j * rng.normal(size=(n, 2))
        # Adjust last two Lt so sum p_i = 0:
        rhs = -sum(np.outer(L[i], Lt[i]) for i in range(n-2))
        sol = np.linalg.solve(np.column_stack([L[n-2], L[n-1]]), rhs)
        Lt[n-2], Lt[n-1] = sol[0], sol[1]

        def get_s_func(z):
            sqz = np.sqrt(z)
            B = 0.5 * np.array([[sqz + 1/sqz, sqz - 1/sqz], [sqz - 1/sqz, sqz + 1/sqz]])
            Bt = np.linalg.inv(B).T
            Lz = L.copy(); Ltz = Lt.copy()
            U = np.column_stack([L[0], L[1]]) @ B
            Ut = np.column_stack([Lt[0], Lt[1]]) @ Bt
            Lz[0], Lz[1] = U[:, 0], U[:, 1]
            Ltz[0], Ltz[1] = Ut[:, 0], Ut[:, 1]
            # Precompute s_ij
            S = np.zeros((n, n), dtype=complex)
            for i in range(n):
                for j in range(i+1, n):
                    ang = Lz[i, 0]*Lz[j, 1] - Lz[i, 1]*Lz[j, 0]
                    sq = Ltz[j, 0]*Ltz[i, 1] - Ltz[j, 1]*Ltz[i, 0]
                    S[i, j] = S[j, i] = ang * sq
            cache = {}
            def s_func(I):
                if I not in cache:
                    legs = list(I)
                    val = 0j
                    for a in range(len(legs)):
                        for b in range(a+1, len(legs)):
                            val += S[legs[a], legs[b]]
                    cache[I] = val
                return cache[I]
            return s_func, S

        # Basis: (0, 1, *rho, n-1) for rho in perms of 2..n-2
        mid = list(range(2, n-1))
        perms = list(itertools.permutations(mid))
        basis = [[0, 1] + list(p) + [n-1] for p in perms]
        # Non-adjacent ordering: e.g. [0, 2, 1, 3, ..., n-1]
        alpha_nonadj = [0, 2, 1] + list(range(3, n))

        # Compute M_inf (from n-1 point with massive leg P = {0, 1}) and KLT kernel S[rho|tau]_{n-1}!
        s0, S0 = get_s_func(1.0)
        s12 = S0[0, 1]
        def s_red(I):
            # I is a subset of {'P', 2, ..., n-2}
            real_legs = set()
            for x in I:
                if x == 'P':
                    real_legs.add(0); real_legs.add(1)
                else:
                    real_legs.add(x)
            return s0(frozenset(real_legs))

        k = len(perms)
        M_inf = np.zeros((k, k), dtype=complex)
        for i, p1 in enumerate(perms):
            for j, p2 in enumerate(perms):
                M_inf[i, j] = biadjoint_m(['P'] + list(p1) + [n-1], ['P'] + list(p2) + [n-1], s_red) / s12

        # Compute KLT kernel S[rho|sigma]_{n-1} with pivot leg n-1!
        # Definition: S[a1..ak | b1..bk]_{n-1} = prod_{i=1}^k ( s_{a_i, n-1} + sum_{j>i: a_j before a_i in b} s_{a_i, a_j} )
        # Wait: let's verify direction of pivot at the RIGHT end (leg n-1)!
        S_klt = np.zeros((k, k), dtype=complex)
        for i, a in enumerate(perms):
            for j, b in enumerate(perms):
                pos_b = {leg: idx for idx, leg in enumerate(b)}
                prod = 1.0 + 0j
                for idx_i, leg_i in enumerate(a):
                    term = S0[leg_i, n-1]
                    for idx_j in range(idx_i + 1, len(a)):
                        leg_j = a[idx_j]
                        if pos_b[leg_j] < pos_b[leg_i]:
                            term += S0[leg_i, leg_j]
                    prod *= term
                S_klt[i, j] = prod

        prod_check = M_inf @ S_klt
        # Wait: check sign convention of biadjoint_m (whether (-1)^(n-3) appears)
        diag_ratio = prod_check[0, 0]
        err_inv = np.max(np.abs(prod_check - diag_ratio * np.eye(k)))
        cond_inf = np.linalg.cond(M_inf)
        print(f"n={n} (dim={(k)}): cond(M_inf)={cond_inf:.2e}, M_inf @ S_klt = ({diag_ratio.real:+.3f})*I, max_err={err_inv:.2e}")

        for regime, zs in [("z->inf", [1e2, 1e4]), ("z->0", [1e-2, 1e-4])]:
            norms_C = []
            diffs_M = []
            for z in zs:
                sf, _ = get_s_func(z)
                Mz = np.zeros((k, k), dtype=complex)
                for i in range(k):
                    for j in range(k):
                        Mz[i, j] = biadjoint_m(basis[i], basis[j], sf)
                row_alpha = np.array([biadjoint_m(alpha_nonadj, basis[j], sf) for j in range(k)])
                C_vec = row_alpha @ np.linalg.inv(Mz)
                norms_C.append(np.linalg.norm(C_vec))
                diffs_M.append(np.linalg.norm(Mz - M_inf))
            # Expected slope: -1 for z->inf, +1 for z->0
            slope_C = np.log10(norms_C[1] / norms_C[0]) / np.log10(zs[1] / zs[0])
            slope_dM = np.log10(diffs_M[1] / diffs_M[0]) / np.log10(zs[1] / zs[0])
            print(f"  {regime}: ||M(z)-M_inf|| ~ z^{slope_dM:+.3f}, ||C(alpha, .)|| ~ z^{slope_C:+.3f}")

if __name__ == "__main__":
    part_orbit_d4()
    part_n4_d4()
    part_lemma_c()
