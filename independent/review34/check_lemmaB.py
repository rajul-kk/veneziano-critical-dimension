"""Independent verification of Lemma B (poles in 4D spinor-helicity kinematics)."""
import itertools
import numpy as np


def spinor_to_p(lam, tlam):
    """Map 2x2 spinor outer product lam_a tlam_adot to 4-vector p in mostly-plus (-,+,+,+)."""
    # P_{a adot} = [[E+z, x-iy], [x+iy, E-z]] => det P = E^2 - x^2 - y^2 - z^2 = -p^2
    #Wait: for s_ij = 2 p_i.p_j = -det(P_i + P_j) = <ij>[ji] (up to sign)
    M = np.outer(lam, tlam)
    E = 0.5 * (M[0, 0] + M[1, 1])
    pz = 0.5 * (M[0, 0] - M[1, 1])
    px = 0.5 * (M[0, 1] + M[1, 0])
    py = 0.5j * (M[0, 1] - M[1, 0])
    return np.array([E, px, py, pz], dtype=complex)


def angle(l1, l2):
    return l1[0] * l2[1] - l1[1] * l2[0]


def square(t1, t2):
    return t1[0] * t2[1] - t1[1] * t2[0]


def dot4(p, q):
    return -p[0] * q[0] + p[1] * q[1] + p[2] * q[2] + p[3] * q[3]


def s_I_4d(ps, I):
    P = sum(ps[i] for i in I)
    return dot4(P, P)


def random_4d_kinematics(n, rng):
    """Generate generic complex 4D null spinors (lam, tlam) obeying momentum conservation."""
    lam = rng.normal(size=(n, 2)) + 1j * rng.normal(size=(n, 2))
    tlam = rng.normal(size=(n, 2)) + 1j * rng.normal(size=(n, 2))
    # Solve lam_{n-2} tlam_{n-2} + lam_{n-1} tlam_{n-1} = -sum_{i=0}^{n-3} lam_i tlam_i
    # By solving linear system for tlam_{n-2}, tlam_{n-1} given generic lam_{n-2}, lam_{n-1}!
    rhs = -sum(np.outer(lam[i], tlam[i]) for i in range(n - 2))
    L = np.column_stack([lam[n - 2], lam[n - 1]])  # 2x2 invertible
    sol = np.linalg.solve(L, rhs)  # rows are tlam_{n-2}, tlam_{n-1}
    tlam[n - 2] = sol[0]
    tlam[n - 1] = sol[1]
    ps = [spinor_to_p(lam[i], tlam[i]) for i in range(n)]
    assert np.allclose(sum(ps), 0, atol=1e-11)
    assert all(abs(dot4(p, p)) < 1e-11 for p in ps)
    return lam, tlam, ps


def rotate_pair_4d(lam, tlam, a, b, theta):
    """Apply SL(2,C) rotation in the (a,b) plane fixing p_a + p_b (for s_ab != 0)."""
    # p_a + p_b = L @ T where L = [lam_a, lam_b], T = [tlam_a; tlam_b].
    # For any g in SL(2, C), (L g) (g^{-1} T) = L T = p_a + p_b!
    # That's a 3-complex-dim connected group SL(2,C) = Spin(3,C)!
    c, s = np.cos(theta), np.sin(theta)
    g = np.array([[c, s], [-s, c]], dtype=complex)  # in SL(2,C)
    # Also include non-trivial off-diagonal SL(2,C) element so we probe all directions
    g2 = np.array([[1.0, 0.3j * theta], [0.2 * theta, 1.0 + 0.06j * theta * theta]], dtype=complex)
    G = g @ g2
    Ginv = np.linalg.inv(G)
    lam2 = lam.copy()
    tlam2 = tlam.copy()
    L = np.column_stack([lam[a], lam[b]]) @ G
    T = Ginv @ np.vstack([tlam[a], tlam[b]])
    lam2[a], lam2[b] = L[:, 0], L[:, 1]
    tlam2[a], tlam2[b] = T[0, :], T[1, :]
    ps2 = [spinor_to_p(lam2[i], tlam2[i]) for i in range(len(lam))]
    return lam2, tlam2, ps2


def make_on_channel_4d(n, I, c_val, branch, rng):
    """Construct a generic point in 4D spinor-helicity space on {s_I = c_val} (or <ij>=0, [ij]=0)."""
    I = list(I)
    Ic = [i for i in range(n) if i not in I]
    # Build momenta on I side summing to P_I with P_I^2 = c_val, and on Ic side summing to -P_I
    lam = rng.normal(size=(n, 2)) + 1j * rng.normal(size=(n, 2))
    tlam = rng.normal(size=(n, 2)) + 1j * rng.normal(size=(n, 2))

    if len(I) == 2 and c_val == 0.0:
        i0, i1 = I
        if branch == 'angle':
            lam[i1] = (rng.normal() + 1j * rng.normal()) * lam[i0]
        elif branch == 'square':
            tlam[i1] = (rng.normal() + 1j * rng.normal()) * tlam[i0]
        P_I_mat = np.outer(lam[i0], tlam[i0]) + np.outer(lam[i1], tlam[i1])
        # Now solve Ic side summing to -P_I_mat (len(Ic) >= 3 for n >= 5)
        rhs = -P_I_mat - sum(np.outer(lam[k], tlam[k]) for k in Ic[:-2])
        L = np.column_stack([lam[Ic[-2]], lam[Ic[-1]]])
        sol = np.linalg.solve(L, rhs)
        tlam[Ic[-2]], tlam[Ic[-1]] = sol[0], sol[1]
    else:
        # Generate generic spinors for I, rescale ALL lam on I by alpha so P_I^2 = c_val (if c_val != 0)
        # Or if c_val == 0 and |I| >= 3: adjust one tlam on I to make det(P_I) = 0!
        if c_val != 0.0:
            P_mat = sum(np.outer(lam[k], tlam[k]) for k in I)
            cur_s = -np.linalg.det(P_mat)  # Wait: check sign of s_I vs det(P_mat)!
            # Check: M = lam tlam^T, E=(M00+M11)/2, pz=(M00-M11)/2, px=(M01+M10)/2, py=i(M01-M10)/2
            # -E^2 + px^2 + py^2 + pz^2 = -(M00 M11 - M01 M10) = -det(M)!
            scale = np.sqrt(c_val / cur_s)
            for k in I:
                lam[k] *= scale
            P_I_mat = sum(np.outer(lam[k], tlam[k]) for k in I)
        else:
            # |I| >= 3, c_val == 0: set P_I_mat = rank-1 matrix u v^T!
            u = rng.normal(size=2) + 1j * rng.normal(size=2)
            v = rng.normal(size=2) + 1j * rng.normal(size=2)
            P_I_mat = np.outer(u, v)
            rhs_I = P_I_mat - sum(np.outer(lam[k], tlam[k]) for k in I[:-2])
            L_I = np.column_stack([lam[I[-2]], lam[I[-1]]])
            sol_I = np.linalg.solve(L_I, rhs_I)
            tlam[I[-2]], tlam[I[-1]] = sol_I[0], sol_I[1]
        # Solve Ic side summing to -P_I_mat
        rhs = -P_I_mat - sum(np.outer(lam[k], tlam[k]) for k in Ic[:-2])
        L = np.column_stack([lam[Ic[-2]], lam[Ic[-1]]])
        sol = np.linalg.solve(L, rhs)
        tlam[Ic[-2]], tlam[Ic[-1]] = sol[0], sol[1]

    ps = [spinor_to_p(lam[i], tlam[i]) for i in range(n)]
    assert np.allclose(sum(ps), 0, atol=1e-10)
    assert abs(s_I_4d(ps, I) - c_val) < 1e-10
    return lam, tlam, ps


def test_lemmaB_pairs():
    print("=== 1. Testing Lemma B across ALL channel pairs (I, J) for n = 5, 6 ===")
    rng = np.random.default_rng(42)
    for n in [5, 6]:
        ch = []
        for k in range(2, n - 1):
            for comb in itertools.combinations(range(n - 1), k):
                ch.append(frozenset(comb))
        tested = 0
        for I in ch:
            cases = [(1.7, 'nonzero')]
            if len(I) == 2:
                cases += [(0.0, 'angle'), (0.0, 'square')]
            elif len(I) == n - 2:
                # Complement is a pair! Test its angle/square branches too
                cases += [(0.0, 'comp_angle'), (0.0, 'comp_square')]
            else:
                cases += [(0.0, 'zero')]
            for c_val, branch in cases:
                if branch.startswith('comp_'):
                    I_use = frozenset(range(n)) - I
                    br_use = branch.replace('comp_', '')
                    lam, tlam, ps = make_on_channel_4d(n, I_use, 0.0, br_use, rng)
                else:
                    lam, tlam, ps = make_on_channel_4d(n, I, c_val, branch, rng)
                for J in ch:
                    if J == I:
                        continue
                    # Find a, b on same side of I separated by J, avoiding s_ab == 0
                    found_move = False
                    for side in (I, frozenset(range(n)) - I):
                        in_J = list(side & J)
                        out_J = list(side - J)
                        if in_J and out_J:
                            a, b = in_J[0], out_J[0]
                            if abs(s_I_4d(ps, [a, b])) > 1e-6:
                                _, _, ps2 = rotate_pair_4d(lam, tlam, a, b, 0.37)
                                assert abs(s_I_4d(ps2, I) - c_val) < 1e-9
                                diff_J = abs(s_I_4d(ps2, J) - s_I_4d(ps, J))
                                if diff_J > 1e-5:
                                    found_move = True
                                    break
                    assert found_move, f"Failed for n={n}, I={I}, branch={branch}, J={J}"
                    tested += 1
        print(f"n={n}: ALL {tested} (I, branch, J) pairs verified: s_J varies while s_I stays constant!")


def jacobian_codimension(n, eq_func, pt_lam, pt_tlam, eps=1e-7):
    """Compute codimension inside K_n^{4D} of eq_func(lam, tlam) = 0 via numerical Jacobian rank."""
    # Total vars: 4n complex numbers (lam, tlam). Momentum conservation = 4 eqs.
    x0 = np.concatenate([pt_lam.ravel(), pt_tlam.ravel()])

    def full_eqs(x):
        lam = x[:2 * n].reshape(n, 2)
        tlam = x[2 * n:].reshape(n, 2)
        P_tot = sum(np.outer(lam[i], tlam[i]) for i in range(n)).ravel()
        return np.concatenate([P_tot, np.atleast_1d(eq_func(lam, tlam))])

    f0 = full_eqs(x0)
    assert np.max(np.abs(f0)) < 1e-8, f"Point not on variety! max|f0|={np.max(np.abs(f0))}"
    J = np.zeros((len(f0), len(x0)), dtype=complex)
    for k in range(len(x0)):
        dx = np.zeros_like(x0)
        dx[k] = eps
        J[:, k] = (full_eqs(x0 + dx) - full_eqs(x0 - dx)) / (2 * eps)
    sv = np.linalg.svd(J, compute_uv=False)
    rank = int(np.sum(sv > 1e-5 * sv[0]))
    # Codimension inside K_n (which has codimension 4 in C^{4n}): rank - 4
    return rank - 4, sv


def test_codimensions():
    print("\n=== 2. Codimension checks in 4D spinor-helicity space (n = 4, 5, 6) ===")
    rng = np.random.default_rng(77)

    # A. Check { <01>=<02>=<12>=0 } at n = 4, 5, 6
    for n in [4, 5, 6]:
        lam = rng.normal(size=(n, 2)) + 1j * rng.normal(size=(n, 2))
        tlam = rng.normal(size=(n, 2)) + 1j * rng.normal(size=(n, 2))
        # Set lam_1 = c1*lam_0, lam_2 = c2*lam_0
        c1 = rng.normal() + 1j * rng.normal()
        c2 = rng.normal() + 1j * rng.normal()
        lam[1] = c1 * lam[0]
        lam[2] = c2 * lam[0]
        if n == 4:
            # Momentum cons: lam_0 (tlam_0 + c1 tlam_1 + c2 tlam_2) + lam_3 tlam_3 = 0
            # Branch (i): lam_3 = c3 * lam_0 and tlam_0 + c1 tlam_1 + c2 tlam_2 + c3 tlam_3 = 0 (all <ij>=0!)
            c3 = rng.normal() + 1j * rng.normal()
            lam[3] = c3 * lam[0]
            tlam[3] = -(tlam[0] + c1 * tlam[1] + c2 * tlam[2]) / c3
            codim, _ = jacobian_codimension(
                n, lambda l, t: np.array([angle(l[0], l[1]), angle(l[0], l[2]), angle(l[1], l[2])]), lam, tlam
            )
            print(f"n=4, branch (<ij>=0 all): codimension = {codim} (expected 1! Why Lemma B fails at n=4)")
            assert codim == 1
        else:
            P012 = sum(np.outer(lam[k], tlam[k]) for k in range(3))  # rank 1 = lam_0 * eta^T
            eta = tlam[0] + c1 * tlam[1] + c2 * tlam[2]
            if n == 5:
                # Two branches for solving lam_3 tlam_3 + lam_4 tlam_4 = -lam_0 eta^T:
                # Branch 1: lam_3, lam_4 || lam_0 (all <ij>=0)
                c3, c4 = rng.normal() + 1j * rng.normal(), rng.normal() + 1j * rng.normal()
                lam1, tlam1 = lam.copy(), tlam.copy()
                lam1[3], lam1[4] = c3 * lam1[0], c4 * lam1[0]
                tlam1[4] = -(eta + c3 * tlam1[3]) / c4
                codim1, _ = jacobian_codimension(
                    n, lambda l, t: np.array([angle(l[0], l[1]), angle(l[0], l[2]), angle(l[0], l[3]), angle(l[0], l[4])]),
                    lam1, tlam1
                )
                # Branch 2: tlam_3, tlam_4 || eta (so [34]=0)
                d3, d4 = rng.normal() + 1j * rng.normal(), rng.normal() + 1j * rng.normal()
                lam2, tlam2 = lam.copy(), tlam.copy()
                tlam2[3], tlam2[4] = d3 * eta, d4 * eta
                lam2[4] = -(lam2[0] + d3 * lam2[3]) / d4
                codim2, _ = jacobian_codimension(
                    n, lambda l, t: np.array([angle(l[0], l[1]), angle(l[0], l[2]), square(t[3], t[4])]),
                    lam2, tlam2
                )
                print(f"n=5, {{<01>=<02>=<12>=0}}: branch1 (all <ij>=0) codim={codim1}, branch2 ([34]=0) codim={codim2} (both >= 2!)")
                assert codim1 >= 2 and codim2 >= 2
            else:
                # n=6: generic solution for legs 3,4,5 summing to -P012
                rhs = -P012 - np.outer(lam[3], tlam[3])
                L = np.column_stack([lam[4], lam[5]])
                sol = np.linalg.solve(L, rhs)
                tlam[4], tlam[5] = sol[0], sol[1]
                codim, _ = jacobian_codimension(
                    n, lambda l, t: np.array([angle(l[0], l[1]), angle(l[0], l[2])]), lam, tlam
                )
                print(f"n=6, {{<01>=<02>=<12>=0}}: codim={codim} (expected 2)")
                assert codim == 2

    # B. Check {K parallel to p_a + p_b} at n = 6 (A={0,1}, B={2,3}, Q={4,5})
    # Set P_{01} = alpha * P_{45} (so P_{23} = -(1+alpha) * P_{45})
    n = 6
    lam = rng.normal(size=(n, 2)) + 1j * rng.normal(size=(n, 2))
    tlam = rng.normal(size=(n, 2)) + 1j * rng.normal(size=(n, 2))
    Q = np.outer(lam[4], tlam[4]) + np.outer(lam[5], tlam[5])
    alpha = 0.73 + 0.41j
    # Solve P_{01} = alpha * Q
    sol01 = np.linalg.solve(np.column_stack([lam[0], lam[1]]), alpha * Q)
    tlam[0], tlam[1] = sol01[0], sol01[1]
    sol23 = np.linalg.solve(np.column_stack([lam[2], lam[3]]), -(1.0 + alpha) * Q)
    tlam[2], tlam[3] = sol23[0], sol23[1]

    def eq_parallel(l, t):
        P01 = spinor_to_p(l[0], t[0]) + spinor_to_p(l[1], t[1])
        P45 = spinor_to_p(l[4], t[4]) + spinor_to_p(l[5], t[5])
        # All 6 2x2 minors of [P01; P45]
        minors = []
        for i in range(4):
            for j in range(i + 1, 4):
                minors.append(P01[i] * P45[j] - P01[j] * P45[i])
        return np.array(minors)

    codim_par, _ = jacobian_codimension(n, eq_parallel, lam, tlam)
    print(f"n=6, {{P_01 || P_45}} (Bullet 1 of Lemma B): codimension = {codim_par} (expected 3)")
    assert codim_par == 3


if __name__ == "__main__":
    test_lemmaB_pairs()
    test_codimensions()
    print("\nALL LEMMA B CHECKS PASSED!")
