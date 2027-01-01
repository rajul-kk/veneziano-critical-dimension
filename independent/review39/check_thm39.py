"""Independent verification script for Theorem 39 (Item 1)."""
import numpy as np
import sympy as sp


def test_step1_three_point_surjectivity():
    """Check that A_3((-P)^h, x, y) spans the (D-2)-dim transverse polarization space of P."""
    rng = np.random.default_rng(42)
    for D in [4, 5, 10]:
        # Build two linearly independent null complex vectors px, py with px.py = 0
        # Metric diag(-1, 1, ..., 1)
        eta = np.diag([-1.0] + [1.0] * (D - 1))
        def dot(u, v):
            return u @ eta @ v

        # Simple explicit independent null orthogonal pair in C^D:
        # px = (1, 1, 0, 0, ...), py = (0, 0, 1, i, 0, ...)
        px = np.zeros(D, dtype=complex); px[0] = 1.0; px[1] = 1.0
        py = np.zeros(D, dtype=complex); py[2] = 1.0; py[3] = 1.0j
        # Apply a random complex orthogonal transform? Not even needed, generic by SO(D,C)
        P = px + py
        assert abs(dot(px, px)) < 1e-12 and abs(dot(py, py)) < 1e-12 and abs(dot(P, P)) < 1e-12

        # Collect vectors V_mu(ex, ey) such that A_3(eP, ex, ey) = eP . V
        # A_3 = (eP.ex)(px.ey) + (ex.ey)(py.eP) + (ey.eP)((-P).ex)
        #     = eP . [ (px.ey) ex + (ex.ey) py - (py.ex) ey ]
        # where ex.px = 0, ey.py = 0.
        # Note V.P = (px.ey)(ex.py) + 0 - (py.ex)(ey.px) = 0 identically!
        def basis_perp(p):
            # Null space of p^T eta
            row = (eta @ p).reshape(1, -1)
            _, _, Vh = np.linalg.svd(row)
            return Vh[1:].conj()  # (D-1) x D, since row @ v = 0 iff v is a row of Vh.conj()

        Bx = basis_perp(px)
        By = basis_perp(py)
        vecs = []
        for ex in Bx:
            for ey in By:
                V = dot(px, ey) * ex + dot(ex, ey) * py - dot(py, ex) * ey
                assert abs(dot(P, V)) < 1e-12
                vecs.append(V)
        M = np.array(vecs)
        # Modulo P (gauge equivalence eP -> eP + c P, wait: V is orthogonal to P, so
        # physical polarizations are {V : V.P = 0} / span(P), dimension D-2.
        # Add P as a row and check rank(M_with_P) - 1 == D - 2.
        M_mod = np.vstack([M, P])
        rk_full = np.linalg.matrix_rank(M, tol=1e-10)
        rk_with_P = np.linalg.matrix_rank(M_mod, tol=1e-10)
        # Wait: V spans a subspace of P^perp; image in P^perp / span(P) has dim = rk_with_P - 1
        dim_quot = rk_with_P - 1
        print(f"Step 1 (D={D}): dim(image in P^perp / P) = {dim_quot}, expected D-2 = {D-2}")
        assert dim_quot == D - 2


def random_null_kinematics(n, D, rng):
    """Generate generic complex massless momenta p_1..p_n in C^D summing to 0."""
    eta = np.diag([-1.0] + [1.0] * (D - 1))
    def dot(u, v): return u @ eta @ v

    # Pick n-2 generic complex null vectors
    ps = []
    for _ in range(n - 2):
        v = rng.normal(size=D - 1) + 1j * rng.normal(size=D - 1)
        E = np.sqrt(np.sum(v * v))
        p = np.concatenate([[E], v])
        ps.append(p)
    Q = -sum(ps)
    # Split Q = p_{n-1} + p_n with both null: p_{n-1}^2 = 0, 2 Q.p_{n-1} = Q^2
    Q2 = dot(Q, Q)
    # Pick random spatial-ish vector w, solve (a Q + w)^2 = 0? Easier: find null r with Q.r != 0
    w = rng.normal(size=D - 1) + 1j * rng.normal(size=D - 1)
    r = np.concatenate([[np.sqrt(np.sum(w * w))], w])
    scale = Q2 / (2.0 * dot(Q, r))
    p_nm1 = scale * r
    p_n = Q - p_nm1
    ps.extend([p_nm1, p_n])
    ps = np.array(ps)
    assert np.max(np.abs(np.sum(ps, axis=0))) < 1e-10
    for p in ps:
        assert abs(dot(p, p)) < 1e-10
    return ps, eta


def test_step2_two_channel_locus():
    """Verify Step 2 kinematics on H_B cap H_{B'} for n=5,6,7 in D=4,5,10."""
    rng = np.random.default_rng(123)
    for D in [4, 5, 10]:
        for n in [5, 6, 7]:
            # n-point configuration: (p1, pC (n-4 legs), pi, pj, PB)
            ps, eta = random_null_kinematics(n, D, rng)
            def dot(u, v): return u @ eta @ v
            p1 = ps[0]
            pC = ps[1:n - 3]
            pi = ps[n - 3]
            pj = ps[n - 2]
            PB = ps[n - 1]
            W = p1 + pi + pj
            W2 = dot(W, W)

            # Find two different choices of (pk, px, py) with:
            # pk + px + py = PB, pk^2=px^2=py^2=0, (W + pk)^2 = 0
            # Verify sigma_k = 2 p1.pk and s_jk = 2 pj.pk can be varied independently
            target_pairs = [(1.3 + 0.2j, -0.7 + 0.5j), (-2.1 + 0.9j, 3.4 - 0.4j)]
            achieved = []
            for sk_target, sjk_target in target_pairs:
                # Linear constraints on pk:
                # 2 p1.pk = sk_target
                # 2 pj.pk = sjk_target
                # 2 W.pk  = -W2
                A = np.vstack([2 * (eta @ p1), 2 * (eta @ pj), 2 * (eta @ W)])
                rhs = np.array([sk_target, sjk_target, -W2], dtype=complex)
                # Particular solution + null space of A (dim D - 3 >= 1)
                pk0, _, _, _ = np.linalg.lstsq(A, rhs, rcond=None)
                _, _, Vh = np.linalg.svd(A)
                ker = Vh[3:].conj()  # (D-3) x D
                # Take a random direction u in ker, solve (pk0 + t u)^2 = 0
                c = rng.normal(size=len(ker)) + 1j * rng.normal(size=len(ker))
                u = c @ ker
                qa = dot(u, u)
                qb = 2 * dot(pk0, u)
                qc = dot(pk0, pk0)
                t = (-qb + np.sqrt(qb * qb - 4 * qa * qc)) / (2 * qa)
                pk = pk0 + t * u
                assert abs(dot(pk, pk)) < 1e-10
                assert abs(dot(W + pk, W + pk)) < 1e-10

                # Split Q = PB - pk = px + py
                Q = PB - pk
                Q2 = dot(Q, Q)
                assert abs(Q2) > 1e-6
                w = rng.normal(size=D - 1) + 1j * rng.normal(size=D - 1)
                r = np.concatenate([[np.sqrt(np.sum(w * w))], w])
                px = (Q2 / (2 * dot(Q, r))) * r
                py = Q - px
                assert abs(dot(px, px)) < 1e-10 and abs(dot(py, py)) < 1e-10

                # Check all 2-particle s_ab of (p1, pC, pi, pj, pk, px, py) are nonzero
                all_p = np.vstack([p1[None, :], pC, pi[None, :], pj[None, :], pk[None, :], px[None, :], py[None, :]])
                assert np.max(np.abs(np.sum(all_p, axis=0))) < 1e-10
                G = 2 * (all_p @ eta @ all_p.T)
                off_diag = [abs(G[a, b]) for a in range(n + 2) for b in range(a + 1, n + 2)]
                assert min(off_diag) > 1e-5
                achieved.append((2 * dot(p1, pk), 2 * dot(pj, pk)))

            assert abs(achieved[0][0] - target_pairs[0][0]) < 1e-10
            assert abs(achieved[1][1] - target_pairs[1][1]) < 1e-10
    print("Step 2: two-channel locus H_B cap H_{B'} non-empty with free (sigma_k, s_jk) for n=5,6,7 and D=4,5,10.")


def test_step3_independence_n6():
    """Check independence of the 9 variables at n=6 in D>=5 and dependence in D=4."""
    # Symbolic check of the linear system for the 5 diagonals
    s2, s3, s4, s5, s6 = sp.symbols('s2 s3 s4 s5 s6')
    a23, a34, a45, a56, a62 = sp.symbols('a23 a34 a45 a56 a62')
    d24, d35, d46, d52, d63 = sp.symbols('d24 d35 d46 d52 d63')
    eqs = [
        d24 + d52 + s2 + a62 + a23,
        d35 + d63 + s3 + a23 + a34,
        d46 + d24 + s4 + a34 + a45,
        d52 + d35 + s5 + a45 + a56,
        d63 + d46 + s6 + a56 + a62,
    ]
    sol = sp.solve(eqs, [d24, d35, d46, d52, d63])
    assert len(sol) == 5
    print("Step 3 (abstract s_ij): 5 diagonals uniquely solved in terms of the 9 variables.")

    # Check Jacobian rank of the 9 variables wrt momentum coordinates in D=4 vs D=5 vs D=10
    rng = np.random.default_rng(7)
    for D in [4, 5, 10]:
        ps, eta = random_null_kinematics(6, D, rng)
        # Compute numerical Jacobian of the 9 invariants wrt perturbations of p_1..p_6
        # preserving p_a^2 = 0 and sum p_a = 0
        # Tangent space constraints: 2 p_a . dp_a = 0 (6 eqs), sum dp_a = 0 (D eqs)
        C = np.zeros((6 + D, 6 * D), dtype=complex)
        for a in range(6):
            C[a, a * D:(a + 1) * D] = 2 * (eta @ ps[a])
            C[6:, a * D:(a + 1) * D] = np.eye(D)
        _, _, Vh = np.linalg.svd(C)
        rkC = np.linalg.matrix_rank(C, tol=1e-10)
        tang = Vh[rkC:].conj()  # basis of kinematic tangent space

        def grad_s(a, b):
            g = np.zeros(6 * D, dtype=complex)
            g[a * D:(a + 1) * D] = 2 * (eta @ ps[b])
            g[b * D:(b + 1) * D] = 2 * (eta @ ps[a])
            return g

        # The 9 variables: s12, s13, s14, s15, s23, s34, s45, s56, s62 (0-indexed: 0..5)
        pairs = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (2, 3), (3, 4), (4, 5), (5, 1)]
        J = np.array([grad_s(a, b) @ tang.T for a, b in pairs])
        rkJ = np.linalg.matrix_rank(J, tol=1e-10)
        print(f"Step 3 (n=6, D={D}): rank of the 9 variables = {rkJ} (expected {8 if D == 4 else 9})")
        assert rkJ == (8 if D == 4 else 9)


def test_step6_complex_kappa():
    """Verify complex kappa^2 not in R solves ALL relations, closure, and functional eq."""
    for kappa in [0.7 + 0.0j, 0.0 + 0.8j, 1.1 + 0.6j]:
        def phi(x):
            return np.sin(kappa * x) / kappa
        def psi(x):
            return -phi(-x)
        # Functional eq at random complex x, y, z
        x, y, z = 0.4 + 0.1j, -0.3 + 0.2j, 0.7 - 0.5j
        lhs = psi(x + y) * psi(y + z)
        rhs = phi(x) * phi(z) + phi(y) * phi(x + y + z)
        assert abs(lhs - rhs) < 1e-13

        # Closure of T around n-cycle for n = 4..8
        rng = np.random.default_rng(99)
        for n in range(4, 9):
            sig = rng.normal(size=n - 1)
            sig[-1] = -np.sum(sig[:-1])
            prod = np.eye(2, dtype=complex)
            for k in range(n - 1):
                si, sj = sig[k], sig[(k + 1) % (n - 1)]
                u = phi(sj) / phi(si)
                v = -phi(-si - sj) / phi(si)
                T = np.array([[0.0, -u], [1.0, v]], dtype=complex)
                prod = prod @ T
            err = np.max(np.abs(prod - np.eye(2)))
            assert err < 1e-11, f"Failed for kappa={kappa}, n={n}, err={err}"
        # Check r_k = (exp(i k S), exp(-i k S)) solves the recursion and reflection swaps components
        sig = np.array([0.3, -0.7, 0.5, 0.2, -0.3])
        S = np.cumsum(np.concatenate([[0.0], sig[:-1]]))
        r = np.vstack([np.exp(1j * kappa * S), np.exp(-1j * kappa * S)])  # 2 x 5
        for k in range(5):
            r0 = r[:, k]
            r1 = r[:, (k + 1) % 5]
            r2 = r[:, (k + 2) % 5]
            si, sj = sig[k], sig[(k + 1) % 5]
            u = phi(sj) / phi(si)
            v = -phi(-si - sj) / phi(si)
            assert np.max(np.abs(r2 - (-u * r0 + v * r1))) < 1e-12
    print("Step 6/7: complex kappa = 1.1 + 0.6j (kappa^2 not real) passes ALL Theorem 39 equations.")


if __name__ == "__main__":
    test_step1_three_point_surjectivity()
    test_step2_two_channel_locus()
    test_step3_independence_n6()
    test_step6_complex_kappa()
