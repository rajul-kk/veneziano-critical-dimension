"""Independent verification of L1 (det F, poles of F) and Steps 1-2 (monodromy, BCJ basis independence)."""
import itertools
import math
import numpy as np
from scipy.special import gamma as sp_gamma
import sympy as sp


def random_mandelstams(n, seed=0, positive_all=False):
    """Generate exact-momentum-conserving Mandelstam matrix s_ij (symmetric, zero diag, zero row sums)."""
    rng = np.random.default_rng(seed)
    # Build generic complex/real null momenta in D=max(n, 6) dimensions via symmetric matrix with zero row sums
    # For generic kinematics without Gram constraints, any symmetric matrix with s_ii=0 and sum_j s_ij=0 suffices.
    M = rng.uniform(0.3, 1.7, size=(n, n)) if not positive_all else rng.uniform(0.5, 1.5, size=(n, n))
    S = np.zeros((n, n), dtype=float)
    # Free parameters: upper triangle excluding last row/col and (n-3, n-2)
    # Use standard independent pairs: all (i,j) with 0<=i<j<=n-2 except (n-3, n-2) -> n(n-3)/2 params
    # Easier: generate random traceless symmetric in (n-1)-dim null space of all-ones vector, then zero diagonal?
    # Better: generate random vectors in R^{p,q} or directly solve linear system for sum_j s_ij = 0.
    # For n-point generic Mandelstams: take (n-2)x(n-2) symmetric zero-diag for {0..n-3},
    # plus s_{i, n-2} for i=0..n-4, solve remaining n entries uniquely.
    for i in range(n - 2):
        for j in range(i + 1, n - 2):
            S[i, j] = S[j, i] = rng.uniform(-1.3, 1.7)
    for i in range(n - 3):
        S[i, n - 2] = S[n - 2, i] = rng.uniform(-1.3, 1.7)
    # Solve for s_{n-3, n-2} and s_{i, n-1} (i=0..n-2):
    # Row sum i (i=0..n-3): s_{i, n-1} = -sum_{j<=n-2} s_{ij}
    # Row sum n-2: s_{n-2, n-1} = -sum_{j<=n-3} s_{n-2, j}
    # Row sum n-1: sum_{i=0..n-2} s_{i, n-1} = 0 => sum_{i,j <= n-2} s_{ij} = 0
    # So 2*s_{n-3, n-2} = -sum of all other entries in top-left (n-1)x(n-1) block.
    tot = np.sum(S[:n - 1, :n - 1])
    S[n - 3, n - 2] = S[n - 2, n - 3] = -tot / 2.0
    for i in range(n - 1):
        S[i, n - 1] = S[n - 1, i] = -np.sum(S[i, :n - 1])
    assert np.allclose(np.sum(S, axis=1), 0.0, atol=1e-12)
    assert np.allclose(S, S.T, atol=1e-12)
    return S


def s_channel(S, I):
    """Compute s_I = sum_{i<j in I} s_ij."""
    I = list(I)
    val = 0.0
    for a in range(len(I)):
        for b in range(a + 1, len(I)):
            val += S[I[a], I[b]]
    return val


def canonical_channel(I, n):
    """Represent unordered partition {I, I^c} canonically by the side not containing n-1."""
    I = frozenset(I)
    if (n - 1) in I:
        I = frozenset(range(n)) - I
    return I


def all_channels(n):
    """Return all channels {I, I^c} with 2 <= |I| <= n-2 (canonically not containing n-1)."""
    ch = []
    for k in range(2, n - 1):
        for comb in itertools.combinations(range(n - 1), k):
            ch.append(frozenset(comb))
    return ch


def planar_channels_of_ordering(order):
    """Return set of canonical planar channels of a cyclic ordering."""
    n = len(order)
    ch = set()
    doubled = list(order) + list(order)
    for start in range(n):
        for length in range(2, n - 1):
            I = frozenset(doubled[start:start + length])
            ch.add(canonical_channel(I, n))
    return ch


def biadjoint_m0(alpha, beta, S):
    """Compute bi-adjoint scalar amplitude m_0(alpha|beta) via planar cubic trees (recursively)."""
    # Canonicalize cyclic orderings to start with element 0
    n = len(alpha)
    i0 = alpha.index(0)
    alpha = tuple(alpha[i0:] + alpha[:i0])
    j0 = beta.index(0)
    beta = tuple(beta[j0:] + beta[:j0])
    # Collect all cubic planar trees compatible with alpha; check compatibility with beta and relative sign
    # Use the Cachazo-He-Yuan / Mafra-Schlotterer Berends-Giele recursion for m_0(alpha|beta)!
    # Faster and exact: double-ordered phi^3 Berends-Giele currents phi(P|Q).
    a_tail = alpha[1:]  # length n-1
    b_tail = beta[1:]
    memo = {}

    def phi(P, Q):
        if len(P) == 1:
            return 1.0 if P == Q else 0.0
        key = (P, Q)
        if key in memo:
            return memo[key]
        if set(P) != set(Q):
            memo[key] = 0.0
            return 0.0
        total = 0.0
        m = len(P)
        for k in range(1, m):
            P1, P2 = P[:k], P[k:]
            # Q splits as (Q1, Q2) matching (P1, P2) with +1, or matching (P2, P1) with -1
            if set(Q[:k]) == set(P1):
                total += phi(P1, Q[:k]) * phi(P2, Q[k:])
            if set(Q[:m - k]) == set(P2):
                total -= phi(P1, Q[m - k:]) * phi(P2, Q[:m - k])
        val = total / s_channel(S, P) if len(P) < n - 1 else total
        memo[key] = val
        return val

    # Note: overall sign (-1)^(n-3) or +1 depends on convention; wait: check n=4!
    # For n=4, alpha=(0,1,2,3), a_tail=(1,2,3):
    # k=1: P1=(1), P2=(2,3) -> phi(1|1)*phi(23|23) = 1/s_23
    # k=2: P1=(1,2), P2=(3) -> phi(12|12)*phi(3|3) = 1/s_12
    # Total = 1/s_12 + 1/s_23 > 0!
    return phi(a_tail, b_tail)


def l1_channels_and_exponents(n, a=0, b=None, c=None):
    """Return (num_dict, den_dict) mapping canonical channel -> m_I for basis (a, rho, b, c)."""
    if b is None:
        b = n - 2
    if c is None:
        c = n - 1
    rho_set = [x for x in range(n) if x not in (a, b, c)]
    # Denominator: I = {c} U S, S non-empty subset of rho_set
    den = {}
    for k in range(1, len(rho_set) + 1):
        for S_sub in itertools.combinations(rho_set, k):
            I = frozenset((c,) + S_sub)
            can = canonical_channel(I, n)
            m_I = math.factorial(len(I) - 2) * math.factorial(n - len(I) - 2)
            den[can] = m_I
    # Numerator: planar in some ordering (a, rho, b, c)
    num_set = set()
    for perm in itertools.permutations(rho_set):
        order = (a,) + perm + (b, c)
        num_set |= planar_channels_of_ordering(order)
    num = {}
    for can in num_set:
        m_I = math.factorial(len(can) - 2) * math.factorial(n - len(can) - 2)
        num[can] = m_I
    # Verify exact partition of all channels
    all_ch = set(all_channels(n))
    assert set(num.keys()) & set(den.keys()) == set(), "Overlap between num and den!"
    assert set(num.keys()) | set(den.keys()) == all_ch, "Num U Den != all channels!"
    return num, den


def det_F_L1(S, a=0, b=None, c=None):
    """Evaluate L1 determinant formula for basis (a, rho, b, c)."""
    n = S.shape[0]
    num, den = l1_channels_and_exponents(n, a, b, c)
    val = 1.0
    for can, m_I in num.items():
        val *= sp_gamma(1.0 + s_channel(S, can)) ** m_I
    for can, m_I in den.items():
        val /= sp_gamma(1.0 - s_channel(S, can)) ** m_I
    return val


def test_combinatorial_identities():
    print("=== 1. Combinatorial identities of L1 for n = 4..8 ===")
    for n in range(4, 9):
        num, den = l1_channels_and_exponents(n)
        sum_num = sum(num.values())
        sum_den = sum(den.values())
        expected = (n - 3) * math.factorial(n - 3)
        S = random_mandelstams(n, seed=100 + n)
        gamma_coeff = sum(m * s_channel(S, I) for I, m in num.items()) + sum(m * s_channel(S, I) for I, m in den.items())
        print(f"n={n}: sum_num={sum_num}, sum_den={sum_den}, diff={sum_num - sum_den} (expected {expected}), "
              f"gamma_coeff={gamma_coeff:.2e}")
        assert sum_num - sum_den == expected
        assert abs(gamma_coeff) < 1e-11


def test_det_m0():
    print("\n=== 2. Check det(m_0) vs L1 prediction for n = 4, 5, 6, 7 ===")
    for n in range(4, 8):
        S = random_mandelstams(n, seed=200 + n)
        rho_legs = list(range(1, n - 2))
        perms = list(itertools.permutations(rho_legs))
        orders = [(0,) + p + (n - 2, n - 1) for p in perms]
        dim = len(orders)
        M0 = np.zeros((dim, dim), dtype=float)
        for i, a in enumerate(orders):
            for j, b in enumerate(orders):
                M0[i, j] = biadjoint_m0(a, b, S)
        det_num = np.linalg.det(M0)
        num, den = l1_channels_and_exponents(n)
        pred = 1.0
        for can, m_I in den.items():
            pred *= s_channel(S, can) ** m_I
        for can, m_I in num.items():
            pred /= s_channel(S, can) ** m_I
        ratio = det_num / pred
        print(f"n={n} (dim {dim}): det(m0)={det_num:.10e}, pred={pred:.10e}, ratio={ratio:.12f}")
        assert abs(abs(ratio) - 1.0) < 1e-9


def compute_F_numeric(S, n_quad=24):
    """Compute F_{pi, sigma} numerically for n = 4, 5, 6 in basis (0, rho, n-2, n-1) with positive planar s_I."""
    n = S.shape[0]
    rho_legs = list(range(1, n - 2))
    perms = list(itertools.permutations(rho_legs))
    dim = len(perms)
    # Gauss-Legendre on [0, 1] with smooth endpoint-clustering map u(t) = sin^2(pi*t/2)
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_quad)
    t_pts = 0.5 * (gl_x + 1.0)
    t_wts = 0.5 * gl_w
    u_pts = np.sin(0.5 * np.pi * t_pts) ** 2
    u_wts = t_wts * (0.5 * np.pi * np.sin(np.pi * t_pts))

    F = np.zeros((dim, dim), dtype=float)
    if n == 4:
        # 1D integral: F = s_01 * int_0^1 z^(s_01 - 1) (1-z)^s_12 dz
        # Use substitution z = t^2 or direct beta? Direct numerical quadrature with smooth transform z = 3t^2 - 2t^3?
        # Even better: map u in [0,1] via z = u^p to handle small exponent, here choose S with all planar s_I > 1.5!
        s01, s12 = S[0, 1], S[1, 2]
        F[0, 0] = np.sum(u_wts * s01 * (u_pts ** (s01 - 1.0)) * ((1.0 - u_pts) ** s12))
        return F

    if n == 5:
        # 2D integral on 0 < z_{pi0} < z_{pi1} < 1: set z_{pi1} = v, z_{pi0} = u*v, jac = v
        U, V = np.meshgrid(u_pts, u_pts, indexing='ij')
        W = np.outer(u_wts, u_wts)
        for i_pi, pi in enumerate(perms):
            z = {0: 0.0, 3: 1.0}
            z[pi[1]] = V
            z[pi[0]] = U * V
            # Koba-Nielsen factor over 0 <= a < b <= 3
            KN = np.ones_like(U)
            for a in range(4):
                for b in range(a + 1, 4):
                    KN *= np.abs(z[b] - z[a]) ** S[a, b]
            jac = V
            for j_sig, sig in enumerate(perms):
                # omega_sig = (s_{0, sig0}/z_{sig0}) * (s_{0, sig1}/z_{sig1} + s_{sig0, sig1}/(z_{sig1}-z_{sig0}))
                w0 = S[0, sig[0]] / z[sig[0]]
                w1 = S[0, sig[1]] / z[sig[1]] + S[sig[0], sig[1]] / (z[sig[1]] - z[sig[0]])
                F[i_pi, j_sig] = np.sum(W * KN * jac * w0 * w1)
        return F

    if n == 6:
        # 3D integral on 0 < z_{pi0} < z_{pi1} < z_{pi2} < 1:
        # z_{pi2} = w, z_{pi1} = v*w, z_{pi0} = u*v*w, jac = v * w^2
        U, V, Wg = np.meshgrid(u_pts, u_pts, u_pts, indexing='ij')
        Wt = u_wts[:, None, None] * u_wts[None, :, None] * u_wts[None, None, :]
        for i_pi, pi in enumerate(perms):
            z = {0: 0.0, 4: 1.0}
            z[pi[2]] = Wg
            z[pi[1]] = V * Wg
            z[pi[0]] = U * V * Wg
            KN = np.ones_like(U)
            for a in range(5):
                for b in range(a + 1, 5):
                    KN *= np.abs(z[b] - z[a]) ** S[a, b]
            jac = V * (Wg ** 2)
            for j_sig, sig in enumerate(perms):
                w0 = S[0, sig[0]] / z[sig[0]]
                w1 = S[0, sig[1]] / z[sig[1]] + S[sig[0], sig[1]] / (z[sig[1]] - z[sig[0]])
                w2 = (S[0, sig[2]] / z[sig[2]]
                      + S[sig[0], sig[2]] / (z[sig[2]] - z[sig[0]])
                      + S[sig[1], sig[2]] / (z[sig[2]] - z[sig[1]]))
                F[i_pi, j_sig] = np.sum(Wt * KN * jac * w0 * w1 * w2)
        return F
    raise NotImplementedError


def make_convergent_S(n, seed=0):
    """Generate S where ALL planar channels of basis (0, rho, n-2, n-1) are > 1.5 so F integrals converge cleanly."""
    rng = np.random.default_rng(seed)
    # Set all pairs among {0..n-2} EXCEPT (0, n-2) to be positive ~ [1.8, 3.0]!
    # Then EVERY channel I subset {0..n-2} not containing both 0 and n-2 has s_I > 1.8!
    # Wait: what about s_{0,1..n-3} = s_{n-2, n-1} and s_{1..n-2} = s_{n-1, 0}?
    # Those are sums of positive s_{ij} among {0..n-3} and {1..n-2}, ALSO > 1.8!!
    S = np.zeros((n, n), dtype=float)
    for i in range(n - 1):
        for j in range(i + 1, n - 1):
            if (i, j) == (0, n - 2):
                continue
            S[i, j] = S[j, i] = rng.uniform(1.8, 2.8)
    # Row sum condition forces s_{0, n-2} = -sum of all other pairs in {0..n-2}
    # Wait: check! sum_{i,j <= n-2} s_{ij} = 0 => 2*s_{0, n-2} = -sum_{other pairs in 0..n-2} 2*s_{ij}
    # Wait: (0, n-2) is NOT planar in ANY (0, rho, n-2, n-1)!! It's in Den!
    # And what about s_{i, n-1} for i=0..n-2? s_{i, n-1} = -sum_{j<=n-2} s_{ij}.
    # For i=0: s_{0, n-1} = -sum_{j=1..n-3} s_{0j} - s_{0, n-2} = +sum_{1<=a<b<=n-2} s_{ab} > 0!!
    # For i=n-2: s_{n-2, n-1} = +sum_{0<=a<b<=n-3} s_{ab} > 0!!
    tot = np.sum(S[:n - 1, :n - 1])
    S[0, n - 2] = S[n - 2, 0] = -tot / 2.0
    for i in range(n - 1):
        S[i, n - 1] = S[n - 1, i] = -np.sum(S[i, :n - 1])
    assert np.allclose(np.sum(S, axis=1), 0.0, atol=1e-12)
    num, _ = l1_channels_and_exponents(n)
    min_planar = min(s_channel(S, I) for I in num)
    assert min_planar > 1.5, f"min planar = {min_planar}"
    return S


def test_det_F_direct():
    print("\n=== 3. Direct numerical integration of F and comparison with L1 det F (n = 4, 5, 6) ===")
    for n, nq in [(4, 40), (5, 36), (6, 22)]:
        for seed in [1, 2]:
            S = make_convergent_S(n, seed=300 * n + seed)
            F = compute_F_numeric(S, n_quad=nq)
            det_num = np.linalg.det(F)
            det_pred = det_F_L1(S)
            rel_err = abs(det_num - det_pred) / abs(det_pred)
            print(f"n={n}, seed={seed}: det(F)_num={det_num:.10e}, det(F)_L1={det_pred:.10e}, rel_err={rel_err:.3e}")
            assert rel_err < 1e-6, f"Mismatch for n={n}: rel_err={rel_err}"


def test_monodromy_dimension():
    print("\n=== 4. Monodromy solution space dimension across ALL (n-1)! cyclic orderings ===")
    for n in [4, 5, 6]:
        S = random_mandelstams(n, seed=400 + n)
        # Cyclic orderings fixing 0 at index 0
        orders = [(0,) + p for p in itertools.permutations(range(1, n))]
        idx = {o: i for i, o in enumerate(orders)}

        def canon(seq):
            k = seq.index(0)
            return tuple(seq[k:] + seq[:k])

        rows = []
        # For each ordering and each leg to move (both +i*pi and -i*pi)
        # Move leg `a` in cyclic ordering (a, b_1, b_2, ..., b_{n-1}):
        # sum_{k=0}^{n-2} exp(+- i*pi * sum_{m=1}^k s_{a, b_m}) A(b_1..b_k, a, b_{k+1}..b_{n-1}) = 0
        # Wait: let's check k=0..n-2: at k=0: A(a, b_1..b_{n-1}); at k=n-2: A(b_1..b_{n-2}, a, b_{n-1})!
        # That's n-1 terms! (Moving `a` across b_1..b_{n-2} keeping b_{n-1} fixed as the anchor at infinity!)
        for o in orders:
            for pos in range(n):
                seq = list(o[pos:] + o[:pos])
                a = seq[0]
                rest = seq[1:]  # length n-1
                for sign in (+1.0, -1.0):
                    row = np.zeros(len(orders), dtype=complex)
                    phase_sum = 0.0
                    for k in range(n - 1):
                        new_ord = canon(rest[:k] + [a] + rest[k:])
                        row[idx[new_ord]] += np.exp(1j * sign * np.pi * phase_sum)
                        if k < n - 2:
                            phase_sum += S[a, rest[k]]
                    rows.append(row)
        M = np.array(rows)
        sv = np.linalg.svd(M, compute_uv=False)
        tol = 1e-10 * sv[0]
        null_dim = int(np.sum(sv < tol))
        expected = math.factorial(n - 3)
        # Also check reflection symmetry on the null space!
        _, _, Vt = np.linalg.svd(M)
        null_basis = Vt[-null_dim:, :]  # shape (null_dim, (n-1)!)
        max_refl_err = 0.0
        for o in orders:
            rev = canon(list(reversed(o)))
            # Check v[rev] == (-1)^n * v[o]
            err = np.max(np.abs(null_basis[:, idx[rev]] - ((-1) ** n) * null_basis[:, idx[o]]))
            max_refl_err = max(max_refl_err, err)
        print(f"n={n}: total cyclic orderings={len(orders)}, monodromy null_dim={null_dim} (expected (n-3)!={expected}), "
              f"smallest nonzero sv={sv[-null_dim-1]:.3e}, largest zero sv={sv[-null_dim]:.3e}, "
              f"reflection (-1)^n err={max_refl_err:.2e}")
        assert null_dim == expected
        assert max_refl_err < 1e-10


def test_bcj_denominators_symbolic():
    print("\n=== 5. Exact rational check: BCJ basis-change matrix K has poles ONLY at s_J = 0 (n = 5) ===")
    # For n = 5, use 5 independent variables s01, s12, s23, s34, s40 (the 5 cyclic adjacent invariants)
    s01, s12, s23, s34, s40 = sp.symbols('s01 s12 s23 s34 s40')
    # All 10 s_ij in terms of the 5 cyclic ones:
    # s02 = s34 - s01 - s12, s13 = s40 - s12 - s23, s24 = s01 - s23 - s34, s03 = s12 - s34 - s40, s14 = s23 - s40 - s01
    S_sym = [[sp.Integer(0)] * 5 for _ in range(5)]
    vals = {
        (0, 1): s01, (1, 2): s12, (2, 3): s23, (3, 4): s34, (0, 4): s40,
        (0, 2): s34 - s01 - s12,
        (1, 3): s40 - s12 - s23,
        (2, 4): s01 - s23 - s34,
        (0, 3): s12 - s34 - s40,
        (1, 4): s23 - s40 - s01,
    }
    for (i, j), v in vals.items():
        S_sym[i][j] = S_sym[j][i] = v
    for i in range(5):
        assert sp.simplify(sum(S_sym[i])) == 0

    def s_ch_sym(I):
        I = list(I)
        return sum(S_sym[I[a]][I[b]] for a in range(len(I)) for b in range(a + 1, len(I)))

    def m0_sym(alpha, beta):
        i0 = alpha.index(0)
        alpha = tuple(alpha[i0:] + alpha[:i0])
        j0 = beta.index(0)
        beta = tuple(beta[j0:] + beta[:j0])
        memo = {}
        def phi(P, Q):
            if len(P) == 1:
                return sp.Integer(1) if P == Q else sp.Integer(0)
            if (P, Q) in memo:
                return memo[(P, Q)]
            if set(P) != set(Q):
                return sp.Integer(0)
            tot = sp.Integer(0)
            m = len(P)
            for k in range(1, m):
                P1, P2 = P[:k], P[k:]
                if set(Q[:k]) == set(P1):
                    tot += phi(P1, Q[:k]) * phi(P2, Q[k:])
                if set(Q[:m - k]) == set(P2):
                    tot -= phi(P1, Q[m - k:]) * phi(P2, Q[:m - k])
            val = tot / s_ch_sym(P) if len(P) < 4 else tot
            memo[(P, Q)] = val
            return val
        return sp.together(phi(alpha[1:], beta[1:]))

    B1 = [(0, 1, 2, 3, 4), (0, 2, 1, 3, 4)]
    B2 = [(0, 1, 3, 2, 4), (0, 3, 1, 2, 4)]  # different (a, b, c) = (0, 2, 4)
    B3 = [(1, 0, 2, 4, 3), (1, 2, 0, 4, 3)]  # (a, b, c) = (1, 4, 3)
    M11 = sp.Matrix([[m0_sym(a, b) for b in B1] for a in B1])
    det11 = sp.factor(M11[0, 0] * M11[1, 1] - M11[0, 1] * M11[1, 0])
    print(f"det(m0_B1) = {det11}")
    adj11 = sp.Matrix([[M11[1, 1], -M11[0, 1]], [-M11[1, 0], M11[0, 0]]])
    # Check K_{B2, B1} = M_{B2, B1} * adj11 / det11 and K_{B3, B1}
    for name, B_other in [("B2=(0,rho,2,4)", B2), ("B3=(1,rho,4,3)", B3)]:
        M21 = sp.Matrix([[m0_sym(a, b) for b in B1] for a in B_other])
        K_num = M21 * adj11
        denoms = set()
        for entry in K_num:
            num_e, den_e = sp.fraction(sp.factor(entry / det11))
            denoms.add(sp.factor(den_e))
        print(f"K_{{{name}, B1}} entry denominators: {denoms}")
        # Verify every factor of every denominator is one of the 10 s_ij!
        all_s = {sp.expand(v) for v in vals.values()} | {sp.expand(-v) for v in vals.values()}
        for d in denoms:
            facs = sp.factor_list(d)[1]
            for f, _ in facs:
                assert sp.expand(f) in all_s, f"Unexpected denominator factor {f}!"
    print("All BCJ basis-change denominators at n=5 are purely products of s_ij!")


def test_step2_residue_space():
    print("\n=== 6. Independent Step 2 check: monodromy-allowed planar residue vectors at s_I = x ===")
    # On a pole s_I = x, if A has a simple pole only in orderings where I is planar,
    # the residue vector R (supported ONLY on orderings where I is planar!) must obey the monodromy relations at s_I = x!
    for n in [4, 5, 6]:
        for x in [-2.0, -1.0, -0.4, 0.4, 1.0, 2.0]:
            S = random_mandelstams(n, seed=500 + n)
            # Pick channel I = {0, 1} (and for n=6 also test 3-particle I = {0, 1, 2}!)
            channels_to_test = [(0, 1)] + ([(0, 1, 2)] if n == 6 else [])
            for I in channels_to_test:
                # Shift S so that s_I = x while preserving momentum conservation!
                # Add delta to s_{01}, subtract delta/2 from ... easier: pick two legs i,j in I and k,l in I^c,
                # shift s_ij += d, s_kl += d, s_ik -= d, s_jl -= d (preserves all row sums and changes s_I by +d!).
                S2 = S.copy()
                d = x - s_channel(S2, I)
                I_list = list(I)
                Ic_list = [u for u in range(n) if u not in I]
                i0, j0 = I_list[0], I_list[1]
                k0, l0 = Ic_list[0], Ic_list[1]
                for (u, v, sg) in [(i0, j0, +1), (k0, l0, +1), (i0, k0, -1), (j0, l0, -1)]:
                    S2[u, v] += sg * d
                    S2[v, u] += sg * d
                assert abs(s_channel(S2, I) - x) < 1e-12
                assert np.allclose(np.sum(S2, axis=1), 0.0, atol=1e-12)

                orders = [(0,) + p for p in itertools.permutations(range(1, n))]
                idx = {o: i for i, o in enumerate(orders)}
                I_can = canonical_channel(I, n)
                planar_cols = [i for i, o in enumerate(orders) if I_can in planar_channels_of_ordering(o)]

                def canon(seq):
                    k = seq.index(0)
                    return tuple(seq[k:] + seq[:k])

                col_map = {c: j for j, c in enumerate(planar_cols)}
                rows = []
                for o in orders:
                    for pos in range(n):
                        seq = list(o[pos:] + o[:pos])
                        a = seq[0]
                        rest = seq[1:]
                        for sign in (+1.0, -1.0):
                            row = np.zeros(len(planar_cols), dtype=complex)
                            phase_sum = 0.0
                            for k in range(n - 1):
                                new_ord = canon(rest[:k] + [a] + rest[k:])
                                c = idx[new_ord]
                                if c in col_map:
                                    row[col_map[c]] += np.exp(1j * sign * np.pi * phase_sum)
                                if k < n - 2:
                                    phase_sum += S2[a, rest[k]]
                            rows.append(row)
                M = np.array(rows)
                sv = np.linalg.svd(M, compute_uv=False)
                tol = 1e-9 * sv[0]
                null_dim = int(np.sum(sv < tol))
                exp_dim = (math.factorial(len(I) - 2) * math.factorial(n - len(I) - 2)
                           if abs(x - round(x)) < 1e-9 else 0)
                print(f"n={n}, I={I}, x={x:5.1f}: allowed residue dim = {null_dim} (expected m_I={exp_dim} if int else 0)")
                assert null_dim == exp_dim


if __name__ == "__main__":
    test_combinatorial_identities()
    test_det_m0()
    test_det_F_direct()
    test_monodromy_dimension()
    test_bcj_denominators_symbolic()
    test_step2_residue_space()
    print("\nALL L1 & STEPS 1-2 CHECKS PASSED!")
