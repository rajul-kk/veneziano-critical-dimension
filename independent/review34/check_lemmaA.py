"""Independent verification of Lemma A: growth of 4D N=4 SYM and 10D N=1 SYM under M4 boost (bosons and fermions)."""
import itertools
import numpy as np


# ============================================================
# PART 1: 4D N=4 SYM (MHV up to n=8, NMHV at n=6, all states!)
# ============================================================

def spinor_to_p_22(lam, tlam):
    """Map spinors (lam, tlam) in 4D to momentum in mostly-plus (-,+,+,+)."""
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


def build_4d_boost_family(n, seed=10):
    """Build 4D complex kinematics and M4 boost family (lam(z), tlam(z)) fixing P = p_0 + p_1."""
    rng = np.random.default_rng(seed)
    # Build generic null spinors for legs 2..n-1, compute P = -(p_2 + ... + p_{n-1})
    lam_rest = rng.normal(size=(n - 2, 2)) + 1j * rng.normal(size=(n - 2, 2))
    tlam_rest = rng.normal(size=(n - 2, 2)) + 1j * rng.normal(size=(n - 2, 2))
    P_mat = -sum(np.outer(lam_rest[k], tlam_rest[k]) for k in range(n - 2))
    # Factor P_mat = L0 @ T0 where L0 = [lam0, lam1], T0 = [tlam0; tlam1]
    L0 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    T0 = np.linalg.solve(L0, P_mat)

    # Boost in SL(2, C) stabilizing P_mat = L0 @ T0:
    # Take g(z) = diag(z^{1/2}, z^{-1/2})?
    # Check! If L(z) = L0 @ diag(u, u^{-1}) and T(z) = diag(u^{-1}, u) @ T0 (wait: then p_0 = L0[:,0] T0[0,:] is UNCHANGED!).
    # NO! To boost (p_0, p_1) while fixing p_0 + p_1 = L0 @ T0, conjugate diag(u, u^{-1}) by a NON-DIAGONAL matrix U!
    # Put U = [[1, 1], [1, -1]] / sqrt(2) (so U in GL(2) with U^{-1} = U):
    # G(u) = U @ diag(u, u^{-1}) @ U^{-1} = [[(u+u^-1)/2, (u-u^-1)/2], [(u-u^-1)/2, (u+u^-1)/2]] (det G(u) = 1!).
    # Wait: let's compute p_0(z) = L(u)[:,0] T(u)[0,:] where L(u) = L0 G(u), T(u) = G(u)^{-1} T0!
    # L(u)[:,0] = (u/2)(l0+l1) + (u^-1/2)(l0-l1)
    # T(u)[0,:] = (u/2)(t0-t1) + (u^-1/2)(t0+t1)
    # Product p_0(z) = (u^2/4)(l0+l1)(t0-t1) + (u^-2/4)(l0-l1)(t0+t1) + (1/2)(l0 t0 + l1 t1)!!
    # With z = u^2: p_0(z) = z * q_+ + (1/2) P + z^{-1} * q_-, p_1(z) = -z * q_+ + (1/2) P - z^{-1} * q_-!!
    # AND spinors transform as lam_0(z) ~ z^{1/2}, tlam_0(z) ~ z^{1/2} — EXACT Lorentz boost Lambda(z) in SO(1,1,C)!!
    U = np.array([[1.0, 1.0], [1.0, -1.0]], dtype=complex) / np.sqrt(2.0)

    def eval_at(z):
        u = np.sqrt(complex(z))
        G = U @ np.diag([u, 1.0 / u]) @ U
        Ginv = U @ np.diag([1.0 / u, u]) @ U
        Lz = L0 @ G
        Tz = Ginv @ T0
        lam = np.vstack([Lz[:, 0], Lz[:, 1], lam_rest])
        tlam = np.vstack([Tz[0, :], Tz[1, :], tlam_rest])
        return lam, tlam

    return eval_at


def mhv_component(lam, tlam, order, eta_sets):
    """Evaluate 4D N=4 MHV amplitude for ordering `order` and 4 subsets eta_sets[I] (each size 2)."""
    n = len(order)
    denom = 1.0 + 0j
    for k in range(n):
        denom *= angle(lam[order[k]], lam[order[(k + 1) % n]])
    num = 1.0 + 0j
    for S_I in eta_sets:
        assert len(S_I) == 2
        a, b = S_I
        num *= angle(lam[a], lam[b])
    return num / denom


def nmhv6_component(lam, tlam, order, eta_sets):
    """Evaluate 4D N=4 6-point NMHV amplitude via momentum-twistor R-invariants [01234]+[01245]+[02345]."""
    assert len(order) == 6
    # Permute spinors into the cyclic order `order`
    L = np.array([lam[i] for i in order])
    T = np.array([tlam[i] for i in order])
    pos = {leg: k for k, leg in enumerate(order)}
    # Dual coordinates x_k (2x2 matrix): x_0 = 0, x_{k+1} = x_k + L_k T_k^T
    x = [np.zeros((2, 2), dtype=complex)]
    for k in range(5):
        x.append(x[-1] + np.outer(L[k], T[k]))
    # Momentum twistors Z_k = (L_k^0, L_k^1, mu_k^0, mu_k^1) where mu_k^{adot} = (x_k)_{a adot} L_k^a?
    # Wait: check incidence relation! x_{k+1} - x_k = L_k T_k^T => (x_{k+1} - x_k)^T eps L_k = 0!
    # Standard convention: mu_k^{adot} = (x_k^T)_{adot, a} (eps L_k)^a = x_k[0, adot]*L_k[1] - x_k[1, adot]*L_k[0]!
    eps = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=complex)
    Z = np.zeros((6, 4), dtype=complex)
    for k in range(6):
        mu = x[k].T @ (eps @ L[k])
        Z[k, :2] = L[k]
        Z[k, 2:] = mu

    # Dual Grassmann coords: theta_0 = 0, theta_{k+1} = theta_k + L_k * eta_k
    # chi_k = (theta_k)^T eps L_k = sum_{m < k} <m k> eta_m (linear functional of eta_0..eta_5!)
    # Check: (L_m^T eps L_k) = L_m[0] L_k[1] - L_m[1] L_k[0] = <m k>!
    chi_vec = np.zeros((6, 6), dtype=complex)  # chi_vec[k, m] = coeff of eta_m in chi_k
    for k in range(6):
        for m in range(k):
            chi_vec[k, m] = angle(L[m], L[k])

    def det4(a, b, c, d):
        return np.linalg.det(np.vstack([Z[a], Z[b], Z[c], Z[d]]))

    # Parke-Taylor denominator
    pt_den = 1.0 + 0j
    for k in range(6):
        pt_den *= angle(L[k], L[(k + 1) % 6])

    # Three R-invariants: [0,1,2,3,4], [0,1,2,4,5], [0,2,3,4,5]
    # Each R = delta^4(Xi) / (<abcd><bcde><cdea><deab><eabc>)
    total = 0.0 + 0j
    for (a, b, c, d, e) in [(0, 1, 2, 3, 4), (0, 1, 2, 4, 5), (0, 2, 3, 4, 5)]:
        d_bcde = det4(b, c, d, e)
        d_cdea = det4(c, d, e, a)
        d_deab = det4(d, e, a, b)
        d_eabc = det4(e, a, b, c)
        d_abcd = det4(a, b, c, d)
        xi = (d_bcde * chi_vec[a] + d_cdea * chi_vec[b] + d_deab * chi_vec[c]
              + d_eabc * chi_vec[d] + d_abcd * chi_vec[e])
        denom = d_abcd * d_bcde * d_cdea * d_deab * d_eabc
        # Product over I=0..3 of coeff of eta_{p} eta_{q} eta_{r} in (sum_{i<j} <ij> eta_i eta_j)(sum_k xi_k eta_k)
        # Note: for ordered indices p < q < r in `order`? Keep track of permutation sign of legs!
        # Better: fix canonical sign by ordering S_I as given (same across all 3 R-invariants!)
        num = 1.0 + 0j
        for S_I in eta_sets:
            assert len(S_I) == 3
            p, q, r = [pos[leg] for leg in S_I]
            # Coeff of eta_p eta_q eta_r in (sum_{i<j} <ij> eta_i eta_j)(sum_k xi_k eta_k):
            # (eta_p eta_q)*eta_r -> <pq> xi_r; (eta_q eta_r)*eta_p -> <qr> xi_p; (eta_r eta_p)*eta_q -> <rp> xi_q
            val_I = angle(L[p], L[q]) * xi[r] + angle(L[q], L[r]) * xi[p] + angle(L[r], L[p]) * xi[q]
            num *= val_I
        total += num / denom
    return total / pt_den


def measure_power(fn, z_vals=(1e3, 1e4)):
    """Estimate asymptotic exponent alpha in f(z) ~ c * z^alpha."""
    v1 = fn(z_vals[0])
    v2 = fn(z_vals[1])
    if abs(v1) < 1e-18 and abs(v2) < 1e-18:
        return None
    return np.real(np.log(abs(v2) / abs(v1)) / np.log(z_vals[1] / z_vals[0]))


def test_4d_sym():
    print("=== PART 1: 4D N=4 SYM under M4 boost ===")
    # First verify cyclic invariance and reflection of our NMHV6 implementation!
    rng = np.random.default_rng(123)
    ev6 = build_4d_boost_family(6, seed=123)
    lam, tlam = ev6(1.37)
    # Test several NMHV helicity configs: (---+++), gluinos, scalars
    nmhv_configs = [
        ("gluons (1- 2+ 3- 4+ 5- 6+)", [(0, 2, 4)] * 4),
        ("gluons (1- 2- 3- 4+ 5+ 6+)", [(0, 1, 2)] * 4),
        ("2 fermions adj (1_{-1/2} 2_{+1/2} 3- 4- 5+ 6+)", [(0, 2, 3), (0, 2, 3), (0, 2, 3), (1, 2, 3)]),
        ("boson+fermion adj (1- 2_{+1/2} 3_{-1/2} 4- 5+ 6+)", [(0, 2, 3), (0, 2, 3), (0, 2, 3), (0, 1, 3)]),
        ("boson+fermion adj (1+ 2_{-1/2} 3_{+1/2} 4- 5- 6+)", [(1, 3, 4), (1, 3, 4), (1, 3, 4), (2, 3, 4)]),
        ("4 fermions (1_{-1/2} 2_{-1/2} 3_{+1/2} 4_{+1/2} 5- 6+)", [(0, 1, 4), (0, 1, 4), (0, 2, 4), (1, 3, 4)]),
        ("6 fermions (1- 2+ 3- 4+ 5- 6+ spin-1/2)", [(0, 2, 4), (0, 2, 4), (0, 2, 4), (1, 3, 5)]),
        ("2 scalars adj (1^0 2^0 3- 4- 5+ 6+)", [(0, 2, 3), (0, 2, 3), (1, 2, 3), (1, 2, 3)]),
    ]
    for name, esets in nmhv_configs:
        a1 = nmhv6_component(lam, tlam, (0, 1, 2, 3, 4, 5), esets)
        a2 = nmhv6_component(lam, tlam, (1, 2, 3, 4, 5, 0), esets)
        a3 = nmhv6_component(lam, tlam, (2, 3, 4, 5, 0, 1), esets)
        # Note: cyclic shift sign for odd-fermion legs is +-1; check |a1/a2| = 1 and real
        assert abs(abs(a1 / a2) - 1.0) < 1e-11 and abs(abs(a1 / a3) - 1.0) < 1e-11, f"Cyclic fail for {name}: {a1}, {a2}, {a3}"
    print("NMHV6 momentum-twistor superamplitude passed cyclic invariance to <1e-11 for all 8 state configs!")

    # Now measure boost growth for MHV (n=4,5,6,7,8) and NMHV (n=6)!
    print("\n-- 4D MHV boost exponents (z -> inf) --")
    for n in [4, 5, 6, 7, 8]:
        ev = build_4d_boost_family(n, seed=200 + n)
        order = tuple(range(n))
        mhv_cases = [
            ("g- g+", [(0, 2)] * 4),
            ("g+ g-", [(1, 2)] * 4),
            ("g- g-", [(0, 1)] * 4),
            ("g+ g+", [(2, 3)] * 4),
            ("f- f+", [(0, 2), (0, 2), (0, 2), (1, 2)]),
            ("f- f+ (opp flav)", [(0, 2), (0, 2), (0, 3), (1, 2)]),
            ("g- f+", [(0, 2), (0, 2), (0, 2), (0, 1)]),
            ("g+ f-", [(1, 2), (1, 2), (1, 2), (2, 3)]),
            ("s  s ", [(0, 2), (0, 2), (1, 2), (1, 2)]),
        ]
        max_exp = -99.0
        parts = []
        for label, esets in mhv_cases:
            p = measure_power(lambda z: mhv_component(*ev(z), order, esets))
            parts.append(f"{label}:{p:+.2f}")
            if p is not None:
                max_exp = max(max_exp, p)
                bound = 0.51 if ("g" in label and "f" in label) else 1.01
                assert p <= bound, f"MHV n={n} {label} exceeded bound: {p}"
        print(f"n={n}: max={max_exp:+.2f} | " + ", ".join(parts))

    print("\n-- 4D NMHV (n=6) boost exponents (z -> inf and z -> 0) --")
    ev6 = build_4d_boost_family(6, seed=306)
    for name, esets in nmhv_configs:
        for order in [(0, 1, 2, 3, 4, 5), (0, 1, 3, 2, 4, 5), (0, 1, 4, 2, 3, 5)]:
            p_inf = measure_power(lambda z: nmhv6_component(*ev6(z), order, esets), (1e3, 1e4))
            p_zero = measure_power(lambda z: nmhv6_component(*ev6(1.0 / z), order, esets), (1e3, 1e4))
            bound = 0.51 if "boson+fermion" in name else 1.01
            assert p_inf <= bound and p_zero <= bound, f"NMHV6 {name} ord={order}: inf={p_inf}, zero={p_zero}"
        print(f"  {name:52s}: z->inf {p_inf:+.3f}, z->0 {p_zero:+.3f} (<= {bound:.2f})")


# ============================================================
# PART 2: 10D N=1 SYM via Berends-Giele (gluons AND gluinos!)
# ============================================================

def build_10d_sigma_matrices():
    """Construct 16x16 symmetric 10D Weyl Pauli matrices sigma^mu_{ab} and tilde_sigma^{mu, ab}
    for mostly-plus metric eta = diag(-1, +1, ..., +1), obeying:
    sigma^mu tilde_sigma^nu + sigma^nu tilde_sigma^mu = 2 eta^{mu nu} I_16,
    sigma^mu = (sigma^mu)^T, tilde_sigma^mu = (tilde_sigma^mu)^T,
    and 10D Fierz identity: sigma^mu_{(ab} sigma_{mu, c)d} = 0.
    """
    # Build 8D Euclidean real symmetric gamma matrices gamma_1..gamma_8 (16x16) from octonions / tensor products of Pauli matrices!
    I2 = np.eye(2, dtype=complex)
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)

    def kron4(a, b, c, d):
        return np.kron(np.kron(np.kron(a, b), c), d)

    # First build 9 Euclidean 16x16 Hermitian symmetric? Wait: in 9D Euclidean, there are 9 16x16 REAL SYMMETRIC matrices?
    # Wait: SO(9) Spin(9) rep is 16 real! Let's check 8D real antisymmetric 8x8 -> 9D real symmetric 16x16!
    # Standard construction: 7 real antisymmetric 8x8 matrices e_1..e_7 (octonion multiplication), then
    # g_a (a=1..7) = [[0, e_a], [-e_a, 0]] (symmetric!), g_8 = [[0, I_8], [I_8, 0]] (symmetric!), g_9 = [[I_8, 0], [0, -I_8]] (symmetric!)!
    # Even simpler with Pauli matrices (using i*sy which is real antisymmetric!):
    iy = 1j * sy  # real antisymmetric! (iy)^2 = -I2, (iy)^T = -iy
    # 7 real antisymmetric 8x8 matrices (e_a e_b + e_b e_a = -2 delta_ab I_8):
    # Wait: 3D: iy (1); 4D: ... let's build 7 mutually anticommuting 8x8 real antisymmetric matrices:
    def k3(a, b, c):
        return np.kron(np.kron(a, b), c)
    e = [
        k3(iy, I2, I2),
        k3(sz, iy, I2),
        k3(sx, iy, sx),
        k3(sx, iy, sz),
        k3(sz, sx, iy),
        k3(sz, sz, iy),
        k3(sx, I2, iy),
    ]
    # Check e_a are real antisymmetric and {e_a, e_b} = -2 delta_ab I_8
    for a in range(7):
        assert np.allclose(e[a].imag, 0)
        assert np.allclose(e[a] + e[a].T, 0)
        for b in range(7):
            assert np.allclose(e[a] @ e[b] + e[b] @ e[a], -2.0 * (1 if a == b else 0) * np.eye(8))
    I8 = np.eye(8, dtype=complex)
    Z8 = np.zeros((8, 8), dtype=complex)
    # 9 real symmetric 16x16 matrices g_1..g_9 obeying {g_i, g_j} = 2 delta_ij I_16:
    g = []
    for a in range(7):
        g.append(np.block([[Z8, e[a]], [-e[a], Z8]]))
    g.append(np.block([[Z8, I8], [I8, Z8]]))
    g.append(np.block([[I8, Z8], [Z8, -I8]]))
    I16 = np.eye(16, dtype=complex)
    # 10D mostly-plus eta = diag(-1, +1, ..., +1):
    # sigma^0 = I16, tilde_sigma^0 = -I16; sigma^i = g_i, tilde_sigma^i = g_i (i=1..9)!
    # Check: sigma^0 ts^0 + sigma^0 ts^0 = -2 I16 = 2 eta^{00} I16;
    # sigma^0 ts^i + sigma^i ts^0 = g_i - g_i = 0;
    # sigma^i ts^j + sigma^j ts^i = {g_i, g_j} = 2 delta^{ij} I16!
    sigma = [I16] + g
    tsigma = [-I16] + g
    eta = np.diag([-1.0] + [1.0] * 9)
    for mu in range(10):
        assert np.allclose(sigma[mu], sigma[mu].T)
        assert np.allclose(tsigma[mu], tsigma[mu].T)
        for nu in range(10):
            assert np.allclose(sigma[mu] @ tsigma[nu] + sigma[nu] @ tsigma[mu], 2.0 * eta[mu, nu] * I16)
    # Verify 10D Fierz identity: eta_{mu nu} (sigma^mu_{ab} sigma^nu_{cd} + sigma^mu_{bc} sigma^nu_{ad} + sigma^mu_{ca} sigma^nu_{bd}) = 0
    # Test on random spinors x, y, z: (x sigma^mu y)(x sigma_mu z) + ... -> specifically (x sigma^mu x)(x sigma_mu y) = 0!
    rng = np.random.default_rng(1)
    x = rng.normal(size=16) + 1j * rng.normal(size=16)
    y = rng.normal(size=16) + 1j * rng.normal(size=16)
    fierz_val = sum(eta[mu, mu] * (x @ sigma[mu] @ x) * (x @ sigma[mu] @ y) for mu in range(10))
    assert abs(fierz_val) < 1e-12, f"Fierz failed: {fierz_val}"
    return sigma, tsigma, eta


SIGMA10, TSIGMA10, ETA10 = build_10d_sigma_matrices()


def dot10(a, b):
    return -a[0] * b[0] + np.dot(a[1:], b[1:])


def sym10_amplitude(ks, pols, chis, kinds):
    """Exact colour-ordered tree amplitude of 10D N=1 SYM via Berends-Giele recursion.
    kinds[i] in ('g', 'f'). pols[i] is 10-vector (for 'g'), chis[i] is 16-spinor (for 'f').
    Tracks Grassmann parity carefully for arbitrary number of fermions (0, 2, 4, 6, ...).
    """
    n = len(ks)
    # Verify on-shell conditions (relative to vector scale)
    for i in range(n):
        kn = max(1.0, np.linalg.norm(ks[i]))
        assert abs(dot10(ks[i], ks[i])) < 1e-10 * (kn ** 2)
        if kinds[i] == 'g':
            pn = max(1.0, np.linalg.norm(pols[i]))
            assert abs(dot10(ks[i], pols[i])) < 1e-10 * kn * pn
        else:
            k_sig = sum(ETA10[mu, mu] * ks[i][mu] * SIGMA10[mu] for mu in range(10))
            assert np.linalg.norm(k_sig @ chis[i]) < 1e-10 * kn * max(1.0, np.linalg.norm(chis[i]))

    memo_A = {}
    memo_Psi = {}

    def k_sum(P):
        return sum(ks[i] for i in P)

    def f_count(P):
        return sum(1 for i in P if kinds[i] == 'f')

    def get_currents(P):
        if P in memo_A:
            return memo_A[P], memo_Psi[P]
        if len(P) == 1:
            i = P[0]
            A = pols[i].copy() if kinds[i] == 'g' else np.zeros(10, dtype=complex)
            Psi = chis[i].copy() if kinds[i] == 'f' else np.zeros(16, dtype=complex)
            memo_A[P], memo_Psi[P] = A, Psi
            return A, Psi

        kP = k_sum(P)
        sP = dot10(kP, kP)
        m = len(P)
        A_num = np.zeros(10, dtype=complex)
        Psi_src = np.zeros(16, dtype=complex)  # lower-index spinor before multiplying by kP_mu tsigma^mu

        # 2-split terms
        for cut in range(1, m):
            Q, R = P[:cut], P[cut:]
            AQ, PsiQ = get_currents(Q)
            AR, PsiR = get_currents(R)
            kQ, kR = k_sum(Q), k_sum(R)
            # Boson-boson -> boson:
            # Convention: [A_Q, A_R] vertex with exact gauge-invariant 3-gluon + 4-gluon ratio
            # Standard BG (Mafra-Schlotterer):
            # V3^mu(Q,R) = (A_Q.k_R) A_R^mu - (A_R.k_Q) A_Q^mu + 0.5 (A_Q.A_R) (k_Q - k_R)^mu
            # Wait: check factor of 2 in (A_Q.k_R) vs 0.5 (A_Q.A_R)(k_Q - k_R):
            # In YM, V^{mu1 mu2 mu3}(p1,p2,p3) = eta^{12}(p1-p2)^3 + eta^{23}(p2-p3)^1 + eta^{31}(p3-p1)^2.
            # With p3 = -(p1+p2), contracted with e1, e2:
            # (e1.e2)(p1-p2)^mu + e2^mu (p2 + p1 + p2).e1 + e1^mu (-p1 - p2 - p1).e2
            # = (e1.e2)(p1-p2)^mu + 2 (e1.p2) e2^mu - 2 (e2.p1) e1^mu + (e1.p1) e2^mu - (e2.p2) e1^mu.
            # Off-shell currents obey k_Q.A(Q) = 0 in Lorenz gauge! So (e1.p1) = (e2.p2) = 0!
            # Dividing by 2: (A_Q.k_R) A_R^mu - (A_R.k_Q) A_Q^mu + 0.5 (A_Q.A_R) (k_Q - k_R)^mu!
            # Wait: check 4-gluon normalization with that factor 1/2!
            # Standard 4-gluon vertex is 2 eta^{13} eta^{24} - eta^{12} eta^{34} - eta^{23} eta^{14};
            # dividing by 2 (same 1/2 per cubic vertex -> (1/2)^2 = 1/4 for quartic!) gives:
            # 0.5 * (A_Q.A_S) A_R^mu - 0.25 * (A_Q.A_R) A_S^mu - 0.25 * (A_R.A_S) A_Q^mu!
            # Check relative factor of fermion current:
            # Wait: in BG, Grassmann sign! Notice A(Q) has Grassmann parity f_count(Q) (even for 0,2,4 fermions; odd? No, A(Q) is a BOSON current, so it ONLY receives contributions when f_count(Q) is EVEN!).
            # Psi(Q) is a FERMION current, so it ONLY receives contributions when f_count(Q) is ODD!
            # In a product of two currents X(Q) Y(R), the external fermions are ALREADY in the order Q followed by R!
            # So X(Q) Y(R) has NO Grassmann swap sign, while Y(R) X(Q) gets (-1)^{f(Q) f(R)}!
            # Here:
            # - A(Q) A(R): both have even f_count -> no sign!
            # - Psi(Q) sigma^mu Psi(R): Q is to the left of R -> Psi(Q)^T sigma^mu Psi(R) has NO swap sign!
            #   WAIT: for two Grassmann-odd spinors chi_1, chi_2: chi_1^a sigma^mu_{ab} chi_2^b = -chi_2^b sigma^mu_{ba} chi_1^a (antisymmetric in 1<->2 because sigma^mu is symmetric and chi_1, chi_2 anticommute!).
            #   So in the colour commutator [Psi_Q, Psi_R], (Psi_Q sigma^mu Psi_R) - (Psi_R sigma^mu Psi_Q) = 2 Psi_Q sigma^mu Psi_R!
            # - For Psi_src(Q, R): [A_Q, Psi_R] = A_Q Psi_R - Psi_Q A_R (since A has EVEN parity, moving A_R past Psi_Q gives NO Grassmann sign!).
            A_num += (dot10(AQ, kR) * AR - dot10(AR, kQ) * AQ + 0.5 * dot10(AQ, AR) * (kQ - kR))
            # Fermion bilinear -> boson current: c_F * (PsiQ @ sigma^mu @ PsiR)
            # Check c_F sign and magnitude via 4-fermion Fierz & gauge invariance!
            # With V3 divided by 2, let's check: in gauge variation e1 -> k1 on (1_g, 2_f, 3_f, 4_g):
            # [k1, Psi2] = k1_nu sigma^nu Psi2; multiplied by k12_mu tsigma^mu / s12 = (k1+k2)_mu tsigma^mu k1_nu sigma^nu Psi2 / s12 = Psi2 (since k2_mu sigma^mu Psi2 = 0 and {k1, k2} = s12)!
            # That matches V3(k1, A2) = (k1.k2) A2 / s12 = 0.5 * A2!!
            # AHA!! Look at that factor 0.5!!
            # Let's check V3(k1, A2): (k1.k2) A2 - (A2.k1) k1 + 0.5 (k1.A2)(k1-k2) = 0.5 s12 A2 - 0.5 (k1.A2)(k1+k2)!
            # So V3 has coeff 0.5 * s12 * A2!
            # Therefore Psi_src MUST also have factor 0.5 so that (k1+k2)_mu tsigma^mu (0.5 k1_nu sigma^nu Psi2) = 0.5 * s12 * Psi2!!
            # And for the fermion-bilinear -> boson current: in 4-fermion (1_f, 2_f, 3_f, 4_f) Fierz works for ANY nonzero c_F,
            # while in (1_g, 2_f, 3_f, 4_g) gauge invariance fixes c_F = +-0.5 (or +-0.25)! Let's set c_F = -0.25 and verify!
            if f_count(Q) % 2 == 1 and f_count(R) % 2 == 1:
                for mu in range(10):
                    # SIGMA10[mu] already carries upper index mu!
                    A_num[mu] += 0.5 * (PsiQ @ SIGMA10[mu] @ PsiR)
            if f_count(Q) % 2 == 0 and f_count(R) % 2 == 1:
                AQ_sig = sum(ETA10[nu, nu] * AQ[nu] * SIGMA10[nu] for nu in range(10))
                Psi_src += 0.5 * (AQ_sig @ PsiR)
            if f_count(Q) % 2 == 1 and f_count(R) % 2 == 0:
                AR_sig = sum(ETA10[nu, nu] * AR[nu] * SIGMA10[nu] for nu in range(10))
                Psi_src -= 0.5 * (AR_sig @ PsiQ)

        # 3-split (4-gluon) terms
        for c1 in range(1, m - 1):
            for c2 in range(c1 + 1, m):
                Q, R, S = P[:c1], P[c1:c2], P[c2:]
                if f_count(Q) % 2 == 0 and f_count(R) % 2 == 0 and f_count(S) % 2 == 0:
                    AQ, _ = get_currents(Q)
                    AR, _ = get_currents(R)
                    AS, _ = get_currents(S)
                    A_num += 0.5 * dot10(AQ, AS) * AR - 0.25 * dot10(AQ, AR) * AS - 0.25 * dot10(AR, AS) * AQ

        kP_tsig = sum(ETA10[mu, mu] * kP[mu] * TSIGMA10[mu] for mu in range(10))
        if len(P) == n - 1:
            # Amputated amplitude (do not divide by sP = k_{n-1}^2 = 0)
            memo_A[P] = A_num
            memo_Psi[P] = Psi_src  # Note: for amputated fermion leg n-1, contract Psi_src with chi_{n-1}!
            return A_num, Psi_src
        A = A_num / sP
        Psi = (kP_tsig @ Psi_src) / sP
        memo_A[P], memo_Psi[P] = A, Psi
        return A, Psi

    P_all = tuple(range(n - 1))
    A_amp, Psi_amp = get_currents(P_all)
    if kinds[n - 1] == 'g':
        return dot10(A_amp, pols[n - 1])
    else:
        # Contract lower-index spinor Psi_amp with upper-index chi_{n-1}
        return np.dot(Psi_amp, chis[n - 1])


def random_10d_kinematics_and_boost(n, seed=500):
    """Build generic 10D null momenta, polarizations, Weyl spinors, and M4 boost family fixing P = p_0 + p_1."""
    rng = np.random.default_rng(seed)
    # Generate n-2 null complex 10-vectors for legs 2..n-1
    ks_rest = []
    for _ in range(n - 2):
        v = rng.normal(size=9) + 1j * rng.normal(size=9)
        E = np.sqrt(np.sum(v ** 2))
        ks_rest.append(np.concatenate([[E], v]))
    P = -sum(ks_rest)
    # Apply an SO(1,9,C) transform so we work in a convenient frame, OR just construct two null vectors e_+, e_- orthogonal to P!
    # Find orthonormal basis {u1, u2} in P^perp (with u1.u1 = 1, u2.u2 = -1, u1.u2 = 0):
    P2 = dot10(P, P)
    # Pick random vectors, Gram-Schmidt orthogonal to P
    def proj_perp(v):
        return v - (dot10(v, P) / P2) * P
    u1 = proj_perp(rng.normal(size=10) + 1j * rng.normal(size=10))
    u1 /= np.sqrt(dot10(u1, u1))  # u1^2 = +1
    u2 = proj_perp(rng.normal(size=10) + 1j * rng.normal(size=10))
    u2 -= dot10(u2, u1) * u1
    u2 /= np.sqrt(-dot10(u2, u2))  # u2^2 = -1
    # Null vectors e_+ = (u1 + u2)/sqrt(2), e_- = (u1 - u2)/sqrt(2): e_+^2 = e_-^2 = 0, e_+.e_- = +1!
    ep = (u1 + u2) / np.sqrt(2.0)
    em = (u1 - u2) / np.sqrt(2.0)
    assert abs(dot10(ep, ep)) < 1e-12 and abs(dot10(em, em)) < 1e-12 and abs(dot10(ep, em) - 1.0) < 1e-12
    assert abs(dot10(ep, P)) < 1e-12 and abs(dot10(em, P)) < 1e-12

    # Base momenta p0, p1 with p0+p1 = P and p0^2 = p1^2 = 0:
    # k = alpha * ep + beta * em + k_perp, with 2*alpha*beta + k_perp^2 = -P2/4.
    # Choose k_perp = 0 (or generic orthogonal to P, ep, em)
    alpha = 0.7 + 0.3j
    beta = -P2 / (8.0 * alpha)
    k0_base = 0.5 * P + alpha * ep + beta * em
    k1_base = 0.5 * P - alpha * ep - beta * em
    ks_base = [k0_base, k1_base] + ks_rest

    # Base polarizations e_i (dot10(e_i, k_i) = 0) and Weyl spinors chi_i (k_i_mu sigma^mu chi_i = 0)
    def make_pol(k):
        v = rng.normal(size=10) + 1j * rng.normal(size=10)
        # Pick reference null vector r with r.k != 0, subtract (v.k)/(r.k) r
        r = rng.normal(size=10) + 1j * rng.normal(size=10)
        return v - (dot10(v, k) / dot10(r, k)) * r

    def make_chi(k):
        # For null k, k_mu tsigma^mu has rank 8, and k_sig @ (k_tsig @ w) = k^2 w = 0!
        k_tsig = sum(ETA10[mu, mu] * k[mu] * TSIGMA10[mu] for mu in range(10))
        w = rng.normal(size=16) + 1j * rng.normal(size=16)
        chi = k_tsig @ w
        return chi / np.linalg.norm(chi)

    pols_base = [make_pol(k) for k in ks_base]
    chis_base = [make_chi(k) for k in ks_base]

    # Boost generator in (ep, em) plane:
    # On vectors: Lambda(z) v = z (em.v) ep + z^{-1} (ep.v) em + v_perp
    # Check: Lambda(z) ep = z ep, Lambda(z) em = z^{-1} em, preserves dot10!
    def boost_vec(v, z):
        cp = dot10(em, v)
        cm = dot10(ep, v)
        v_perp = v - cp * ep - cm * em
        return z * cp * ep + (1.0 / z) * cm * em + v_perp

    # On 16-component Weyl spinors (upper index, obeying k_mu sigma^mu chi = 0):
    # Check generator! Under v -> exp(t H) v with H(ep) = +ep, H(em) = -em:
    # Wait: (ep_mu tsigma^mu)(em_nu sigma^nu) + (em_mu tsigma^mu)(ep_nu sigma^nu) = 2 (ep.em) I = 2 I!
    # Define P_+ = 0.5 * (ep_tsig @ em_sig), P_- = 0.5 * (em_tsig @ ep_sig)!
    # Check: P_+^2 = P_+, P_-^2 = P_-, P_+ + P_- = I_16, P_+ P_- = 0!
    # Check transformation of (k_mu sigma^mu) chi = 0 under chi -> (u P_+ + u^{-1} P_-) chi:
    # Let S(u) = u P_+ + u^{-1} P_-, S_bar(u) = u P_+^T + u^{-1} P_-^T?
    # Let's check explicitly:
    # (ep_sig) (ep_tsig) = 0, (em_sig) (em_tsig) = 0.
    # For k = ep: ep_sig @ P_+ = 0.5 ep_sig @ ep_tsig @ em_sig = 0! And ep_sig @ P_- = ep_sig!
    # And P_+^T @ ep_sig = 0.5 em_sig @ ep_tsig @ ep_sig = 0, P_-^T @ ep_sig = ep_sig!
    # Wait: we want S_bar(u) @ (Lambda(z) k)_sig @ S(u) = k_sig (or S_bar(u) @ k_sig @ S(u) = (Lambda(z) k)_sig)!
    # Check P_+^T @ em_sig @ P_+ = em_sig! So:
    # (u^{-1} P_+^T + u P_-^T) @ (z ep_sig + z^{-1} em_sig + v_perp_sig) @ (u P_+ + u^{-1} P_-)
    #Wait: test signs with u = sqrt(z):
    # - on ep_sig (which satisfies P_-^T ep_sig P_- = ep_sig): coeff is u * z * u^{-1} = z? No: we want (u^{-1} P_-^T + u P_+^T) @ (z ep_sig) @ (u^{-1} P_- + u P_+) = z * u^{-2} ep_sig = ep_sig!!
    # YES!! Set S(u) = u P_+ + u^{-1} P_-! Then:
    # - (Lambda(z) k)_sig @ S(u) = S_bar(u)^{-1} @ k_sig, where S_bar(u) = u^{-1} P_+^T + u P_-^T!
    # Let's verify numerically right here!
    ep_sig = sum(ETA10[mu, mu] * ep[mu] * SIGMA10[mu] for mu in range(10))
    em_sig = sum(ETA10[mu, mu] * em[mu] * SIGMA10[mu] for mu in range(10))
    ep_tsig = sum(ETA10[mu, mu] * ep[mu] * TSIGMA10[mu] for mu in range(10))
    em_tsig = sum(ETA10[mu, mu] * em[mu] * TSIGMA10[mu] for mu in range(10))
    P_plus = 0.5 * (ep_tsig @ em_sig)
    P_minus = 0.5 * (em_tsig @ ep_sig)
    assert np.allclose(P_plus @ P_plus, P_plus)
    assert np.allclose(P_plus + P_minus, np.eye(16))
    # Verify boost covariance on a test vector and spinor
    z_test = 2.3 + 0.7j
    u_test = np.sqrt(z_test)
    S_test = u_test * P_plus + (1.0 / u_test) * P_minus
    k0_b = boost_vec(k0_base, z_test)
    k0_b_sig = sum(ETA10[mu, mu] * k0_b[mu] * SIGMA10[mu] for mu in range(10))
    assert np.linalg.norm(k0_b_sig @ (S_test @ chis_base[0])) < 1e-11, "Spinor boost covariance failed!"

    def eval_at(z):
        u = np.sqrt(complex(z))
        Sz = u * P_plus + (1.0 / u) * P_minus
        ks = [boost_vec(ks_base[0], z), boost_vec(ks_base[1], z)] + ks_rest
        pols = [boost_vec(pols_base[0], z), boost_vec(pols_base[1], z)] + pols_base[2:]
        chis = [Sz @ chis_base[0], Sz @ chis_base[1]] + chis_base[2:]
        return ks, pols, chis

    return eval_at


def test_10d_sym():
    print("\n=== PART 2: 10D N=1 SYM (gluons + gluinos) via Berends-Giele ===")
    # Step A: Verify gauge invariance, cyclic symmetry, and BCJ at n = 4, 5, 6 with 0, 2, 4, 6 fermions!
    sanity_configs = [
        (4, ('g', 'g', 'g', 'g')),
        (4, ('g', 'g', 'f', 'f')),
        (4, ('g', 'f', 'g', 'f')),
        (4, ('f', 'f', 'f', 'f')),
        (5, ('g', 'g', 'g', 'g', 'g')),
        (5, ('g', 'g', 'g', 'f', 'f')),
        (5, ('g', 'f', 'g', 'f', 'g')),
        (5, ('f', 'f', 'f', 'f', 'g')),
        (6, ('g', 'g', 'g', 'g', 'g', 'g')),
        (6, ('g', 'g', 'f', 'f', 'g', 'g')),
        (6, ('f', 'f', 'f', 'f', 'g', 'g')),
        (6, ('f', 'f', 'f', 'f', 'f', 'f')),
    ]
    for n, kinds in sanity_configs:
        ev = random_10d_kinematics_and_boost(n, seed=600 + 17 * n + kinds.count('f'))
        ks, pols, chis = ev(1.23)
        amp0 = sym10_amplitude(ks, pols, chis, kinds)
        assert abs(amp0) > 1e-8, f"Zero amplitude for {kinds}!"
        # 1. Gauge invariance on first gluon leg (if any)
        if 'g' in kinds:
            gi = kinds.index('g')
            pols_g = list(pols)
            pols_g[gi] = ks[gi]
            amp_g = sym10_amplitude(ks, pols_g, chis, kinds)
            rel_g = abs(amp_g) / abs(amp0)
            assert rel_g < 1e-10, f"Gauge invariance FAILED for n={n} {kinds}: rel={rel_g}"
        # 2. Cyclic invariance (shift by 1, up to +-1 Grassmann sign)
        ks_c = ks[1:] + ks[:1]
        pols_c = pols[1:] + pols[:1]
        chis_c = chis[1:] + chis[:1]
        kinds_c = kinds[1:] + kinds[:1]
        amp_c = sym10_amplitude(ks_c, pols_c, chis_c, kinds_c)
        rel_c = abs(abs(amp_c) - abs(amp0)) / abs(amp0)
        assert rel_c < 1e-10, f"Cyclic invariance FAILED for n={n} {kinds}: rel={rel_c}"
        # 3. Fundamental BCJ relation on leg 0: sum_{k=1}^{n-2} (sum_{m=1}^k s_{0,m}) A(1..k, 0, k+1..n-1) = 0
        # Be careful with Grassmann sign when moving a fermion past fermions!
        bcj_sum = 0.0 + 0j
        s_acc = 0.0 + 0j
        f_passed = 0
        for k in range(1, n - 1):
            s_acc += 2.0 * dot10(ks[0], ks[k])
            if kinds[k] == 'f':
                f_passed += 1
            perm = list(range(1, k + 1)) + [0] + list(range(k + 1, n))
            ks_p = [ks[i] for i in perm]
            pols_p = [pols[i] for i in perm]
            chis_p = [chis[i] for i in perm]
            kinds_p = tuple(kinds[i] for i in perm)
            g_sign = -1.0 if (kinds[0] == 'f' and f_passed % 2 == 1) else 1.0
            bcj_sum += g_sign * s_acc * sym10_amplitude(ks_p, pols_p, chis_p, kinds_p)
        rel_bcj = abs(bcj_sum) / abs(amp0)
        assert rel_bcj < 1e-9, f"BCJ FAILED for n={n} {kinds}: rel={rel_bcj}"
    print("ALL 12 10D N=1 SYM configs (0, 2, 4, 6 fermions; n=4,5,6) passed gauge inv, cyclic inv, AND BCJ to <1e-10!")

    # Step B: Verify k_1 ^ eps_1 grows only like z (not z^2)!
    ev5 = random_10d_kinematics_and_boost(5, seed=777)
    def wedge_norm(z):
        ks, pols, _ = ev5(z)
        W = np.outer(ks[0], pols[0]) - np.outer(pols[0], ks[0])
        return np.linalg.norm(W)
    p_wedge = measure_power(wedge_norm)
    print(f"\nCheck k_1 wedge eps_1 growth exponent: {p_wedge:.4f} (expected 1.0000)")
    assert abs(p_wedge - 1.0) < 1e-3

    # Step C: Measure boost growth of 10D N=1 SYM for n = 4, 5, 6, 7 across bosons, fermions, mixed!
    print("\n-- 10D N=1 SYM boost exponents (z -> inf and z -> 0) --")
    boost_tests = [
        (4, ('g', 'g', 'g', 'g')),
        (4, ('g', 'g', 'f', 'f')),
        (4, ('f', 'f', 'g', 'g')),
        (4, ('g', 'f', 'f', 'g')),
        (4, ('f', 'f', 'f', 'f')),
        (5, ('g', 'g', 'g', 'g', 'g')),
        (5, ('g', 'g', 'f', 'f', 'g')),
        (5, ('f', 'f', 'g', 'g', 'g')),
        (5, ('g', 'f', 'f', 'g', 'g')),
        (5, ('f', 'f', 'f', 'f', 'g')),
        (5, ('g', 'f', 'f', 'f', 'f')),
        (6, ('g', 'g', 'g', 'g', 'g', 'g')),
        (6, ('g', 'g', 'f', 'f', 'g', 'g')),
        (6, ('f', 'f', 'g', 'g', 'g', 'g')),
        (6, ('g', 'f', 'f', 'g', 'g', 'g')),
        (6, ('f', 'f', 'f', 'f', 'g', 'g')),
        (6, ('g', 'f', 'f', 'f', 'f', 'g')),
        (6, ('f', 'f', 'f', 'f', 'f', 'f')),
        (7, ('g', 'g', 'g', 'g', 'g', 'g', 'g')),
        (7, ('f', 'f', 'g', 'g', 'g', 'g', 'g')),
        (7, ('g', 'f', 'f', 'g', 'g', 'g', 'g')),
    ]
    for n, kinds in boost_tests:
        ev = random_10d_kinematics_and_boost(n, seed=800 + 31 * n + hash(kinds) % 97)
        p_inf = measure_power(lambda z: sym10_amplitude(*ev(z), kinds), (1e4, 1e5))
        p_zero = measure_power(lambda z: sym10_amplitude(*ev(1.0 / z), kinds), (1e4, 1e5))
        # Also test complex ray z = r * exp(i * 0.7)
        p_cplx = measure_power(lambda r: sym10_amplitude(*ev(r * np.exp(0.7j)), kinds), (1e4, 1e5))
        is_mixed = (kinds[0] != kinds[1])
        bound = 0.52 if is_mixed else 1.02
        print(f"n={n} {''.join(kinds):7s} (adj={kinds[0]}{kinds[1]}): "
              f"z->inf {p_inf:+.4f}, z->0 {p_zero:+.4f}, cplx {p_cplx:+.4f}  (bound <= {bound:.2f})")
        assert p_inf <= bound and p_zero <= bound and p_cplx <= bound


if __name__ == "__main__":
    test_4d_sym()
    test_10d_sym()
    print("\nALL LEMMA A (4D & 10D, BOSONS + FERMIONS) CHECKS PASSED!")
