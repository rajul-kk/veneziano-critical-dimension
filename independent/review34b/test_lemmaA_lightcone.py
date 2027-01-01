"""Independent verification of Lemma A's light-cone hard-line proof in 10D/4D SYM."""
import numpy as np

# ---------------------------------------------------------------------------
# 1. 10D Majorana-Weyl sigma matrices in signature (2, 8): diag(+1,-1,+1,-1,...,-1)
#    Wait: let's work with complexified Minkowski metric eta = diag(+1,-1,+1,-1,-1,-1,-1,-1,-1,-1)
#    (the Step-4 (2,8) signature, and we also test Lorentzian (1,9) and 4D (2,2)).
# ---------------------------------------------------------------------------

def build_10d_sigma(eta):
    """Build 16x16 symmetric sigma^mu and tilde_sigma^mu satisfying
    sigma^mu tilde_sigma^nu + sigma^nu tilde_sigma^mu = 2 eta^{mu nu} I_16
    and 10D Fierz identity: sum_mu sigma^mu_{a(b} sigma_{mu, cd)} = 0."""
    # Start from Euclidean 8D SO(8) gamma matrices (8x8 real, gamma_i^T gamma_j + gamma_j^T gamma_i = 2 delta_ij)
    I2 = np.eye(2, dtype=np.complex128)
    s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    eps = np.array([[0, 1], [-1, 0]], dtype=np.complex128)  # i s2, real antisymmetric

    def kron3(a, b, c):
        return np.kron(np.kron(a, b), c)

    # 7 real antisymmetric 8x8 matrices satisfying {e_a, e_b} = -2 delta_ab, plus I_8
    # Standard octonionic / Clifford representation for SO(8):
    g_eucl = [
        kron3(I2, I2, I2),         # g0 = I_8 (symmetric)
        kron3(eps, I2, I2),        # antisymmetric
        kron3(s3, eps, I2),
        kron3(s3, s3, eps),
        kron3(s1, eps, s1),
        kron3(s1, I2, eps),
        kron3(s1, s3, s1),         # wait - let's build strictly via 10D Dirac + chirality!
    ]
    # Better: build 32x32 10D Dirac matrices Gamma^0..Gamma^9 with {G^mu, G^nu} = 2 eta^{mu nu},
    # charge conjugation C with C G^mu C^{-1} = - (G^mu)^T (or + (G^mu)^T),
    # and project to chiral blocks!
    # Standard 5-qubit construction for Euclidean {E^a, E^b} = 2 delta^{ab}, a=0..9:
    # E^{2k} = s3^{\otimes k} \otimes s1 \otimes I^{\otimes (4-k)}
    # E^{2k+1} = s3^{\otimes k} \otimes s2 \otimes I^{\otimes (4-k)}
    def kron_list(mats):
        res = mats[0]
        for m in mats[1:]:
            res = np.kron(res, m)
        return res

    E = []
    for k in range(5):
        mats1 = [s3]*k + [s1] + [I2]*(4-k)
        mats2 = [s3]*k + [s2] + [I2]*(4-k)
        E.append(kron_list(mats1))
        E.append(kron_list(mats2))
    # Chirality matrix Gamma_11 = (-i)^5 E^0...E^9 = s3^{\otimes 5}
    G11 = kron_list([s3]*5)
    # Charge conjugation B such that B E^a B^{-1} = +(E^a)^T:
    # s1^T = s1, s2^T = -s2, s3^T = s3.
    # For k=0..4: B_even = prod_{k} (s1 or s2)? Let's check:
    # If B = (s1) \otimes (s2) \otimes (s1) \otimes (s2) \otimes (s1):
    # Actually let's check B_+ = kron_list([s1, s2, s1, s2, s1]) vs [s2, s1, s2, s1, s2]:
    # Under conjugation by C_mat = kron_list([s2, s1, s2, s1, s2]):
    # wait: (s2) s3 (s2) = -s3, (s2) s1 (s2) = -s1, (s2) s2 (s2) = +s2.
    # So to get +E^T:
    # Let's just solve directly: E^{2k} is symmetric (+), E^{2k+1} is antisymmetric (-).
    # We need C E^{2k} C^{-1} = +E^{2k}, C E^{2k+1} C^{-1} = -E^{2k+1},
    # OR C E^{2k} C^{-1} = -E^{2k}, C E^{2k+1} C^{-1} = +E^{2k+1}.
    # Take C = kron_list([s1, s2, s1, s2, s1]):
    # Check k=0: s1 s1 s1 = +s1, s1 s2 s1 = -s2.
    # Check k=1: (s1 s3 s1) x (s2 s1 s2) = (-s3) x (-s1) = +s3 x s1; (-s3) x (+s2) = -s3 x s2!
    # Check k=2: (-s3)(-s3) x (+s1) = +; (-s3)(-s3) x (-s2) = -!
    # Works for ALL k=0..4!!
    C = kron_list([s1, s2, s1, s2, s1])
    # Check C E^a C^{-1} = (E^a)^T and C^T = C, C G11 C^{-1} = -G11:
    # s1 s3 s1 = -s3 (5 times -> (-1)^5 = -1), so C swaps chirality!
    # C^T = (s1^T, s2^T, s1^T, s2^T, s1^T) = (+)(-)(+)(-)(+) C = +C!
    # Therefore (C E^a)^T = (E^a)^T C^T = (C E^a C^{-1}) C = C E^a (SYMMETRIC!!).
    for a in range(10):
        assert np.allclose(C @ E[a] @ C, E[a].T)
    assert np.allclose(C @ G11 @ C, -G11)
    assert np.allclose(C.T, C)

    # Convert to signature eta: G^mu = sqrt(eta_mu) E^mu
    G = [np.sqrt(complex(eta[mu])) * E[mu] for mu in range(10)]
    # Project to chirality +1 and -1 indices
    diag11 = np.real(np.diag(G11))
    idx_p = np.where(diag11 > 0)[0]
    idx_m = np.where(diag11 < 0)[0]
    assert len(idx_p) == 16 and len(idx_m) == 16

    # C G^mu maps chiral + to chiral + (since G^mu swaps chirality and C swaps chirality)!
    # Wait: let's check: G11 (C G^mu) = -C G11 G^mu = +C G^mu G11, so C G^mu is BLOCK DIAGONAL!
    # Let tilde_sigma^mu = (C G^mu)_{++} (lower indices: psi^T tilde_sigma^mu psi),
    # and sigma^mu = ((G^mu) C^{-1})_{++} = (G^mu C)_{++} (upper indices: propagator k_mu sigma^mu)!
    # Check (sigma^mu)(tilde_sigma^nu) + (sigma^nu)(tilde_sigma^mu):
    # (G^mu C)(C G^nu) = G^mu G^nu (since C^2 = I)!
    # Restricting to ++ block gives (G^mu G^nu + G^nu G^mu)_{++} = 2 eta^{mu nu} I_16!
    sigma = []
    tsigma = []
    for mu in range(10):
        ts = (C @ G[mu])[np.ix_(idx_p, idx_p)]
        s = (G[mu] @ C)[np.ix_(idx_p, idx_p)]
        assert np.allclose(ts, ts.T, atol=1e-13)
        assert np.allclose(s, s.T, atol=1e-13)
        sigma.append(s)
        tsigma.append(ts)

    # Verify Clifford algebra and 10D Fierz identity!
    for mu in range(10):
        for nu in range(10):
            ac = sigma[mu] @ tsigma[nu] + sigma[nu] @ tsigma[mu]
            assert np.allclose(ac, 2 * (eta[mu] if mu == nu else 0.0) * np.eye(16), atol=1e-12)

    # Fierz test on random spinors u1, u2, u3, u4:
    rng = np.random.default_rng(12345)
    u = [rng.normal(size=16) + 1j * rng.normal(size=16) for _ in range(4)]
    def contract_fierz(a, b, c, d):
        val = 0j
        for mu in range(10):
            val += eta[mu] * (a @ tsigma[mu] @ b) * (c @ tsigma[mu] @ d)
        return val
    fierz = (contract_fierz(u[0], u[1], u[2], u[3])
             + contract_fierz(u[0], u[2], u[3], u[1])
             + contract_fierz(u[0], u[3], u[1], u[2]))
    assert abs(fierz) < 1e-11, f"Fierz failed: {fierz}"
    return np.array(sigma), np.array(tsigma)


# ---------------------------------------------------------------------------
# 2. Kinematics in Step-4 (2, D-2) region, boost, polarisations, spinors
# ---------------------------------------------------------------------------

def dot(a, b, eta):
    return np.sum(eta * a * b)

def make_step4_kinematics(n, D, eta, seed=42):
    """Build real (2, D-2) momenta in Step-4 open region (embedded in 10D):
    metric: eta[0]=+1 (E), eta[1]=-1 (x), eta[2]=+1 (y), eta[3:]=-1 (rest).
    p_3..p_{n-1} null with E>0, x>0, y small; p_n null with E>0 and opposite spatial;
    P = p_1 + p_2 = -(p_3 + ... + p_n) = (-M, 0, ..., 0) (so P^2 = M^2 > 0)."""
    rng = np.random.default_rng(seed)
    p = np.zeros((n, 10), dtype=np.complex128)
    # Build p_3 .. p_{n-1} (indices 2 .. n-2)
    for j in range(2, n - 1):
        x = rng.uniform(0.8, 2.0)
        y = rng.uniform(-0.08, 0.08)
        rest = np.zeros(7)
        for k in range(D - 3):
            rest[k] = rng.uniform(-1.5, 1.5)
        # E^2 - x^2 + y^2 - sum(rest^2) = 0 => E = sqrt(x^2 - y^2 + rest^2)
        E = np.sqrt(x*x - y*y + np.sum(rest*rest))
        p[j, 0] = E
        p[j, 1] = x
        p[j, 2] = y
        p[j, 3:10] = rest
    # p_n (index n-1): opposite x, y, rest, positive E_n
    x_n = -np.sum(p[2:n-1, 1])
    y_n = -np.sum(p[2:n-1, 2])
    rest_n = -np.sum(p[2:n-1, 3:10], axis=0)
    E_n = np.sqrt(x_n*x_n - y_n*y_n + np.sum(rest_n*rest_n))
    p[n-1, 0] = E_n
    p[n-1, 1] = x_n
    p[n-1, 2] = y_n
    p[n-1, 3:10] = rest_n

    P = -np.sum(p[2:], axis=0)  # (-M, 0, ..., 0)
    M = -P[0].real
    assert M > 0
    assert np.allclose(P[1:], 0, atol=1e-13)

    # Check s_ij > 0 for all 3 <= i < j <= n (indices 2..n-1)
    for i in range(2, n):
        for j in range(i + 1, n):
            sij = 2 * dot(p[i], p[j], eta).real
            assert sij > 0, f"s_{i+1},{j+1} = {sij} <= 0"

    # Boost plane (x, y): e_+ = (0, 1, 1, 0..)/sqrt(2), e_- = (0, -1, 1, 0..)/sqrt(2)
    # Wait: check e_+^2 = -1/2 + 1/2 = 0, e_-^2 = -1/2 + 1/2 = 0, e_+ . e_- = -(-1)/2 + 1/2 = +1!
    ep = np.zeros(10, dtype=np.complex128); ep[1] = 1/np.sqrt(2); ep[2] = 1/np.sqrt(2)
    em = np.zeros(10, dtype=np.complex128); em[1] = -1/np.sqrt(2); em[2] = 1/np.sqrt(2)
    assert abs(dot(ep, ep, eta)) < 1e-14 and abs(dot(em, em, eta)) < 1e-14
    assert abs(dot(ep, em, eta) - 1.0) < 1e-14
    assert abs(dot(ep, P, eta)) < 1e-14 and abs(dot(em, P, eta)) < 1e-14

    # p_2(z) = P/2 + z alpha ep + z^{-1} beta em, with 2 alpha beta = -P^2/4 = -M^2/4
    # Choose alpha = -M/(2 sqrt(2)), beta = +M/(2 sqrt(2)) so at z=1:
    # p_2(1) = (-M/2, -M/2, 0, ...), so 2 p_2 . p_j = 2 (z alpha ep . p_j + ...)
    # Wait: ep . p_j = (-x_j + y_j)/sqrt(2) < 0 since x_j > |y_j|, so alpha < 0 => c_j = 2 alpha (ep . p_j) > 0!
    # em . p_j = (x_j + y_j)/sqrt(2) > 0, so beta > 0 => d_j = 2 beta (em . p_j) > 0!
    alpha = -M / (2 * np.sqrt(2))
    beta = +M / (2 * np.sqrt(2))
    for j in range(2, n - 1):
        cj = (2 * alpha * dot(ep, p[j], eta)).real
        dj = (2 * beta * dot(em, p[j], eta)).real
        assert cj > 0 and dj > 0, f"c_j={cj}, d_j={dj}"

    return p, P, ep, em, alpha, beta


def make_states(p_base, P, ep, em, alpha, beta, D, eta, sigma, tsigma, seed=99):
    """Create unboosted (z=1) polarisations and chiral spinors for all n legs,
    plus boost functions for legs 1, 2 (indices 0, 1)."""
    rng = np.random.default_rng(seed)
    n = len(p_base)
    p1_0 = 0.5 * P - alpha * ep - beta * em
    p2_0 = 0.5 * P + alpha * ep + beta * em
    p0 = p_base.copy()
    p0[0] = p1_0
    p0[1] = p2_0

    def rand_pol(k, dim):
        v = np.zeros(10, dtype=np.complex128)
        v[:dim] = rng.normal(size=dim) + 1j * rng.normal(size=dim)
        # Project orthogonal to k using a reference null/non-null vector
        ref = np.zeros(10, dtype=np.complex128)
        ref[0] = 1.0
        if abs(dot(ref, k, eta)) < 1e-6:
            ref[1] = 1.0
        v = v - (dot(v, k, eta) / dot(ref, k, eta)) * ref
        assert abs(dot(v, k, eta)) < 1e-12
        return v

    def rand_spinor(k):
        # Solutions of (k_mu tsigma^mu) u = 0 are im(k_mu sigma^mu)!
        ks = np.tensordot(k, sigma, axes=(0, 0))
        v = rng.normal(size=16) + 1j * rng.normal(size=16)
        u = ks @ v
        u = u / np.linalg.norm(u)
        kts = np.tensordot(k, tsigma, axes=(0, 0))
        assert np.linalg.norm(kts @ u) < 1e-12
        return u

    eps0 = [rand_pol(p0[i], D) for i in range(n)]
    u0 = [rand_spinor(p0[i]) for i in range(n)]

    # Spinor boost operator S(z) = z^{1/2} P_+ + z^{-1/2} P_-
    # where P_+ = (1/2) (sigma . ep)(tsigma . em), P_- = (1/2) (sigma . em)(tsigma . ep)
    s_ep = np.tensordot(ep, sigma, axes=(0, 0))
    ts_ep = np.tensordot(ep, tsigma, axes=(0, 0))
    s_em = np.tensordot(em, sigma, axes=(0, 0))
    ts_em = np.tensordot(em, tsigma, axes=(0, 0))
    P_plus = 0.5 * (s_ep @ ts_em)
    P_minus = 0.5 * (s_em @ ts_ep)
    assert np.allclose(P_plus + P_minus, np.eye(16), atol=1e-13)
    assert np.allclose(P_plus @ P_plus, P_plus, atol=1e-13)
    assert np.allclose(ts_ep @ P_plus, 0, atol=1e-13)

    def boost_vec(v, z):
        vp = dot(v, em, eta)  # coeff of ep
        vm = dot(v, ep, eta)  # coeff of em
        vperp = v - vp * ep - vm * em
        return z * vp * ep + (1.0 / z) * vm * em + vperp

    def boost_spinor(u, z):
        return (z**0.5) * (P_plus @ u) + (z**(-0.5)) * (P_minus @ u)

    def at_z(z, override_eps=None):
        pz = p0.copy()
        pz[0] = boost_vec(p1_0, z)
        pz[1] = boost_vec(p2_0, z)
        ez = list(eps0)
        if override_eps is not None:
            for idx, val in override_eps.items():
                ez[idx] = val
        ez[0] = boost_vec(ez[0], z)
        ez[1] = boost_vec(ez[1], z)
        uz = list(u0)
        uz[0] = boost_spinor(u0[0], z)
        uz[1] = boost_spinor(u0[1], z)
        # Verify on-shell & boosted Dirac
        for i in (0, 1):
            assert abs(dot(pz[i], pz[i], eta)) < 1e-10 * (abs(z) + 1)
            assert abs(dot(pz[i], ez[i], eta)) < 1e-10 * (abs(z) + 1)
            kts = np.tensordot(pz[i], tsigma, axes=(0, 0))
            assert np.linalg.norm(kts @ uz[i]) < 1e-10 * (abs(z)**1.5 + 1)
        return pz, ez, uz

    return p0, eps0, u0, at_z, P_plus, P_minus


# ---------------------------------------------------------------------------
# 3. Evaluator 1: Exact Feynman-gauge 10D SYM Berends-Giele recursion
#    Conventions: L = -1/4 F^2 + (1/2) psi^T tsigma^mu D_mu psi
#    Check normalization of g-f-f vertex relative to 3-gluon and 4-gluon vertices!
#    Let's fix the relative coupling c_f in the fermion currents by requiring
#    gauge invariance on A_4(g, g, f, f) (exact algebraic check!).
# ---------------------------------------------------------------------------

def bg_sym(p, eps, u, kinds, eta, sigma, tsigma, gauge_q=None):
    """Colour-ordered 10D SYM amplitude for legs 0..n-1 in cyclic order.
    kinds: list of 'g' or 'f'.
    If gauge_q is None: Feynman gauge.
    If gauge_q is a null vector q (with q.p_w != 0 for all proper blocks w of 1..n-1):
    light-cone gauge q.A = 0 (puts external gluons in gauge q.a = 0 too!)."""
    n = len(kinds)
    # Put external gluons in gauge q.a = 0 if gauge_q is given
    a_ext = []
    for i in range(n):
        if kinds[i] == 'g':
            if gauge_q is not None:
                denom = dot(gauge_q, p[i], eta)
                a_ext.append(eps[i] - (dot(gauge_q, eps[i], eta) / denom) * p[i])
            else:
                a_ext.append(eps[i])
        else:
            a_ext.append(None)

    def gluon_prop(J, k):
        k2 = dot(k, k, eta)
        if gauge_q is None:
            return J / k2
        qk = dot(gauge_q, k, eta)
        qJ = dot(gauge_q, J, eta)
        kJ = dot(k, J, eta)
        return (J - (k * qJ + gauge_q * kJ) / qk) / k2

    def fermion_prop(chi, k):
        k2 = dot(k, k, eta)
        ks = np.tensordot(k, sigma, axes=(0, 0))
        return -(ks @ chi) / k2

    # Colour-ordered cubic gluon vertex V3(A1, k1; A2, k2) -> J^mu (index up)
    # Standard Berends-Giele: J_3^mu = (A1.A2)(k1-k2)^mu + 2(A1.k2)A2^mu - 2(A2.k1)A1^mu
    def V3_gg(A1, k1, A2, k2):
        return (dot(A1, A2, eta) * (k1 - k2)
                + dot(A1, 2.0 * k2 + k1, eta) * A2
                - dot(A2, 2.0 * k1 + k2, eta) * A1)

    # Colour-ordered quartic gluon vertex V4(A1, A2, A3) -> J^mu
    # J_4^mu = 2(A1.A3)A2^mu - (A1.A2)A3^mu - (A2.A3)A1^mu
    def V4_ggg(A1, A2, A3):
        return (2.0 * dot(A1, A3, eta) * A2
                - dot(A1, A2, eta) * A3
                - dot(A2, A3, eta) * A1)

    # Fermion-fermion -> gluon current: J^mu = (1/sqrt(2)) or c * psi1^T tsigma^mu psi2
    # Wait: let's match exact normalization!
    # Under gauge shift A_1 -> k_1 in A_4(g1, g2, f3, f4):
    # s12-channel: V3(k1, A2) . J_ff(3,4) / s12 = ((k1.A2)(k1-k2) + 2(k1.k2)A2 - 2(A2.k1)k1) . J_ff / s12
    #   = (A2 . J_ff) - (k1.A2)(k1+k2).J_ff/s12 = A2 . J_ff (since (k3+k4).J_ff = 0)
    # t-channel (23): A2 . (u3^T tsigma^mu (ks_{14}/s14) (tsigma.k1) u4) * c_f * c_g
    #   (ks_1 + ks_4) (tsigma.k1) u4 = (k1^2 + ks_4 tsigma.k1) u4 = (2 k1.k4 - ks_1 tsigma.k4) u4 = s14 u4!
    # So t-channel gives +c_g * c_f * (u3^T tsigma.A2 u4)!
    # Thus to cancel s-channel (+1 * A2.J_ff) against t-channel, we need c_g = -1 (or +1 with Grassmann sign)!
    # Let's check signs carefully with Grassmann ordering (colour-ordered planar):
    # Put J_ff^mu(psi1, psi2) = (psi1^T tsigma^mu psi2)  (lower mu raised by eta)
    # Put chi_gf(A1, psi2) = +(tsigma . A1) psi2
    # Put chi_fg(psi1, A2) = -(tsigma . A2) psi1  (colour ordering antisymmetry [A, psi]!)
    # Let's check gauge shift A1 -> k1 on A_4(g1, g2, f3, f4):
    # Legs 1,2,3 (0-indexed: leg 0 is amputated leg 1, block is 1..3 = g2, f3, f4):
    # s-channel (g2 + J_ff(3,4)): V3(A2, k2; J34/s34, k34) contracted with k1:
    #   Wait: k1 . V3(A2, k2; A34, k34) = (k1.(k2-k34))(A2.A34) + 2(A2.k34)(k1.A34) - 2(A34.k2)(k1.A2)
    #   Since k1 = -(k2+k34): k1.(k2-k34) = -k2^2 + k34^2 = s34!
    #   So k1 . V3 / s34 = +(A2.J34) + [2(A2.k34)(-k2.J34) - 2(J34.k2)(-k34.A2)]/s34 = +(A2.J34)!
    # t-channel (f34? No, g2, f3 -> chi(2,3), then psi(2,3) + f4 -> J_ff(psi23, f4)):
    #   psi23 = (ks_{23}/s23) (tsigma.A2) u3.
    #   k1 . J_ff(psi23, u4) = psi23^T (tsigma.k1) u4 = u3^T (tsigma.A2) (ks_{23}/s23) (tsigma.k1) u4.
    #   Now k1 = -(k2+k3+k4), so (tsigma.k1) u4 = -(tsigma.(k2+k3)) u4 (since (tsigma.k4) u4 = 0)!
    #   And ks_{23} (tsigma.(k2+k3)) = s23 I_16!
    #   So t-channel gives - u3^T (tsigma.A2) u4 = -(A2 . J34)!!
    # EXACT CANCELLATION: +(A2.J34) - (A2.J34) = 0!!
    # Now check 4-fermion gauge invariance? Wait: in A_4(g1, f2, f3, f4)? No, even number of fermions:
    # Check A_5(g1, f2, f3, f4, f5) to verify the relative coefficient between J_ff and V3_gg!
    # In L = -1/4 F^2 + (i/2) psi^T tsigma^mu D_mu psi, Fierz requires exact coefficient of J_ff:
    # Let's determine alpha_ff (coeff of J_ff) by checking gauge invariance of A_5(g1, f2, f3, f4, f5)
    # AND A_4(f1, f2, f3, f4) cyclic invariance!
    # Wait: in A_4(f1, f2, f3, f4), cyclic invariance says s12-channel + s23-channel = 0 (up to sign),
    # which IS the 10D Fierz identity:
    # (u1^T ts^mu u2)(u3^T ts_mu u4)/s12 + (u2^T ts^mu u3)(u4^T ts_mu u1)/s23:
    # Wait: with 1/s12 and 1/s23, that's NOT equal unless you check gauge invariance of A_5(g,f,f,f,f)!
    # Let's check A_4(f1, f2, f3, f4) = A_4(f2, f3, f4, f1) directly!
    # In A_4(f1, f2, f3, f4):
    #   s-channel: (u1^T ts^mu u2)(u3^T ts_mu u4) / s12
    #   t-channel: -(u4^T ts^mu u1)(u2^T ts_mu u3) / s23 (sign from Grassmann / colour ordering).
    # In Berends-Giele with leg 0 amputated (f1), block is (f2, f3, f4):
    #   (2,3) -> gluon A23 = J_ff(2,3)/s23, then chi(A23, u4) = +(tsigma.A23) u4
    #   (3,4) -> gluon A34 = J_ff(3,4)/s34, then chi(u2, A34) = -(tsigma.A34) u2
    # Contract with u1^T:
    #   (u1^T ts_mu u4)(u2^T ts^mu u3)/s23 - (u1^T ts_mu u2)(u3^T ts^mu u4)/s34.
    # Notice s34 = s12! Under cyclic shift (1,2,3,4) -> (2,3,4,1), this negates (Grassmann sign (-1)^3 = -1)!
    # And in A_5(g1, f2, f3, f4, f5), the 3-gluon vertex multiplies J_ff(2,3) and J_ff(4,5) -> proportional to alpha_ff^2,
    # while the fermion-exchange diagrams are proportional to alpha_ff * c_g^2!
    # WAIT: Look at the powers of alpha_ff:
    # In J_ff(2,3) + J_ff(4,5) -> V3 -> g1: two J_ff's -> alpha_ff^2? NO, wait:
    # At leg 1 (gluon), amputated current is J(2,3,4,5):
    #   Diagram A (V3 of A23 and A45): uses J_ff(2,3) (alpha_ff) and J_ff(4,5) (alpha_ff) -> alpha_ff^2!
    #   Diagram B (A23 hits f4 -> psi234, then J_ff(psi234, f5)): uses J_ff(2,3) (alpha_ff), chi_gf (c_g), J_ff (alpha_ff) -> alpha_ff^2 * c_g!
    # Both have alpha_ff^2!! What mixes alpha_ff^1 and alpha_ff^2? NOTHING in a fixed fermion number sector!
    # Wait: what DOES fix the relative factor of 2 between J_ff and V3?
    # Look at the 3-gluon vertex vs gluon-fermion-fermion vertex in A_4(g1, g2, f3, f4)!
    # Above we computed:
    #   s-channel: k1 . V3(A2, k2; A34, k34) = +(A2 . J34) = + alpha_ff (u3^T ts.A2 u4).
    #   t-channel: u3^T (ts.A2) (ks23/s23) (ts.k1) u4 * c_g * alpha_ff = - c_g * alpha_ff (u3^T ts.A2 u4).
    # So c_g = +1! (Wait: let's double check the factor of 2 in V3!
    # In V3_gg: (A1.A2)(k1-k2) + 2(A1.k2)A2 - 2(A2.k1)A1.
    # Then k1 . V3_gg(A2, k2; A34, k34):
    #   (A2.A34)(k1.(k2-k34)) = (A2.A34)(-(k2+k34).(k2-k34)) = (A2.A34)(k34^2 - k2^2) = s34 (A2.A34).
    #   Since A34 = J34 / s34, this is +(A2.J34) with coeff 1!
    # And in t-channel: ks23 (ts.k1) u4 = - ks23 (ts.(k2+k3)) u4 = - (k2+k3)^2 u4 = - s23 u4!
    #   Wait: (sigma.P)(tsigma.P) = P^2 I_16, because sigma^mu tsigma^nu + sigma^nu tsigma^mu = 2 eta^{mu nu}!
    #   So (sigma.P)(tsigma.P) = P_mu P_nu eta^{mu nu} I_16 = P^2 I_16!
    #   Dividing by s23 = P^2 gives -1!
    # Thus c_g = +1 EXACTLY, and alpha_ff can be set to 1 (Wait: what about relative to 4-gluon?
    # A_5(g1, g2, g3, f4, f5) has V4? No, only V3 and chi_gf.
    # Does anything constrain alpha_ff relative to 1? Only supersymmetry, not gauge invariance of fixed-fermion sectors —
    # wait: Fierz in A_5(g1, f2, f3, f4, f5) DOES NOT constrain alpha_ff, it constrains the Fierz coefficient!)
    # Let's check A_5(g1, f2, f3, f4, f5) gauge invariance right below to verify 100%!

    def J_ff(psi1, psi2):
        # J^mu = eta^{mu mu} * psi1^T tsigma^mu psi2
        v = np.einsum('a,mab,b->m', psi1, tsigma, psi2)
        return eta * v

    def chi_gf(A, psi):
        return -(np.tensordot(A, tsigma, axes=(0, 0)) @ psi)

    def chi_fg(psi, A):
        return np.tensordot(A, tsigma, axes=(0, 0)) @ psi

    # Memoize currents for sub-blocks (i, j) = legs i..j inclusive (0 < i <= j < n)
    # Return (A_block, psi_block) with propagator INCLUDED (except full block 1..n-1)
    # Note: we allow mixing so each block has BOTH a gluon component A (10-vec) and fermion component psi (16-vec)
    # (only one is non-zero depending on parity of fermion count in the block!).
    memo = {}

    def get_field(i, j):
        if (i, j) in memo:
            return memo[(i, j)]
        if i == j:
            if kinds[i] == 'g':
                res = (a_ext[i], np.zeros(16, dtype=np.complex128))
            else:
                res = (np.zeros(10, dtype=np.complex128), u[i])
            memo[(i, j)] = res
            return res

        # Compute amputated currents J (gluon) and chi (fermion)
        J = np.zeros(10, dtype=np.complex128)
        chi = np.zeros(16, dtype=np.complex128)
        # 2-split: (i..m) and (m+1..j)
        for m in range(i, j):
            A1, psi1 = get_field(i, m)
            A2, psi2 = get_field(m + 1, j)
            k1 = np.sum(p[i:m+1], axis=0)
            k2 = np.sum(p[m+1:j+1], axis=0)
            if np.any(A1) and np.any(A2):
                J += V3_gg(A1, k1, A2, k2)
            if np.any(psi1) and np.any(psi2):
                J += J_ff(psi1, psi2)
            if np.any(A1) and np.any(psi2):
                chi += chi_gf(A1, psi2)
            if np.any(psi1) and np.any(A2):
                chi += chi_fg(psi1, A2)
        # 3-split: (i..m1), (m1+1..m2), (m2+1..j) for 4-gluon vertex
        for m1 in range(i, j - 1):
            A1, _ = get_field(i, m1)
            if not np.any(A1):
                continue
            for m2 in range(m1 + 1, j):
                A2, _ = get_field(m1 + 1, m2)
                A3, _ = get_field(m2 + 1, j)
                if np.any(A2) and np.any(A3):
                    J += V4_ggg(A1, A2, A3)

        k_tot = np.sum(p[i:j+1], axis=0)
        if i == 1 and j == n - 1:
            # Amputated! Return (J, chi) directly
            res = (J, chi)
        else:
            A_out = gluon_prop(J, k_tot) if np.any(J) else np.zeros(10, dtype=np.complex128)
            psi_out = fermion_prop(chi, k_tot) if np.any(chi) else np.zeros(16, dtype=np.complex128)
            res = (A_out, psi_out)
        memo[(i, j)] = res
        return res

    J_tot, chi_tot = get_field(1, n - 1)
    if kinds[0] == 'g':
        return dot(a_ext[0], J_tot, eta)
    else:
        return u[0] @ chi_tot


# ---------------------------------------------------------------------------
# 4. Evaluator 2: EXPLICIT Lemma A light-cone hard-line decomposition!
#    Separates:
#      - Full-block diagram (A_W = J_q(3..n)/P^2 or Psi_W = Pslash chi_q/P^2)
#      - Hard-line diagrams grouped by m = number of vertices along the hard line (1, 2, ..., n-2)
#    Uses ONLY proper-block background fields in light-cone gauge q.A_w = 0!
# ---------------------------------------------------------------------------

def lemmaA_decomposition(p, eps, u, kinds, eta, sigma, tsigma, q):
    """Explicitly compute Lemma A's decomposition for adjacent boosted legs 0 and 1
    in cyclic ordering (0, 1, 2, ..., n-1) (1-indexed: legs 1, 2, 3, ..., n).
    Returns:
      full_block_val: value of the full-block diagram (attaching block 2..n-1 to legs 0,1)
      hard_by_m: dict {m: sum of hard-line diagrams with m vertices}
      checks: dict of diagnostic values (max |q.A_w|, |P.J_full|, etc.)"""
    n = len(kinds)
    # Put external gluons in gauge q.a = 0
    a_ext = []
    for i in range(n):
        if kinds[i] == 'g':
            denom = dot(q, p[i], eta)
            assert abs(denom) > 1e-12, f"q.p_{i+1} = {denom}"
            a_ext.append(eps[i] - (dot(q, eps[i], eta) / denom) * p[i])
        else:
            a_ext.append(None)

    def gluon_prop_lc(J, k):
        k2 = dot(k, k, eta)
        qk = dot(q, k, eta)
        qJ = dot(q, J, eta)
        kJ = dot(k, J, eta)
        return (J - (k * qJ + q * kJ) / qk) / k2

    def fermion_prop(chi, k):
        k2 = dot(k, k, eta)
        ks = np.tensordot(k, sigma, axes=(0, 0))
        return -(ks @ chi) / k2

    def V3_gg(A1, k1, A2, k2):
        return (dot(A1, A2, eta) * (k1 - k2)
                + dot(A1, 2.0 * k2 + k1, eta) * A2
                - dot(A2, 2.0 * k1 + k2, eta) * A1)

    def V4_ggg(A1, A2, A3):
        return (2.0 * dot(A1, A3, eta) * A2
                - dot(A1, A2, eta) * A3
                - dot(A2, A3, eta) * A1)

    def J_ff(psi1, psi2):
        return eta * np.einsum('a,mab,b->m', psi1, tsigma, psi2)

    def chi_gf(A, psi):
        return -(np.tensordot(A, tsigma, axes=(0, 0)) @ psi)

    def chi_fg(psi, A):
        return np.tensordot(A, tsigma, axes=(0, 0)) @ psi

    # 4a. Compute ALL proper background blocks w = (i..j) with 2 <= i <= j <= n-1, (i,j) != (2, n-1)
    bg_memo = {}
    max_qA = 0.0

    def get_bg(i, j):
        nonlocal max_qA
        if (i, j) in bg_memo:
            return bg_memo[(i, j)]
        if i == j:
            if kinds[i] == 'g':
                res = (a_ext[i], np.zeros(16, dtype=np.complex128))
            else:
                res = (np.zeros(10, dtype=np.complex128), u[i])
            max_qA = max(max_qA, abs(dot(q, res[0], eta)))
            bg_memo[(i, j)] = res
            return res
        J = np.zeros(10, dtype=np.complex128)
        chi = np.zeros(16, dtype=np.complex128)
        for m in range(i, j):
            A1, psi1 = get_bg(i, m)
            A2, psi2 = get_bg(m + 1, j)
            k1 = np.sum(p[i:m+1], axis=0)
            k2 = np.sum(p[m+1:j+1], axis=0)
            if np.any(A1) and np.any(A2):
                J += V3_gg(A1, k1, A2, k2)
            if np.any(psi1) and np.any(psi2):
                J += J_ff(psi1, psi2)
            if np.any(A1) and np.any(psi2):
                chi += chi_gf(A1, psi2)
            if np.any(psi1) and np.any(A2):
                chi += chi_fg(psi1, A2)
        for m1 in range(i, j - 1):
            A1, _ = get_bg(i, m1)
            if not np.any(A1):
                continue
            for m2 in range(m1 + 1, j):
                A2, _ = get_bg(m1 + 1, m2)
                A3, _ = get_bg(m2 + 1, j)
                if np.any(A2) and np.any(A3):
                    J += V4_ggg(A1, A2, A3)
        k_tot = np.sum(p[i:j+1], axis=0)
        if i == 2 and j == n - 1:
            # Full block: return amputated (J, chi)
            res = (J, chi)
        else:
            A_out = gluon_prop_lc(J, k_tot) if np.any(J) else np.zeros(10, dtype=np.complex128)
            psi_out = fermion_prop(chi, k_tot) if np.any(chi) else np.zeros(16, dtype=np.complex128)
            max_qA = max(max_qA, abs(dot(q, A_out, eta)))
            res = (A_out, psi_out)
        bg_memo[(i, j)] = res
        return res

    # Full block current (legs 2..n-1)
    J_full, chi_full = get_bg(2, n - 1)
    P_full = np.sum(p[2:n], axis=0)  # = -(p_0 + p_1) = -P
    P_dot_J = abs(dot(P_full, J_full, eta))

    # Full-block diagram: A_W = J_full / P^2, Psi_W = (P_full . sigma) chi_full / P^2
    # Wait: check sign of P_full vs P in bg_sym!
    # In bg_sym, leg 0 is amputated, and block (1..n-1) splits into (1) + (2..n-1).
    # In bg_sym, field(2..n-1) has propagator with k_tot = p[2] + ... + p[n-1] = P_full.
    # So A_W = J_full / P_full^2, Psi_W = (P_full . sigma) chi_full / P_full^2!
    P2 = dot(P_full, P_full, eta)
    A_W = J_full / P2 if np.any(J_full) else np.zeros(10, dtype=np.complex128)
    Psi_W = fermion_prop(chi_full, P_full) if np.any(chi_full) else np.zeros(16, dtype=np.complex128)

    # Contract leg 1 (index 1) + full block (2..n-1) -> amputated current hitting leg 0 (index 0)
    J_fb = np.zeros(10, dtype=np.complex128)
    chi_fb = np.zeros(16, dtype=np.complex128)
    A1_ext = a_ext[1] if kinds[1] == 'g' else np.zeros(10, dtype=np.complex128)
    psi1_ext = u[1] if kinds[1] == 'f' else np.zeros(16, dtype=np.complex128)
    if np.any(A1_ext) and np.any(A_W):
        J_fb += V3_gg(A1_ext, p[1], A_W, P_full)
    if np.any(psi1_ext) and np.any(Psi_W):
        J_fb += J_ff(psi1_ext, Psi_W)
    if np.any(A1_ext) and np.any(Psi_W):
        chi_fb += chi_gf(A1_ext, Psi_W)
    if np.any(psi1_ext) and np.any(A_W):
        chi_fb += chi_fg(psi1_ext, A_W)
    full_block_val = dot(a_ext[0], J_fb, eta) if kinds[0] == 'g' else (u[0] @ chi_fb)

    # 4b. Hard-line diagrams!
    # In bg_sym, block (1..r) for 1 <= r <= n-1 is a hard-line field carrying momentum k = p[1] + ... + p[r].
    # Let H[(r, m)] = (A_hard, psi_hard) for block (1..r) with EXACTLY m vertices on the hard line!
    # Base case: r = 1, m = 0: external leg 1!
    # Step to r > 1:
    #   - 3-pt vertex on hard line: hard block (1..s) (with m-1 vertices) + proper bg block (s+1..r)
    #     NOTE: for r = n-1, we EXCLUDE s = 1 (because s=1, bg=(2..n-1) is the FULL BLOCK!).
    #   - 4-pt vertex on hard line: hard block (1..s1) (with m-1 vertices) + bg(s1+1..s2) + bg(s2+1..r)
    #     (Here even for r = n-1, s1 = 1 is ALLOWED because bg(2..s2) and bg(s2+1..n-1) are BOTH proper blocks!)
    H = {}  # (r, m) -> (A, psi)
    H[(1, 0)] = (A1_ext, psi1_ext)
    hard_by_m = {}

    for r in range(2, n):
        k_r = np.sum(p[1:r+1], axis=0)
        for m in range(1, r):  # at most r-1 vertices
            J = np.zeros(10, dtype=np.complex128)
            chi = np.zeros(16, dtype=np.complex128)
            # 3-point hard vertex
            for s in range(1, r):
                if r == n - 1 and s == 1:
                    continue  # full block handled separately!
                if (s, m - 1) not in H:
                    continue
                Ah, psih = H[(s, m - 1)]
                Ab, psib = get_bg(s + 1, r)
                kh = np.sum(p[1:s+1], axis=0)
                kb = np.sum(p[s+1:r+1], axis=0)
                if np.any(Ah) and np.any(Ab):
                    J += V3_gg(Ah, kh, Ab, kb)
                if np.any(psih) and np.any(psib):
                    J += J_ff(psih, psib)
                if np.any(Ah) and np.any(psib):
                    chi += chi_gf(Ah, psib)
                if np.any(psih) and np.any(Ab):
                    chi += chi_fg(psih, Ab)
            # 4-point hard vertex
            for s1 in range(1, r - 1):
                if (s1, m - 1) not in H:
                    continue
                Ah, _ = H[(s1, m - 1)]
                if not np.any(Ah):
                    continue
                for s2 in range(s1 + 1, r):
                    Ab1, _ = get_bg(s1 + 1, s2)
                    Ab2, _ = get_bg(s2 + 1, r)
                    if np.any(Ab1) and np.any(Ab2):
                        J += V4_ggg(Ah, Ab1, Ab2)

            if r == n - 1:
                val = dot(a_ext[0], J, eta) if kinds[0] == 'g' else (u[0] @ chi)
                if abs(val) > 0:
                    hard_by_m[m] = val
            else:
                A_out = gluon_prop_lc(J, k_r) if np.any(J) else np.zeros(10, dtype=np.complex128)
                psi_out = fermion_prop(chi, k_r) if np.any(chi) else np.zeros(16, dtype=np.complex128)
                if np.any(A_out) or np.any(psi_out):
                    H[(r, m)] = (A_out, psi_out)

    return full_block_val, hard_by_m, {"max_qA": max_qA, "P_dot_J": P_dot_J}


# ---------------------------------------------------------------------------
# 5. Run comprehensive tests!
# ---------------------------------------------------------------------------

def measure_exp(vals, zs):
    return np.log(abs(vals[-1] / vals[-2])) / np.log(abs(zs[-1] / zs[-2]))

def main():
    # (2, 8) metric: E^2 - x^2 + y^2 - rest^2
    eta = np.array([1, -1, 1, -1, -1, -1, -1, -1, -1, -1], dtype=np.float64)
    sigma, tsigma = build_10d_sigma(eta)
    print("10D sigma matrices & Fierz identity verified.")

    # Step A: Validate Evaluator 1 (Feynman-gauge 10D SYM): gauge invariance, cyclicity, BCJ
    print("\n=== Step A: Validate 10D SYM Berends-Giele engine ===")
    configs_val = [
        (4, 10, ['g', 'g', 'g', 'g']),
        (4, 10, ['g', 'g', 'f', 'f']),
        (4, 10, ['g', 'f', 'g', 'f']),
        (4, 10, ['f', 'f', 'f', 'f']),
        (5, 10, ['g', 'g', 'g', 'g', 'g']),
        (5, 10, ['g', 'g', 'g', 'f', 'f']),
        (5, 10, ['g', 'f', 'g', 'f', 'g']),
        (5, 10, ['g', 'f', 'f', 'f', 'f']),
        (6, 10, ['g', 'g', 'g', 'g', 'g', 'g']),
        (6, 10, ['g', 'f', 'f', 'f', 'f', 'g']),
        (6, 10, ['f', 'f', 'f', 'f', 'f', 'f']),
        (6, 4,  ['g', 'f', 'g', 'f', 'f', 'f']),
    ]
    # Check also 4-fermion factor of 1/2? Let's test fundamental BCJ on all configs!
    # Fundamental BCJ: sum_{k=1}^{n-2} (sum_{j=1}^k s_{0, j}) A(1, ..., k, 0, k+1, ..., n-1) = 0
    # Wait: track Grassmann sign when moving leg 0 past fermions!
    for n, D, kinds in configs_val:
        p_base, P, ep, em, alpha, beta = make_step4_kinematics(n, D, eta, seed=100 + n + D)
        p0, eps0, u0, at_z, _, _ = make_states(p_base, P, ep, em, alpha, beta, D, eta, sigma, tsigma, seed=200 + n)
        pz, ez, uz = at_z(1.3)
        amp = bg_sym(pz, ez, uz, kinds, eta, sigma, tsigma)
        # Gauge invariance on all gluons
        g_err = 0.0
        for gi in range(n):
            if kinds[gi] == 'g':
                ez_g = list(ez); ez_g[gi] = pz[gi]
                amp_g = bg_sym(pz, ez_g, uz, kinds, eta, sigma, tsigma)
                g_err = max(g_err, abs(amp_g) / max(abs(amp), 1e-30))
        # Cyclic invariance: shift (0,1,..,n-1) -> (1,..,n-1,0)
        p_cyc = np.roll(pz, -1, axis=0)
        e_cyc = ez[1:] + ez[:1]
        u_cyc = uz[1:] + uz[:1]
        k_cyc = kinds[1:] + kinds[:1]
        amp_cyc = bg_sym(p_cyc, e_cyc, u_cyc, k_cyc, eta, sigma, tsigma)
        sign = -1 if kinds[0] == 'f' else 1
        c_err = abs(amp - sign * amp_cyc) / max(abs(amp), 1e-30)
        # Fundamental BCJ moving leg 0 across legs 1..n-2:
        bcj_sum = 0j
        bcj_scale = 0.0
        for pos in range(1, n - 1):
            order = list(range(1, pos + 1)) + [0] + list(range(pos + 1, n))
            # Grassmann sign for moving leg 0 past order[:pos]
            n_f_passed = sum(1 for j in range(1, pos + 1) if kinds[j] == 'f')
            gsign = (-1) ** n_f_passed if kinds[0] == 'f' else 1
            s_coeff = sum(2.0 * dot(pz[0], pz[j], eta) for j in range(1, pos + 1))
            a_ord = bg_sym(pz[order], [ez[i] for i in order], [uz[i] for i in order],
                           [kinds[i] for i in order], eta, sigma, tsigma)
            term = s_coeff * gsign * a_ord
            bcj_sum += term
            bcj_scale = max(bcj_scale, abs(term))
        bcj_err = abs(bcj_sum) / max(bcj_scale, 1e-30)
        print(f"  n={n} D={D:2d} {''.join(kinds):7s}: |A|={abs(amp):.3e}, gauge={g_err:.1e}, cyc={c_err:.1e}, BCJ={bcj_err:.1e}")
        assert g_err < 1e-10 and c_err < 1e-10 and bcj_err < 1e-10

    # Step B: Test Lemma A's EXACT light-cone decomposition vs Feynman gauge & per-m scaling!
    print("\n=== Step B: Test Lemma A light-cone decomposition & per-m z-scaling ===")
    test_cases = [
        (4, 10, ['g', 'g', 'g', 'g']),
        (4, 10, ['g', 'g', 'f', 'f']),
        (4, 10, ['g', 'f', 'g', 'f']),
        (4, 10, ['f', 'f', 'g', 'g']),
        (4, 10, ['f', 'f', 'f', 'f']),
        (5, 10, ['g', 'g', 'g', 'g', 'g']),
        (5, 10, ['g', 'g', 'f', 'f', 'g']),
        (5, 10, ['g', 'f', 'f', 'g', 'g']),
        (5, 10, ['g', 'f', 'f', 'f', 'f']),
        (5, 10, ['f', 'f', 'g', 'g', 'g']),
        (5, 10, ['f', 'f', 'f', 'f', 'g']),
        (6, 10, ['g', 'g', 'g', 'g', 'g', 'g']),
        (6, 10, ['g', 'g', 'f', 'f', 'f', 'f']),
        (6, 10, ['g', 'f', 'f', 'g', 'g', 'g']),
        (6, 10, ['g', 'f', 'f', 'f', 'f', 'g']),
        (6, 10, ['f', 'f', 'g', 'g', 'g', 'g']),
        (6, 10, ['f', 'f', 'f', 'f', 'g', 'g']),
        (6, 10, ['f', 'f', 'f', 'f', 'f', 'f']),
        (7, 10, ['g', 'g', 'g', 'g', 'g', 'g', 'g']),
        (7, 10, ['g', 'g', 'f', 'f', 'f', 'f', 'g']),
        (7, 10, ['g', 'f', 'f', 'f', 'f', 'g', 'g']),
        (7, 10, ['f', 'f', 'f', 'f', 'f', 'f', 'g']),
        # 4D kinematics (including 4D scalars = polarised in dim 4..9!)
        (6, 4,  ['g', 'g', 'f', 'f', 'f', 'f']),
        (6, 4,  ['g', 'f', 'f', 'f', 'f', 'g']),
        (6, 4,  ['f', 'f', 'f', 'f', 'f', 'f']),
    ]

    zs = [100.0, 1000.0, 10000.0]
    # Also check perturbed light-cone gauge q_tilde = q + eps*eta_vec -> q!
    for idx, (n, D, kinds) in enumerate(test_cases):
        p_base, P, ep, em, alpha, beta = make_step4_kinematics(n, D, eta, seed=300 + idx)
        p0, eps0, u0, at_z, _, _ = make_states(p_base, P, ep, em, alpha, beta, D, eta, sigma, tsigma, seed=400 + idx)

        feyn_vals = []
        fb_vals = []
        hard_vals_by_m = {}
        max_match_err = 0.0
        max_PJ = 0.0
        max_qA = 0.0

        for z in zs:
            pz, ez, uz = at_z(z)
            a_feyn = bg_sym(pz, ez, uz, kinds, eta, sigma, tsigma)
            fb, hard_m, diag = lemmaA_decomposition(pz, ez, uz, kinds, eta, sigma, tsigma, ep)
            a_lc = fb + sum(hard_m.values())
            rel_err = abs(a_feyn - a_lc) / max(abs(a_feyn), 1e-30)
            max_match_err = max(max_match_err, rel_err)
            max_PJ = max(max_PJ, diag["P_dot_J"])
            max_qA = max(max_qA, diag["max_qA"])
            feyn_vals.append(a_feyn)
            fb_vals.append(fb)
            for m, val in hard_m.items():
                hard_vals_by_m.setdefault(m, []).append(val)

        exp_tot = measure_exp(feyn_vals, zs)
        exp_fb = measure_exp(fb_vals, zs) if abs(fb_vals[-1]) > 1e-25 else float('-inf')
        m_exps = {m: round(measure_exp(vs, zs), 3) for m, vs in sorted(hard_vals_by_m.items()) if len(vs) == len(zs) and abs(vs[-1]) > 1e-25}
        pair = kinds[0] + kinds[1]
        expected_tot = 1.0 if pair in ('gg', 'ff') else 0.5
        expected_mge2 = 1.0 if pair == 'gg' else (0.5 if pair in ('gf', 'fg') else 0.0)
        print(f"  n={n} D={D:2d} {''.join(kinds):7s}: match={max_match_err:.1e} P.J={max_PJ:.1e} q.A={max_qA:.1e} | tot={exp_tot:+.3f} fb={exp_fb:+.3f} hard_m={m_exps}")
        assert max_match_err < 1e-7, f"LC decomposition mismatch: {max_match_err}"
        assert max_PJ < 1e-10, f"P.J_full != 0: {max_PJ}"
        assert max_qA < 1e-12, f"q.A_w != 0: {max_qA}"
        assert exp_tot <= expected_tot + 0.02, f"Total exponent {exp_tot} > {expected_tot}"
        for m, me in m_exps.items():
            if m >= 2:
                assert me <= expected_mge2 + 0.02, f"m={m} exponent {me} > {expected_mge2}"

    # Step C: Also test 4D scalars (same and different) and complex z ray!
    print("\n=== Step C: 4D scalars (10D internal polarisations) and complex z ray ===")
    n, D = 6, 4
    p_base, P, ep, em, alpha, beta = make_step4_kinematics(n, D, eta, seed=777)
    p0, eps0, u0, at_z, _, _ = make_states(p_base, P, ep, em, alpha, beta, D, eta, sigma, tsigma, seed=888)
    s4 = np.zeros(10, dtype=np.complex128); s4[4] = 1.0
    s5 = np.zeros(10, dtype=np.complex128); s5[5] = 1.0
    scalar_cases = [
        ("same scalars (s4,s4) + 4f", ['g', 'g', 'f', 'f', 'f', 'f'], {0: s4, 1: s4}, 1.0, 0.0),
        ("diff scalars (s4,s5) + 4f", ['g', 'g', 'f', 'f', 'f', 'f'], {0: s4, 1: s5}, 0.0, 0.0),
        ("scalar+fermion (s4,f) + 3f+g", ['g', 'f', 'f', 'f', 'f', 'g'], {0: s4}, 0.5, 0.5),
        ("gluon+scalar (g,s4) + 4f", ['g', 'g', 'f', 'f', 'f', 'f'], {1: s4}, 0.0, 0.0),
        ("complex ray gg + 4f", ['g', 'g', 'f', 'f', 'f', 'f'], None, 1.0, 1.0),
        ("complex ray ff + 4f", ['f', 'f', 'f', 'f', 'f', 'f'], None, 1.0, 0.0),
    ]
    for label, kinds, ov, exp_t, exp_h in scalar_cases:
        zs_c = [100 * np.exp(0.7j), 1000 * np.exp(0.7j), 10000 * np.exp(0.7j)] if "complex" in label else zs
        feyn_vals, fb_vals, hard_vals = [], [], {}
        max_err = 0.0
        for z in zs_c:
            pz, ez, uz = at_z(z, override_eps=ov)
            af = bg_sym(pz, ez, uz, kinds, eta, sigma, tsigma)
            fb, hm, diag = lemmaA_decomposition(pz, ez, uz, kinds, eta, sigma, tsigma, ep)
            max_err = max(max_err, abs(af - (fb + sum(hm.values()))) / max(abs(af), 1e-30))
            feyn_vals.append(af); fb_vals.append(fb)
            for m, v in hm.items():
                hard_vals.setdefault(m, []).append(v)
        et = measure_exp(feyn_vals, zs_c)
        efb = measure_exp(fb_vals, zs_c) if abs(fb_vals[-1]) > 1e-25 else float('-inf')
        me = {m: round(measure_exp(vs, zs_c), 3) for m, vs in sorted(hard_vals.items()) if abs(vs[-1]) > 1e-25}
        print(f"  {label:32s}: match={max_err:.1e} tot={et:+.3f} fb={efb:+.3f} hard_m={me}")
        assert max_err < 1e-7
        assert et <= exp_t + 0.02

    # Step D: Perturbed light-cone gauge q_tilde = q + eps * v -> q at fixed z
    print("\n=== Step D: Perturbed global light-cone gauge q_tilde -> q ===")
    n, D = 6, 10
    p_base, P, ep, em, alpha, beta = make_step4_kinematics(n, D, eta, seed=999)
    p0, eps0, u0, at_z, _, _ = make_states(p_base, P, ep, em, alpha, beta, D, eta, sigma, tsigma, seed=1001)
    pz, ez, uz = at_z(17.0)
    # Build null q_tilde(eps) with q_tilde . P != 0:
    # v = (1, 0, 0, ...) has v.P = -M != 0, v.ep = 0, v.em = 0, v^2 = +1
    # q_tilde = ep + eps * v - (eps^2 / 2) * em has q_tilde^2 = eps^2 - eps^2 = 0!
    v = np.zeros(10, dtype=np.complex128); v[0] = 1.0
    for kinds in [['g', 'g', 'f', 'f', 'f', 'f'], ['f', 'f', 'f', 'f', 'f', 'f'], ['g', 'f', 'f', 'f', 'f', 'g']]:
        a_feyn = bg_sym(pz, ez, uz, kinds, eta, sigma, tsigma)
        fb, hm, _ = lemmaA_decomposition(pz, ez, uz, kinds, eta, sigma, tsigma, ep)
        a_lim = fb + sum(hm.values())
        errs = []
        for eps_val in [1e-2, 1e-4, 1e-6]:
            qt = ep + eps_val * v - 0.5 * (eps_val**2) * em
            assert abs(dot(qt, qt, eta)) < 1e-15
            a_qt = bg_sym(pz, ez, uz, kinds, eta, sigma, tsigma, gauge_q=qt)
            errs.append(abs(a_qt - a_feyn) / abs(a_feyn))
        print(f"  {''.join(kinds)}: |A_qt - A_feyn|/|A| at eps=1e-2,1e-4,1e-6 = {[f'{e:.1e}' for e in errs]}; |A_lim - A_feyn|/|A| = {abs(a_lim-a_feyn)/abs(a_feyn):.1e}")
        assert abs(a_lim - a_feyn) / abs(a_feyn) < 1e-10

    print("\nALL LEMMA A LIGHT-CONE CHECKS PASSED.")

if __name__ == "__main__":
    main()
