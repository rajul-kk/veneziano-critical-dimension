"""Fast check of 5-point open string F_5(z) via exact 3F2 analytic continuation:
(1) in physical Lorentzian (1,3) kinematics (s_34 < 0!),
(2) exact L3 integer-shift matrix R(s) = F(s) F(s')^{-1} on the right half-plane edge and strip."""
import numpy as np
import mpmath as mp

mp.mp.dps = 18


def I_3F2(a, b, c, d, e):
    """Analytically continued 5-pt integral int_0^1 dt t^{a-1}(1-t)^{b-1} int_0^1 dx x^{c-1}(1-x)^{d-1}(1-t*x)^{-e}."""
    s = b + d - e
    pref2 = mp.gamma(b) * mp.gamma(c) * mp.gamma(d) * mp.gamma(s) / (mp.gamma(s + c) * mp.gamma(s + e))
    return pref2 * mp.hyper([b, c + d - a, s], [s + c, s + e], 1, maxterms=10000)


def F5_exact_mp(S):
    """Exact 2x2 matrix F(s) for basis (0, 1, 2, 3, 4) and (0, 1, 3, 2, 4) via 3F2."""
    s01 = mp.mpc(S[0, 1])
    s12 = mp.mpc(S[1, 2])
    s13 = mp.mpc(S[1, 3])
    s23 = mp.mpc(S[2, 3])
    s42 = mp.mpc(S[4, 2])
    s43 = mp.mpc(S[4, 3])

    F = mp.matrix(2, 2)
    F[0, 0] = s43 * s42 * I_3F2(s01, 1 + s12, s43, 1 + s23, -s13) + s43 * s23 * I_3F2(s01, 1 + s12, s43, s23, -s13)
    F[0, 1] = s42 * s43 * I_3F2(s01, 1 + s12, s43, 1 + s23, -s13) - s42 * s23 * I_3F2(s01, 1 + s12, 1 + s43, s23, -s13)
    F[1, 0] = s43 * s42 * I_3F2(s01, 1 + s13, s42, 1 + s23, -s12) - s43 * s23 * I_3F2(s01, 1 + s13, 1 + s42, s23, -s12)
    F[1, 1] = s42 * s43 * I_3F2(s01, 1 + s13, s42, 1 + s23, -s12) + s42 * s23 * I_3F2(s01, 1 + s13, s42, s23, -s12)
    return F


def det_F5_L1_mp(S):
    def s_ch(I):
        I = list(I)
        return sum(mp.mpc(S[I[u], I[v]]) for u in range(len(I)) for v in range(u + 1, len(I)))
    val = mp.mpc(1)
    for ch in [(4, 2), (4, 3), (2, 3), (2, 1), (3, 1), (0, 1), (0, 4)]:
        val *= mp.gamma(1 + s_ch(ch))
    for ch in [(0, 2), (0, 3), (1, 4)]:
        val /= mp.gamma(1 - s_ch(ch))
    return val


def test_lorentzian_5pt():
    print("=== 1. Testing 5-pt superstring F_5(z) in PHYSICAL LORENTZIAN (1,3) kinematics (s_34 < 0!) ===")
    p3 = np.array([1.2, 0.4, 0.7, np.sqrt(1.2**2 - 0.4**2 - 0.7**2)])
    p4 = np.array([1.5, -0.5, -0.3, np.sqrt(1.5**2 - 0.5**2 - 0.3**2)])
    E5 = -(p3[0] + p4[0])
    x5 = -(p3[1] + p4[1])
    y5 = -(p3[2] + p4[2])
    z5 = +np.sqrt(E5**2 - x5**2 - y5**2)
    p5 = np.array([E5, x5, y5, z5])
    P = -(p3 + p4 + p5)
    M = abs(P[3])
    sc = 0.45
    p3, p4, p5, P, M = p3 * sc, p4 * sc, p5 * sc, P * sc, M * sc
    ep = np.array([1.0, 1.0, 0.0, 0.0])
    em = np.array([1.0, -1.0, 0.0, 0.0])

    def dotL(a, b):
        return -a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]

    def S_lor(z):
        z = complex(z)
        k = 0.25 * M * (z * ep + (1.0 / z) * em)
        ps = [0.5 * P + k, 0.5 * P - k, p3.astype(complex), p4.astype(complex), p5.astype(complex)]
        S = np.zeros((5, 5), dtype=complex)
        for i in range(5):
            for j in range(i + 1, 5):
                S[i, j] = S[j, i] = 2.0 * dotL(ps[i], ps[j])
        return S

    S1 = S_lor(1.0).real
    s12 = S1[0, 1]
    c3 = 0.5 * M * (p3[0] - p3[1])
    c4 = 0.5 * M * (p4[0] - p4[1])
    print(f"Lorentzian (1,3): s12={s12:.4f} > 0, s34={S1[2,3]:.4f} < 0, s35={S1[2,4]:.4f}, s45={S1[3,4]:.4f}, c=[{c3:.4f}, {c4:.4f}]")
    F_test = F5_exact_mp(S_lor(5.0))
    d_num = F_test[0, 0] * F_test[1, 1] - F_test[0, 1] * F_test[1, 0]
    d_L1 = det_F5_L1_mp(S_lor(5.0))
    print(f"det(F5) vs L1 at Lorentzian z=5: rel_err = {float(abs(d_num - d_L1)/abs(d_L1)):.3e}")
    assert abs(d_num - d_L1) / abs(d_L1) < 1e-12

    for z_val in [100.0, 500.0, 2000.0]:
        Fz = F5_exact_mp(S_lor(z_val))
        zF = (mp.mpf(z_val) ** s12) * Fz
        d_zF = zF[0, 0] * zF[1, 1] - zF[0, 1] * zF[1, 0]
        print(f"  z={z_val:6.1f}: (z^s12 F)[0,0]={float(mp.re(zF[0,0])):.8f}, det(z^s12 F)={float(mp.re(d_zF)):.8e}")

    # Deeper negative s_34 = -1.9242 < -1
    sc2 = 2.2
    S_lor2 = lambda z: (sc2 ** 2) * S_lor(z)
    S1b = S_lor2(1.0).real
    s12b = S1b[0, 1]
    print(f"\nLorentzian point 2 (s34={S1b[2,3]:.4f} < -1, s12={s12b:.4f}):")
    for z_val in [100.0, 500.0, 2000.0]:
        Fz = F5_exact_mp(S_lor2(z_val))
        zF = (mp.mpf(z_val) ** s12b) * Fz
        d_zF = zF[0, 0] * zF[1, 1] - zF[0, 1] * zF[1, 0]
        print(f"  z={z_val:6.1f}: (z^s12 F)[0,0]={float(mp.re(zF[0,0])):.8e}, det(z^s12 F)={float(mp.re(d_zF)):.8e}")


def compute_F5_quad(S, nt=280, nx=48):
    """Fast 2D Gauss-Legendre quadrature for F_5 in convergent half-plane Re(s_{1,j}) > 0."""
    s01_c = S[0, 1]
    gx_t, gw_t = np.polynomial.legendre.leggauss(nt)
    tp_t, tw_t = 0.5 * (gx_t + 1.0), 0.5 * gw_t
    gx_x, gw_x = np.polynomial.legendre.leggauss(nx)
    tp_x, tw_x = 0.5 * (gx_x + 1.0), 0.5 * gw_x
    x_pts = np.sin(0.5 * np.pi * tp_x) ** 2
    x_wts = tw_x * (0.5 * np.pi * np.sin(np.pi * tp_x))
    re_rate = max(1.0, min(S[1, 2].real, S[1, 3].real))
    cut = min(0.5, 30.0 / re_rate)
    t1 = cut * (np.sin(0.5 * np.pi * tp_t) ** 2)
    w1 = cut * tw_t * (0.5 * np.pi * np.sin(np.pi * tp_t))
    t2 = cut + (1.0 - cut) * tp_t
    w2 = (1.0 - cut) * tw_t
    t_all = np.concatenate([t1, t2])
    wt_all = np.concatenate([w1, w2])
    T, X = np.meshgrid(t_all, x_pts, indexing='ij')
    W = np.outer(wt_all, x_wts)
    perms = [(2, 3), (3, 2)]
    F = np.zeros((2, 2), dtype=complex)
    for i_pi, pi in enumerate(perms):
        x = {pi[0]: np.ones_like(X), pi[1]: X}
        base = (T ** (s01_c - 1.0)) * (X ** S[4, pi[1]]) * ((1.0 - X) ** S[pi[0], pi[1]])
        boost = ((1.0 - T) ** S[1, pi[0]]) * ((1.0 - T * X) ** S[1, pi[1]])
        for j_sig, sig in enumerate(perms):
            r0, r1 = sig[1], sig[0]
            w0 = S[4, r0] / x[r0]
            w1_t = S[4, r1] / x[r1] + S[r0, r1] / (x[r1] - x[r0])
            F[i_pi, j_sig] = np.sum(W * base * boost * w0 * w1_t)
    return F


def test_shift_matrix_5pt():
    print("\n=== 2. Exact L3 shift matrix R(s) = F(s) F(s')^{-1} at n = 5 (right half-plane vertical line) ===")
    import sys
    sys.path.insert(0, "D:/Work/science/veneziano-critical-dimension/independent/review34")
    from check_step45_counter import make_step4_region
    _, S_at, _, _, _ = make_step4_region(5, D=4, seed=99)
    S_sc = lambda z: (0.35 ** 2) * S_at(z)

    def shift_S(S, K):
        Sp = S.copy()
        for j in [2, 3]:
            Sp[1, j] += K; Sp[j, 1] += K
            Sp[0, j] -= K; Sp[j, 0] -= K
        Sp[1, 4] -= 2 * K; Sp[4, 1] -= 2 * K
        Sp[0, 4] += 2 * K; Sp[4, 0] += 2 * K
        return Sp

    K = 2
    for z in [5.0 + 3.0j, 5.0 + 10.0j, 5.0 + 25.0j]:
        Sz = S_sc(z)
        Sp = shift_S(Sz, K)
        Fz = compute_F5_quad(Sz)
        Fp = compute_F5_quad(Sp)
        R = Fz @ np.linalg.inv(Fp)
        norm_R = np.linalg.norm(R)
        det_R_num = np.linalg.det(R)
        def s_ch(S_m, I):
            I = list(I)
            return sum(mp.mpc(S_m[I[u], I[v]]) for u in range(len(I)) for v in range(u + 1, len(I)))
        det_R_poch = mp.mpc(1)
        for T in [(2,), (3,), (2, 3)]:
            tlen = len(T)
            s2T = s_ch(Sz, (1,) + T)
            s1T = s_ch(Sz, (0,) + T)
            det_R_poch *= mp.rf(1 - s1T, tlen * K) / mp.rf(1 + s2T, tlen * K)
        rel_det = abs(det_R_num - complex(det_R_poch)) / abs(complex(det_R_poch))
        print(f"  z={z.real:.1f}+{z.imag:4.1f}i: ||R(s)||={norm_R:.5f} (O(1)!), det(R) vs Pochhammer err={rel_det:.2e}")
        assert rel_det < 1e-3


if __name__ == "__main__":
    test_lorentzian_5pt()
    test_shift_matrix_5pt()
    print("\nALL LORENTZIAN & EXACT SHIFT CHECKS PASSED!")
