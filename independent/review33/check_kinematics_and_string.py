"""Independent verification of 5-point 4D spinor kinematics and E symmetries."""
import numpy as np

def make_5pt_kinematics(seed=42):
    """Generate generic complex 4D massless 5-point spinors obeying momentum conservation."""
    rng = np.random.default_rng(seed)
    # Pick random lambda_1..5 and tilde_lambda_1..3, solve for tilde_lambda_4, tilde_lambda_5
    lam = rng.normal(size=(5, 2)) + 1j * rng.normal(size=(5, 2))
    tlam = np.zeros((5, 2), dtype=complex)
    tlam[:3] = rng.normal(size=(3, 2)) + 1j * rng.normal(size=(3, 2))
    # sum_{i=1}^5 lam_i^a tlam_i^{dot a} = 0  =>  [lam_4, lam_5] [tlam_4; tlam_5] = -sum_{i=1}^3 lam_i tlam_i^T
    rhs = -sum(np.outer(lam[i], tlam[i]) for i in range(3))
    M = np.column_stack([lam[3], lam[4]])  # 2x2
    sol = np.linalg.solve(M, rhs)  # rows are tlam[3], tlam[4]
    tlam[3] = sol[0]
    tlam[4] = sol[1]
    # Verify momentum conservation
    Psum = sum(np.outer(lam[i], tlam[i]) for i in range(5))
    assert np.max(np.abs(Psum)) < 1e-12
    return lam, tlam

def ang(lam, i, j):
    return lam[i, 0] * lam[j, 1] - lam[i, 1] * lam[j, 0]

def sq(tlam, i, j):
    # Convention A: [ij] = tlam[i,0]*tlam[j,1] - tlam[i,1]*tlam[j,0], with s_ij = <ij>[ji]
    return tlam[i, 0] * tlam[j, 1] - tlam[i, 1] * tlam[j, 0]

def get_momenta(lam, tlam):
    # p_{a adot} = lam_a tlam_adot = p_mu sigma^mu_{a adot}
    # Using sigma^0 = I, sigma^1 = [[0,1],[1,0]], sigma^2 = [[0,-i],[i,0]], sigma^3 = [[1,0],[0,-1]]
    # With metric (-,+,+,+): 2 p_i . p_j = -2 p^0 q^0 + 2 p.q = -det(p+q) = -<ij>[ij] or +<ij>[ji]
    # Let's compute p^mu directly and check 2 p_i.p_j in mostly-plus (-,+,+,+).
    ps = []
    for i in range(5):
        M = np.outer(lam[i], tlam[i])
        p0 = 0.5 * (M[0, 0] + M[1, 1])
        p3 = 0.5 * (M[0, 0] - M[1, 1])
        p1 = 0.5 * (M[0, 1] + M[1, 0])
        p2 = 0.5j * (M[0, 1] - M[1, 0])
        ps.append(np.array([p0, p1, p2, p3]))
    return ps

def dot_mp(p, q):
    return -p[0]*q[0] + p[1]*q[1] + p[2]*q[2] + p[3]*q[3]

def levi_civita_det(p1, p2, p3, p4):
    # eps_{0123} = +1 -> det([p1, p2, p3, p4])
    return np.linalg.det(np.vstack([p1, p2, p3, p4]))

def test_identities():
    lam, tlam = make_5pt_kinematics(7)
    ps = get_momenta(lam, tlam)
    # Check p_i^2 = 0 and sum p_i = 0
    for i in range(5):
        assert abs(dot_mp(ps[i], ps[i])) < 1e-12
    assert np.max(np.abs(sum(ps))) < 1e-12

    # Check s_ij = 2 p_i . p_j vs <ij>[ji] and <ij>[ij]
    # In mostly-plus: 2 p_i . p_j = -(det(P_i + P_j)) = -(p_{00}q_{11} + p_{11}q_{00} - p_{01}q_{10} - p_{10}q_{01})
    # = -<ij>[ij] = +<ij>[ji]!
    s = np.zeros((5, 5), dtype=complex)
    for i in range(5):
        for j in range(5):
            s[i, j] = 2 * dot_mp(ps[i], ps[j])
            val_ji = ang(lam, i, j) * sq(tlam, j, i)
            assert abs(s[i, j] - val_ji) < 1e-11, f"{s[i,j]} vs {val_ji}"

    print("Confirmed: with mostly-plus metric, s_ij = 2 p_i.p_j = <ij>[ji] = -<ij>[ij].")

    # Compute <12>[24]<43>[31] (0-indexed: 0,1,3,2)
    def Z_plus(perm):
        # perm is 0-indexed list [a,b,c,d,e] representing labels (1,2,3,4,5)
        a, b, c, d, e = perm
        return ang(lam, a, b) * sq(tlam, b, d) * ang(lam, d, c) * sq(tlam, c, a)

    def Z_minus(perm):
        a, b, c, d, e = perm
        return sq(tlam, a, b) * ang(lam, b, d) * sq(tlam, d, c) * ang(lam, c, a)

    def T_val(perm):
        a, b, c, d, e = perm
        return 0.5 * (s[a, b]*s[c, d] - s[a, d]*s[b, c] + s[a, c]*s[b, d])

    id5 = [0, 1, 2, 3, 4]
    Zp = Z_plus(id5)
    Zm = Z_minus(id5)
    T = T_val(id5)
    print(f"Zp + Zm = {Zp + Zm}")
    print(f"2*T     = {2*T}")
    print(f"diff (Zp+Zm - 2T) = {abs(Zp + Zm - 2*T):.2e}")
    print(f"diff (Zp+Zm + 2T) = {abs(Zp + Zm + 2*T):.2e}")

    E = Zp - T
    print(f"E = Zp - T = {E}")
    print(f"E_alt = (Zp - Zm)/2 = {(Zp - Zm)/2}")
    print(f"diff E - (Zp-Zm)/2 = {abs(E - (Zp - Zm)/2):.2e}")

    # Check E^2 vs T^2 - s12 s24 s34 s13
    E2_formula = T**2 - s[0, 1]*s[1, 3]*s[2, 3]*s[0, 2]
    print(f"E^2 - (T^2 - s12 s24 s34 s13) = {abs(E**2 - E2_formula):.2e}")

    # Check E vs Levi-Civita det(p1,p2,p3,p4)
    eps1234 = levi_civita_det(ps[0], ps[1], ps[2], ps[3])
    print(f"E / (i * eps(1,2,3,4)) = {E / (1j * eps1234)}")
    # Note: tr(gamma_5 p1 p2 p3 p4) = +/- 4 i eps(1,2,3,4)
    # Wait: let's check both Zp - Zm and tr_5!
    # Zp = <12>[24]<43>[31] = tr_-(1243) or tr_+(1243)
    # Since tr(p1 p2 p4 p3) = 4[(p1.p2)(p4.p3) - (p1.p4)(p2.p3) + (p1.p3)(p2.p4)] = 2T
    # Wait: (Zp + Zm) = 2T, so Zp = (1/2) tr((1 +/- g5) p1 p2 p4 p3) = T +/- (1/2) tr_5(1243)!
    # Thus E = +/- (1/2) tr_5(1243) = +/- 2 i eps(1,2,4,3) = -/+ 2 i eps(1,2,3,4).
    # Wait: check ratio E / (i eps(1,2,3,4)): it should be +/- 2!
    # So tr_5 = 4 i eps => |tr_5| = 2 |E|, NOT 4 |E|!! Wait, let's see what Python prints!

    # Check symmetry of E under cyclic, reflection, and transpositions!
    perms = {
        "id (12345)":       [0, 1, 2, 3, 4],
        "cyc (23451)":      [1, 2, 3, 4, 0],
        "cyc2 (34512)":     [2, 3, 4, 0, 1],
        "refl (54321)":     [4, 3, 2, 1, 0],
        "swap12 (21345)":   [1, 0, 2, 3, 4],
        "cyc123 (23145)":   [1, 2, 0, 3, 4],
        "swap23 (13245)":   [0, 2, 1, 3, 4],
    }
    print("\nSymmetry of E(perm) = Z_plus(perm) - T(perm) relative to E(12345):")
    for name, p in perms.items():
        Ep = Z_plus(p) - T_val(p)
        print(f"  {name:18s}: E(perm)/E(id) = {Ep/E:.6f}")

    # ALSO check with convention B: s_ij = <ij>[ij] (where [ij] = -sq_A)!
    # If we redefine [ij]_B = -[ij]_A, then <12>[24]_B<43>[31]_B = (-1)^2 <12>[24]_A<43>[31]_A = +Zp!
    # Wait: if s_ij = <ij>[ij], then what is <12>[24]<43>[31]?
    # Wait: in convention B (used in 2601.11705 & 2610.10712), s_ij = <ij>[ij], where <ij> = det(lam_i, lam_j) and [ij] = det(tlam_i, tlam_j).
    # That just means s_ij^B = -s_ij^A!
    # Then T^B = (-1)^2 T^A = +T^A, and Zp^B = +Zp^A!
    # Wait: let's check sign of T and E in convention B where s_ij = <ij>[ij]!
    sB = np.zeros((5, 5), dtype=complex)
    for i in range(5):
        for j in range(5):
            sB[i, j] = ang(lam, i, j) * sq(tlam, i, j)
    TB = 0.5 * (sB[0,1]*sB[2,3] - sB[0,3]*sB[1,2] + sB[0,2]*sB[1,3])
    print(f"\nConvention B (s_ij = <ij>[ij]): (Zp + Zm) - 2*TB = {abs((Zp+Zm) - 2*TB):.2e}")

if __name__ == "__main__":
    test_identities()
