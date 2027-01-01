"""Independent verification of 5-point open superstring MHV amplitude, signs, monodromy, and Steps 1-2."""
import cmath
import math
import numpy as np
from scipy.special import loggamma

def make_5pt_kinematics(seed=101, scale=0.35):
    rng = np.random.default_rng(seed)
    lam = rng.normal(size=(5, 2)) + 1j * rng.normal(size=(5, 2))
    tlam = np.zeros((5, 2), dtype=complex)
    tlam[:3] = rng.normal(size=(3, 2)) + 1j * rng.normal(size=(3, 2))
    rhs = -sum(np.outer(lam[i], tlam[i]) for i in range(3))
    M = np.column_stack([lam[3], lam[4]])
    sol = np.linalg.solve(M, rhs)
    tlam[3], tlam[4] = sol[0], sol[1]
    lam *= scale
    tlam *= scale
    return lam, tlam

def ang(lam, i, j):
    return lam[i, 0] * lam[j, 1] - lam[i, 1] * lam[j, 0]

def sq(tlam, i, j):
    return tlam[i, 0] * tlam[j, 1] - tlam[i, 1] * tlam[j, 0]

def get_s(lam, tlam):
    s = np.zeros((5, 5), dtype=complex)
    for i in range(5):
        for j in range(5):
            s[i, j] = ang(lam, i, j) * sq(tlam, j, i)
    return s

def get_TE(lam, tlam, perm=(0, 1, 2, 3, 4)):
    s = get_s(lam, tlam)
    a, b, c, d, e = perm
    Zp = ang(lam, a, b) * sq(tlam, b, d) * ang(lam, d, c) * sq(tlam, c, a)
    T = 0.5 * (s[a, b]*s[c, d] - s[a, d]*s[b, c] + s[a, c]*s[b, d])
    E = Zp - T
    return T, E

def PT_sym(lam, perm):
    denom = 1.0 + 0j
    for k in range(5):
        denom *= ang(lam, perm[k], perm[(k + 1) % 5])
    return 1.0 / denom

def beta_c(a, b):
    return cmath.exp(loggamma(a) + loggamma(b) - loggamma(a + b))

def A_KN_5pt(X13, X24, X35, X14, X25, N=3000):
    """
    Compute A_KN(X13, X24, X35, X14, X25) using Eq. (S9):
      sum_{j>=0} (c24)_j / j! * B(X13+j, X24) * B(X14+j, X35)
    with c24 = X24 + X35 - X25, picking the cyclic shift with max Re(X25) > 0.4!
    Uses Wynn-epsilon / Richardson? Just sum N terms with tail correction if needed,
    Wait: for Re(X25) ~ 1.0, term_j ~ j^{-2}, so N=3000 gives ~1e-4 unless we use
    analytic shift or larger Re(X25). Better: use recurrence / Euler-Maclaurin or
    simply shift X25 up by 1 using identity? Even simpler: pick kinematics with small |s|
    so Re(X25+1) ~ 1.0, and check accuracy by comparing N vs 2N, OR use 2D numerical quadrature
    for Re(X) > 0 (since for |s_ij| < 0.3, ALL shifted chords in I2 have Re > 0.7!!).
    Wait: for I1 = A_KN(X13, X24+1, X35, X14+1, X25+1), X13 and X35 might have Re < 0!
    Wait: we can use the EXACT 1-term shift identity on B(X13+j, X24) and B(X14+j, X35),
    OR use the beta-series with tail Euler-Maclaurin! Actually with 1D integration over u
    of _2F_1, or even simpler: for |s_ij| < 0.2, use the series with Levin/Euler-Maclaurin
    OR just integrate int_0^1 dy y^{X14-1} (1-y)^{X35-1} ... Wait: we can integrate by parts
    once in x and y to shift ALL exponents up by +1, OR use mpmath.hyper! Let's check if mpmath is available.
    """
    chords = [X13, X24, X35, X14, X25]
    best_k = max(range(5), key=lambda k: chords[(4 + k) % 5].real)
    x13, x24, x35, x14, x25 = [chords[(i + best_k) % 5] for i in range(5)]
    c24 = x24 + x35 - x25
    assert x25.real > 0.4, f"Re(x25)={x25.real} too small"
    # Direct sum up to N, plus asymptotic tail sum_{j=N}^inf C_0 j^{-1-x25} (1 + C_1/j + C_2/j^2)
    # Using exact ratio: term(j) = Gamma(c24+j)/Gamma(c24)/Gamma(j+1) * Gamma(x13+j)Gamma(x24)/Gamma(x13+x24+j) * Gamma(x14+j)Gamma(x35)/Gamma(x14+x35+j)
    # As j -> inf: term(j) ~ [Gamma(x24)Gamma(x35)/Gamma(c24)] * j^{c24 - 1 - x24 - x35} = [Gamma(x24)Gamma(x35)/Gamma(c24)] * j^{-1 - x25}!
    tot = 0.0 + 0j
    # Compute term(0) via loggamma
    val = beta_c(x13, x24) * beta_c(x14, x35)
    for j in range(N):
        tot += val
        val *= (c24 + j) * (x13 + j) * (x14 + j) / ((j + 1) * (x13 + x24 + j) * (x14 + x35 + j))
    # Tail acceleration via simple asymptotic integral: val_N * N / x25
    # Wait: even better, fit val_N, val_{N+1}, val_{N+2} to a0 j^{-1-x25} + a1 j^{-2-x25} + a2 j^{-3-x25}
    # Let's just use Hurwitz-like Euler-Maclaurin on first 3 orders!
    # Or simpler: exact ratio of val_N to N^{-1-x25} gives a0, and we evaluate 3 consecutive terms to get a0, a1, a2:
    vs = [val]
    v = val
    for k in range(2):
        j = N + k
        v = v * (c24 + j) * (x13 + j) * (x14 + j) / ((j + 1) * (x13 + x24 + j) * (x14 + x35 + j))
        vs.append(v)
    js = np.array([N, N + 1, N + 2], dtype=complex)
    rhs = np.array([vs[k] * (js[k]**(1 + x25)) for k in range(3)], dtype=complex)
    A = np.array([[1.0, 1.0/j, 1.0/(j**2)] for j in js], dtype=complex)
    a0, a1, a2 = np.linalg.solve(A, rhs)
    # sum_{j=N}^inf j^{-p} ≈ N^{1-p}/(p-1) + 0.5*N^{-p} + (p/12)*N^{-p-1}
    def tail_zeta(p, M):
        return (M**(1 - p))/(p - 1) + 0.5*(M**(-p)) + (p/12.0)*(M**(-p - 1))
    tail = a0 * tail_zeta(1 + x25, N) + a1 * tail_zeta(2 + x25, N) + a2 * tail_zeta(3 + x25, N)
    return tot + tail

def F1_F2_5pt(s, perm, N=600):
    p0, p1, p2, p3, p4 = perm
    X13, X24, X35, X14, X25 = s[p0, p1], s[p1, p2], s[p2, p3], s[p3, p4], s[p4, p0]
    s02 = X14 - X13 - X24
    s13 = X25 - X24 - X35
    I1 = A_KN_5pt(X13, X24 + 1, X35, X14 + 1, X25 + 1, N=N)
    I2 = A_KN_5pt(X13 + 1, X24 + 1, X35 + 1, X14 + 1, X25 + 1, N=N)
    F1 = X13 * X35 * I1
    F2 = s02 * s13 * I2
    return F1, F2, I2

def M_e_M_o_str(s, perm, N=600):
    p0, p1, p2, p3, p4 = perm
    X13, X24, X35, X14, X25 = s[p0, p1], s[p1, p2], s[p2, p3], s[p3, p4], s[p4, p0]
    s02 = X14 - X13 - X24
    s13 = X25 - X24 - X35
    s03 = X24 - X14 - X25
    T = 0.5 * (X13 * X35 - s03 * X24 + s02 * s13)
    F1, F2, I2 = F1_F2_5pt(s, perm, N=N)
    return F1, T, I2

def run_checks():
    lam, tlam = make_5pt_kinematics(seed=17, scale=0.35)
    s = get_s(lam, tlam)
    print(f"Max |s_ij| = {np.max(np.abs(s)):.4f}")

    # Verify A_KN_5pt precision by comparing N=400 vs N=800
    v1 = A_KN_5pt(s[0,1]+1, s[1,2]+1, s[2,3]+1, s[3,4]+1, s[4,0]+1, N=400)
    v2 = A_KN_5pt(s[0,1]+1, s[1,2]+1, s[2,3]+1, s[3,4]+1, s[4,0]+1, N=800)
    print(f"Series convergence |I2(N=400) - I2(N=800)| = {abs(v1 - v2):.2e}")

    id5 = (0, 1, 2, 3, 4)
    cyc = (1, 2, 3, 4, 0)
    ref = (4, 3, 2, 1, 0)
    F1_0, T_0, I2_0 = M_e_M_o_str(s, id5)
    F1_c, T_c, I2_c = M_e_M_o_str(s, cyc)
    F1_r, T_r, I2_r = M_e_M_o_str(s, ref)

    print("\n1. Cyclic & reflection invariance of M_e = F1 -/+ T*I2 and I2:")
    print(f"  |I2(cyc) - I2(id)| = {abs(I2_c - I2_0):.2e}")
    print(f"  |I2(ref) - I2(id)| = {abs(I2_r - I2_0):.2e}")
    print(f"  Candidate + (M_e = F1 - T*I2, M_o = -I2):")
    print(f"    |Me(cyc) - Me(id)| = {abs((F1_c - T_c*I2_c) - (F1_0 - T_0*I2_0)):.2e}")
    print(f"    |Me(ref) - Me(id)| = {abs((F1_r - T_r*I2_r) - (F1_0 - T_0*I2_0)):.2e}")
    print(f"  Candidate - (M_e = F1 + T*I2, M_o = +I2):")
    print(f"    |Me(cyc) - Me(id)| = {abs((F1_c + T_c*I2_c) - (F1_0 + T_0*I2_0)):.2e}")
    print(f"    |Me(ref) - Me(id)| = {abs((F1_r + T_r*I2_r) - (F1_0 + T_0*I2_0)):.2e}")

    def A5_str_cand(perm, sign_F2=+1):
        F1, T, I2 = M_e_M_o_str(s, perm)
        _, E = get_TE(lam, tlam, perm)
        Me = F1 - sign_F2 * T * I2
        Mo = -sign_F2 * I2
        return PT_sym(lam, perm) * (Me + E * Mo)

    print("\n2. 5-pt disk monodromy for open superstring (both phase signs +/-):")
    for sign_F2 in [+1, -1]:
        A12345 = A5_str_cand((0,1,2,3,4), sign_F2)
        A21345 = A5_str_cand((1,0,2,3,4), sign_F2)
        A23145 = A5_str_cand((1,2,0,3,4), sign_F2)
        A23415 = A5_str_cand((1,2,3,0,4), sign_F2)
        for ph in [+1, -1]:
            lhs = (A12345
                   + cmath.exp(ph * 1j * math.pi * s[0, 1]) * A21345
                   + cmath.exp(ph * 1j * math.pi * (s[0, 1] + s[0, 2])) * A23145
                   + cmath.exp(ph * 1j * math.pi * (s[0, 1] + s[0, 2] + s[0, 3])) * A23415)
            rel = abs(lhs) / abs(A12345)
            print(f"  sign_F2={sign_F2:+d}, phase={ph:+d}: |monodromy|/|A12345| = {rel:.2e}")

    print("\n3. Massless limit M_5^str -> M_4^str(X14, X25) on <23> -> 0 and [23] -> 0:")
    for mode in ["ang23", "sq23", "ang34", "sq34"]:
        eps = 1e-8
        rng = np.random.default_rng(19)
        lam2 = (rng.normal(size=(5, 2)) + 1j * rng.normal(size=(5, 2))) * 0.35
        tlam2 = np.zeros((5, 2), dtype=complex)
        tlam2[:3] = (rng.normal(size=(3, 2)) + 1j * rng.normal(size=(3, 2))) * 0.35
        if mode == "ang23":
            lam2[2] = 1.3 * lam2[1] + eps * np.array([1.0, 0.5j])
        elif mode == "sq23":
            tlam2[2] = 1.3 * tlam2[1] + eps * np.array([1.0, 0.5j])
        elif mode == "ang34":
            lam2[3] = 1.3 * lam2[2] + eps * np.array([1.0, 0.5j])
        elif mode == "sq34":
            # Make [34] ~ 0 by solving for tlam[3], tlam[4] differently: pick tlam[0], tlam[1], tlam[2], set tlam[3] ~ tlam[2], solve for tlam[0], tlam[4]!
            tlam2[3] = 1.3 * tlam2[2] + eps * np.array([1.0, 0.5j])
            rhs2 = -sum(np.outer(lam2[i], tlam2[i]) for i in [1, 2, 3])
            M2 = np.column_stack([lam2[0], lam2[4]])
            sol2 = np.linalg.solve(M2, rhs2)
            tlam2[0], tlam2[4] = sol2[0], sol2[1]
        if mode != "sq34":
            rhs2 = -sum(np.outer(lam2[i], tlam2[i]) for i in range(3))
            M2 = np.column_stack([lam2[3], lam2[4]])
            sol2 = np.linalg.solve(M2, rhs2)
            tlam2[3], tlam2[4] = sol2[0], sol2[1]
        s2 = get_s(lam2, tlam2)
        F1, T2, I2 = M_e_M_o_str(s2, id5)
        _, E2 = get_TE(lam2, tlam2)
        for sign_F2 in [+1, -1]:
            M5_val = (F1 - sign_F2 * T2 * I2) + E2 * (-sign_F2 * I2)
            if mode in ("ang23", "sq23"):
                a, b = s2[3, 4], s2[4, 0] # X14, X25
            else:
                a, b = s2[0, 1], s2[4, 0] # X13, X25 (wait: cutting X35=s34 leaves legs (34),5,1,2 -> chords X13=s12, X25=s51!)
            M4_val = cmath.exp(loggamma(1 + a) + loggamma(1 + b) - loggamma(1 + a + b))
            print(f"  {mode:5s}, sign_F2={sign_F2:+d}: |M5 - M4| = {abs(M5_val - M4_val):.2e} (|M4|={abs(M4_val):.4f})")

if __name__ == "__main__":
    run_checks()
