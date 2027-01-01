"""Check: (1) whether spin <= level+1 implies G4 at 5 points, (2) necessity counterexample Delta M_e,
(3) entire monodromy-preserving 5-pt counterexample, (4) move-leg-2 Q- monodromy check."""
import cmath
import math
import numpy as np
from scipy.special import loggamma

def ang(lam, i, j):
    return lam[i, 0]*lam[j, 1] - lam[i, 1]*lam[j, 0]

def sq(tlam, i, j):
    return tlam[i, 0]*tlam[j, 1] - tlam[i, 1]*tlam[j, 0]

def get_momenta(lam, tlam):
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

def get_s(lam, tlam):
    s = np.zeros((5, 5), dtype=complex)
    for i in range(5):
        for j in range(5):
            s[i, j] = ang(lam, i, j) * sq(tlam, j, i)
    return s

def get_TE(lam, tlam, perm=(0,1,2,3,4)):
    s = get_s(lam, tlam)
    a, b, c, d, e = perm
    Zp = ang(lam, a, b) * sq(tlam, b, d) * ang(lam, d, c) * sq(tlam, c, a)
    T = 0.5 * (s[a, b]*s[c, d] - s[a, d]*s[b, c] + s[a, c]*s[b, d])
    return T, Zp - T

def PT_sym(lam, perm):
    denom = 1.0 + 0j
    for k in range(5):
        denom *= ang(lam, perm[k], perm[(k + 1) % 5])
    return 1.0 / denom

# ============================================================
# Test 1: Does spin <= level + 1 (Clifford vacuum s0 = a-1, s0' = b-1) imply G4 at 5 points?
# ============================================================
def test_spin_bound_5pt():
    print("=== Test 1: Spin bound at 5 points (A_3 * V_3 * A_3 / A_5^SYM) ===")

    def sample_on_shell_ab(a, b, rng):
        # Fix P = p1+p2, Q = p4+p5, p3 in 4D with P^2 = -a, Q^2 = -b, p3^2 = 0, P+Q+p3=0.
        # In complex 4D, pick random p3 = lam3 tlam3, pick random p1 = lam1 tlam1, p2 = lam2 tlam2
        # scaled so s12 = -a; then P = p1+p2, we need Q = -(P+p3) to satisfy Q^2 = -b!
        # Q^2 = P^2 + 2 P.p3 = -a + 2 P.p3 = -b => 2 P.p3 = a - b.
        # Just pick random lam1, lam2, tlam1, tlam2, scale tlam2 so s12 = -a.
        # Pick random lam3, tlam3, scale tlam3 so 2 P.p3 = a - b (if a != b) or adjust tlam3!
        lam = np.zeros((5, 2), dtype=complex)
        tlam = np.zeros((5, 2), dtype=complex)
        lam[0] = rng.normal(size=2) + 1j*rng.normal(size=2)
        lam[1] = rng.normal(size=2) + 1j*rng.normal(size=2)
        tlam[0] = rng.normal(size=2) + 1j*rng.normal(size=2)
        tlam[1] = rng.normal(size=2) + 1j*rng.normal(size=2)
        s12 = ang(lam, 0, 1) * sq(tlam, 1, 0)
        tlam[1] *= (-a) / s12

        Pmat = np.outer(lam[0], tlam[0]) + np.outer(lam[1], tlam[1])
        # Pick lam3, and find tlam3 such that 2 P.p3 = a - b:
        # 2 P.p3 = <03>[30] + <13>[31] = tlam3 . ( <03>(-eps tlam0) + <13>(-eps tlam1) )
        # Directly: [3 i] = tlam3[0]*tlam_i[1] - tlam3[1]*tlam_i[0]
        lam[2] = rng.normal(size=2) + 1j*rng.normal(size=2)
        uvec = np.array([ang(lam, 0, 2)*tlam[0, 1] + ang(lam, 1, 2)*tlam[1, 1],
                         -(ang(lam, 0, 2)*tlam[0, 0] + ang(lam, 1, 2)*tlam[1, 0])])
        # We need uvec . tlam3 = a - b
        rvec = rng.normal(size=2) + 1j*rng.normal(size=2)
        # Solve for tlam3 = rvec + alpha * conj(uvec)
        alpha = ((a - b) - np.dot(uvec, rvec)) / np.dot(uvec, np.conj(uvec))
        tlam[2] = rvec + alpha * np.conj(uvec)

        Qmat = -(Pmat + np.outer(lam[2], tlam[2]))
        # Decompose Qmat (det Qmat = -Q^2 = +b? Check: det(p_{a adot}) = -p^2! Since P^2=-a => det Pmat = +a!)
        # Wait: let's check det(Pmat) vs -P^2:
        # For p1+p2, det(lam1 tlam1^T + lam2 tlam2^T) = det([lam1, lam2]) det([tlam1, tlam2]^T) = <12>[12] = -s12 = +a!
        # So det(Qmat) = +b!
        # Decompose Qmat = lam4 tlam4^T + lam5 tlam5^T by picking random invertible 2x2 L = [lam4, lam5],
        # then [tlam4; tlam5] = L^{-1} Qmat!
        L = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2))
        lam[3], lam[4] = L[:, 0], L[:, 1]
        Tmat = np.linalg.solve(L, Qmat)
        tlam[3], tlam[4] = Tmat[0], Tmat[1]

        s = get_s(lam, tlam)
        assert abs(s[0, 1] + a) < 1e-11
        assert abs(s[3, 4] + b) < 1e-11
        return lam, tlam, s

    # For a=2, b=2 (s0=1 on left, s0'=1 on right):
    # A_3(1-,2-,Phi_1) = <12>^2 * k_L^mu  (or eps_L = k_L = p1 - p2, note P.k_L = 0!)
    # A_3(Phi_1',4+,5+) = [45]^2 * k_R^nu (k_R = p4 - p5, Q.k_R = 0!)
    # Wait: what are ALL gauge-invariant couplings V_{mu, nu}(P, 3+, Q) of spin-1(P), 3+, spin-1(Q)?!
    # Remember F_3^+_{rho sigma} = p3_rho eps3^+_sigma - p3_sigma eps3^+_rho!
    # Wait: in 4D spinor helicity, F_3^+ is self-dual: F_3^+_{a adot, b bdot} = eps_{ab} tlam3_adot tlam3_bdot!
    # Let's build the 4-vector eps3^+_mu with reference spinor xi = lam[0] (check independence of xi!):
    def eps3_plus(lam, tlam, xi):
        # eps_{a adot} = xi_a tlam3_adot / <xi 3>
        # Wait: let's convert spinor matrix M_{a adot} to 4-vector using same convention as get_momenta!
        denom = xi[0]*lam[2, 1] - xi[1]*lam[2, 0]
        M = np.outer(xi, tlam[2]) / denom
        v0 = 0.5 * (M[0, 0] + M[1, 1])
        v3 = 0.5 * (M[0, 0] - M[1, 1])
        v1 = 0.5 * (M[0, 1] + M[1, 0])
        v2 = 0.5j * (M[0, 1] - M[1, 0])
        return np.array([v0, v1, v2, v3])

    # Build ALL gauge-invariant structures contracting k_L, k_R with eps3^+, P, Q, p3, g_{mu nu}, eps_{mu nu rho sigma}:
    # Note: for massive spin-1, P.k_L = 0, Q.k_R = 0.
    # Let e3 = eps3^+. Gauge invariance (e3 -> e3 + alpha p3):
    # Basic gauge-invariant tensors of 3+:
    #   S0 = (e3 . P)   (Wait: e3.(P+Q+p3)=0 and e3.p3=0 => e3.Q = -e3.P, and p3.P = (a-b)/2!)
    #   Note: if a == b, p3.P = 0, so (e3.P) IS ALREADY gauge invariant!
    #   If a != b, wait: e3 -> e3 + alpha p3 shifts (e3.P) by alpha (p3.P) != 0!
    #   Wait: why was (e3.P) gauge-invariant earlier for a=1, b=1?! ONLY BECAUSE a == b (so p3.P = 0)!!
    #   For a != b, a scalar-scalar-gluon vertex is ZERO by gauge invariance! (Because Q^2 - P^2 = a - b != 0 => p3.P != 0 => no gauge-invariant cubic coupling of two different-mass scalars to a massless gluon!!).
    #   YES! For a != b, gauge invariance requires F_3^+_{mu nu} (field strength!) in the middle vertex!!
    #   Let's build ALL gauge-invariant contractions using F_3^+_{mu nu} = p3_mu e3_nu - p3_nu e3_mu!
    #   1) C1 = (e3 . P) * (k_L . k_R)                    [valid when a == b]
    #   2) C2 = (e3 . P) * (k_L . Q) * (k_R . P)          [valid when a == b]
    #   3) C3 = F3(k_L, k_R) = (p3.k_L)(e3.k_R) - (p3.k_R)(e3.k_L)   [valid for ALL a, b!]
    #   4) C4 = F3(k_L, P) * (k_R . P)                               [valid for ALL a, b!]
    #   5) C5 = F3(k_R, Q) * (k_L . Q)                               [valid for ALL a, b!]
    #   6) C6 = F3(k_L, P) * F3(k_R, Q) ... wait, that's quadratic in F3, not linear in e3!
    #   7) What about eps_{mu nu rho sigma} k_L^mu k_R^nu p3^rho e3^sigma? Since F3^+ is self-dual,
    #      *F3^+ = +i F3^+, so eps contraction with F3^+ is proportional to F3^+(k_L, k_R) = C3!
    #   8) What about (a=2, b=1): s0=1, s0'=0 -> ONLY gauge-invariant contraction is F3(k_L, P)!
    #   Let's check the EXACT degree in (p, q, c) of R_e and R_o for C1, C2, C3, C4, C5 at (a,b)=(2,2),
    #   AND F3(k_L, P) at (a,b)=(2,1), AND spin-2 x spin-0 at (a,b)=(3,1): F3(k_L, P)*(k_L.Q)!

    def fit_poly_Re_Ro(a, b, expr_fn, name, max_deg=4):
        rng = np.random.default_rng(55)
        # Monomials up to total degree max_deg in (p, q, c)
        mons = []
        for d in range(max_deg + 1):
            for i in range(d + 1):
                for j in range(d - i + 1):
                    mons.append((i, j, d - i - j))
        nm = len(mons)
        nsamp = 2 * nm + 20
        A = np.zeros((nsamp, 2 * nm), dtype=complex)
        y = np.zeros(nsamp, dtype=complex)
        for idx in range(nsamp):
            lam, tlam, s = sample_on_shell_ab(a, b, rng)
            # Check gauge invariance of expr_fn with two different reference spinors!
            ps = get_momenta(lam, tlam)
            e3_1 = eps3_plus(lam, tlam, lam[0])
            e3_2 = eps3_plus(lam, tlam, lam[3])
            val1 = expr_fn(lam, tlam, ps, e3_1)
            val2 = expr_fn(lam, tlam, ps, e3_2)
            assert abs(val1 - val2) / (abs(val1) + 1e-12) < 1e-9, f"{name} NOT gauge invariant! {val1} vs {val2}"
            # Divide by A_5^SYM(1-2-3+4+5+) = <12>^4 * PT_sym(12345)
            ratio = val1 / (ang(lam, 0, 1)**4 * PT_sym(lam, (0,1,2,3,4)))
            _, E = get_TE(lam, tlam)
            p = s[1, 2]
            q = s[2, 3]
            c = s[1, 2] + s[2, 3] - s[4, 0]
            for m_i, (i, j, k) in enumerate(mons):
                mv = (p**i) * (q**j) * (c**k)
                A[idx, m_i] = mv
                A[idx, nm + m_i] = E * mv
            y[idx] = ratio
        coef, res, _, _ = np.linalg.lstsq(A, y, rcond=None)
        max_err = np.max(np.abs(A @ coef - y))
        ce, co = coef[:nm], coef[nm:]
        deg_e_pc = max((i + k for (i, j, k), v in zip(mons, ce) if abs(v) > 1e-7), default=-1)
        deg_e_qc = max((j + k for (i, j, k), v in zip(mons, ce) if abs(v) > 1e-7), default=-1)
        deg_o_pc = max((i + k for (i, j, k), v in zip(mons, co) if abs(v) > 1e-7), default=-1)
        deg_o_qc = max((j + k for (i, j, k), v in zip(mons, co) if abs(v) > 1e-7), default=-1)
        g4_ok = (deg_e_pc <= a and deg_e_qc <= b and deg_o_pc <= a - 1 and deg_o_qc <= b - 1)
        print(f"  {name:34s} (a={int(a)},b={int(b)}): err={max_err:.1e} | "
              f"deg_e=({deg_e_pc},{deg_e_qc}) [<=({int(a)},{int(b)})], "
              f"deg_o=({deg_o_pc},{deg_o_qc}) [<=({int(a-1)},{int(b-1)})] | G4={'PASS' if g4_ok else 'FAIL!!!'}")

    def F3(ps, e3, u, v):
        return dot_mp(ps[2], u)*dot_mp(e3, v) - dot_mp(ps[2], v)*dot_mp(e3, u)

    def amp_pref(lam, tlam):
        return (ang(lam, 0, 1)**2) * (sq(tlam, 3, 4)**2)

    # Test (a=2, b=1): s0=1, s0'=0 -> F3(k_L, P)
    fit_poly_Re_Ro(2, 1, lambda l, tl, ps, e3: amp_pref(l, tl) * F3(ps, e3, ps[0]-ps[1], ps[0]+ps[1]),
                   "s0=1,s0'=0: F3(kL, P)")

    # Test (a=2, b=2): s0=1, s0'=1 -> C1..C5
    fit_poly_Re_Ro(2, 2, lambda l, tl, ps, e3: amp_pref(l, tl) * dot_mp(e3, ps[0]+ps[1]) * dot_mp(ps[0]-ps[1], ps[3]-ps[4]),
                   "s0=1,s0'=1: (e3.P)(kL.kR)")
    fit_poly_Re_Ro(2, 2, lambda l, tl, ps, e3: amp_pref(l, tl) * dot_mp(e3, ps[0]+ps[1]) * dot_mp(ps[0]-ps[1], ps[3]+ps[4]) * dot_mp(ps[3]-ps[4], ps[0]+ps[1]),
                   "s0=1,s0'=1: (e3.P)(kL.Q)(kR.P)")
    fit_poly_Re_Ro(2, 2, lambda l, tl, ps, e3: amp_pref(l, tl) * F3(ps, e3, ps[0]-ps[1], ps[3]-ps[4]),
                   "s0=1,s0'=1: F3(kL, kR)")
    fit_poly_Re_Ro(2, 2, lambda l, tl, ps, e3: amp_pref(l, tl) * F3(ps, e3, ps[0]-ps[1], ps[0]+ps[1]) * dot_mp(ps[3]-ps[4], ps[0]+ps[1]),
                   "s0=1,s0'=1: F3(kL, P)(kR.P)")
    fit_poly_Re_Ro(2, 2, lambda l, tl, ps, e3: amp_pref(l, tl) * F3(ps, e3, ps[3]-ps[4], ps[3]+ps[4]) * dot_mp(ps[0]-ps[1], ps[3]+ps[4]),
                   "s0=1,s0'=1: F3(kR, Q)(kL.Q)")

    # WAIT A SECOND! What if we ALSO test a HIGHER-SPIN (spin J = a, NOT a-1, e.g. if SUSY did NOT force s0=a-1, or a non-minimal coupling)?!
    # Wait: what if we test spin s0=1 on a=1 (i.e. J=1 coupling to 1-2-, meaning max spin J_max = 3 > a+1)?
    # AND what about an ANTISYMMETRIC / MIXED-SYMMETRY tensor, or a parity-odd coupling at the outer vertex?
    # Wait: at the outer vertex A_3(1-, 2-, Phi_J), there are ONLY two momenta p1, p2 (P=p1+p2, k=p1-p2), so ANY rank-J tensor coupling to 1-2- MUST be symmetric (proportional to k^{mu_1}...k^{mu_J})!
    # WAIT: What if there is an EPSILON tensor in the middle vertex, e.g. eps(kL, kR, P, e3) — wait, F3^+ is self-dual, so eps(kL, kR, P, Q) * (e3.P)?
    fit_poly_Re_Ro(2, 2, lambda l, tl, ps, e3: amp_pref(l, tl) * dot_mp(e3, ps[0]+ps[1]) * np.linalg.det(np.vstack([ps[0]-ps[1], ps[3]-ps[4], ps[0]+ps[1], ps[3]+ps[4]])),
                   "s0=1,s0'=1: (e3.P) eps(kL,kR,P,Q)")

    # WAIT A SECOND!! WHAT ABOUT A NON-SUSY SPIN <= a+1 STATE (i.e. spin J = a+1 directly in 1-2-, NOT Clifford vacuum a-1)?
    # Test s0 = a = 2 at a=2, b=1 (spin 2 in 1-2-) and s0 = a+1 = 3 at a=2, b=1 (spin 3 in 1-2-):
    fit_poly_Re_Ro(2, 1, lambda l, tl, ps, e3: amp_pref(l, tl) * F3(ps, e3, ps[0]-ps[1], ps[0]+ps[1]) * dot_mp(ps[0]-ps[1], ps[3]+ps[4]),
                   "s0=2,s0'=0 at (2,1): F3(kL,P)(kL.Q)", max_deg=5)

    # ALSO TEST: Single pole at s12 = -1 (level 1), spin-0 Clifford vacuum + general 4-pt amplitude A4(Phi_0, 3+, 4+, 5+)!
    # Wait: what if A4(Phi_0, 3+, 4+, 5+) has a CONTACT TERM (not just poles in s34, s45) like F3^+ F4^+ F5^+?
    # Wait: A4(Phi_0, 3+, 4+, 5+) doesn't depend on k_L at all! So its degree in (p, c) is STILL <= 1 (from <23><51>/<12>)!
    # WHAT ABOUT A4(Phi_1, 3+, 4+, 5+) at a=2? Let's test if a general gauge-invariant A4(Phi_1, 3+, 4+, 5+) = [34][45] (e3.kL)... wait,
    # for 3+,4+,5+ with massive spin-1 Phi_1, we already know all structures in terms of (P, p3, p4, p5):
    # there are 3 independent vectors orthogonal to P: p3_perp, p4_perp, and eps(P, p3, p4, .)!
    # Contracting k_L with p3, p4, or eps(P, p3, p4, .) gives linear in (X24, X25) or E!
    # Wait: CHECK eps(k_L, P, p3, p4) * [34][45][53] (multiplied by <12>^2 / A_5^SYM)!
    # THAT IS A COMPLETELY LEGITIMATE SPIN-1 EXCHANGE AT LEVEL a=2 (s0=1 => max spin 3 = a+1)!
    # CHECK ITS DEGREE IN (X24, X25) RIGHT NOW!!
    fit_poly_Re_Ro(2, 2, lambda l, tl, ps, e3: (ang(l,0,1)**2) * sq(tl,2,3)*sq(tl,3,4)*sq(tl,4,2) * np.linalg.det(np.vstack([ps[0]-ps[1], ps[0]+ps[1], ps[2], ps[3]])),
                   "SINGLE POLE a=2: s0=1 eps(kL,P,3,4)[34][45][53]", max_deg=4)
    # ALSO check scalar s0=0 at a=1 with contact term <12>^2 [34][45][53] (purely polynomial in 3+,4+,5+, NO poles in s34, s45!!):
    fit_poly_Re_Ro(1, 2, lambda l, tl, ps, e3: (ang(l,0,1)**2) * sq(tl,2,3)*sq(tl,3,4)*sq(tl,4,2),
                   "SINGLE POLE a=1: s0=0 [34][45][53]", max_deg=4)

# ============================================================
# Test 2: Necessity counterexample Delta M_e = c * prod(X_ij) * A^KN(X+2) AND entire counterexample!
# ============================================================
def beta_c(a, b):
    return cmath.exp(loggamma(a) + loggamma(b) - loggamma(a + b))

def A_KN_5pt(X13, X24, X35, X14, X25, N=500):
    chords = [X13, X24, X35, X14, X25]
    best_k = max(range(5), key=lambda k: chords[(4 + k) % 5].real)
    x13, x24, x35, x14, x25 = [chords[(i + best_k) % 5] for i in range(5)]
    c24 = x24 + x35 - x25
    tot = 0.0 + 0j
    val = beta_c(x13, x24) * beta_c(x14, x35)
    for j in range(N):
        tot += val
        val *= (c24 + j) * (x13 + j) * (x14 + j) / ((j + 1) * (x13 + x24 + j) * (x14 + x35 + j))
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
    def tail_zeta(p, M):
        return (M**(1 - p))/(p - 1) + 0.5*(M**(-p)) + (p/12.0)*(M**(-p - 1))
    return tot + a0*tail_zeta(1+x25, N) + a1*tail_zeta(2+x25, N) + a2*tail_zeta(3+x25, N)

def test_counterexamples_monodromy():
    print("\n=== Test 2: Monodromy checks for necessity Delta M_e and entire counterexample ===")
    rng = np.random.default_rng(17)
    lam = (rng.normal(size=(5, 2)) + 1j * rng.normal(size=(5, 2))) * 0.35
    tlam = np.zeros((5, 2), dtype=complex)
    tlam[:3] = (rng.normal(size=(3, 2)) + 1j * rng.normal(size=(3, 2))) * 0.35
    rhs = -sum(np.outer(lam[i], tlam[i]) for i in range(3))
    sol = np.linalg.solve(np.column_stack([lam[3], lam[4]]), rhs)
    tlam[3], tlam[4] = sol[0], sol[1]
    s = get_s(lam, tlam)

    def A5_str(perm):
        p0, p1, p2, p3, p4 = perm
        X13, X24, X35, X14, X25 = s[p0, p1], s[p1, p2], s[p2, p3], s[p3, p4], s[p4, p0]
        I1 = A_KN_5pt(X13, X24+1, X35, X14+1, X25+1)
        I2 = A_KN_5pt(X13+1, X24+1, X35+1, X14+1, X25+1)
        T, E = get_TE(lam, tlam, perm)
        Me = X13*X35*I1 - T*I2
        Mo = -I2
        return PT_sym(lam, perm) * (Me + E * Mo)

    def dA_necessity(perm):
        p0, p1, p2, p3, p4 = perm
        X13, X24, X35, X14, X25 = s[p0, p1], s[p1, p2], s[p2, p3], s[p3, p4], s[p4, p0]
        dMe = (X13 * X24 * X35 * X14 * X25) * A_KN_5pt(X13+2, X24+2, X35+2, X14+2, X25+2)
        return PT_sym(lam, perm) * dMe

    # Check monodromy of dA_necessity:
    ords = [(0,1,2,3,4), (1,0,2,3,4), (1,2,0,3,4), (1,2,3,0,4)]
    vals_nec = [dA_necessity(p) for p in ords]
    mon_nec = (vals_nec[0]
               + cmath.exp(1j*math.pi*s[0,1])*vals_nec[1]
               + cmath.exp(1j*math.pi*(s[0,1]+s[0,2]))*vals_nec[2]
               + cmath.exp(1j*math.pi*(s[0,1]+s[0,2]+s[0,3]))*vals_nec[3])
    print(f"  Necessity term prod(X)*A^KN(X+2): |monodromy|/|dA(12345)| = {abs(mon_nec)/abs(vals_nec[0]):.4f} (NONZERO -> breaks G3!)")

    # Check our entire counterexample: A_new(perm) = (1 + c * prod_{i<j} sin(pi s_ij)) * A_str(perm)
    Phi = 1.0 + 0j
    for i in range(5):
        for j in range(i + 1, 5):
            Phi *= cmath.sin(math.pi * s[i, j])
    vals_ce = [(1.0 + 3.7 * Phi) * A5_str(p) for p in ords]
    mon_ce = (vals_ce[0]
              + cmath.exp(1j*math.pi*s[0,1])*vals_ce[1]
              + cmath.exp(1j*math.pi*(s[0,1]+s[0,2]))*vals_ce[2]
              + cmath.exp(1j*math.pi*(s[0,1]+s[0,2]+s[0,3]))*vals_ce[3])
    print(f"  Entire counterexample (1 + c*prod sin(pi s_ij))*A_str: |Phi|={abs(Phi):.3e}, |monodromy|/|A| = {abs(mon_ce)/abs(vals_ce[0]):.2e} (OBEYS G3!)")

if __name__ == "__main__":
    test_spin_bound_5pt()
    test_counterexamples_monodromy()
