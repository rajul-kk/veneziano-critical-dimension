"""Independent adversarial numerical and symbolic checks for the recheck of Theorems 14, 24, 25."""
import math
from fractions import Fraction
import mpmath as mp
import sympy as sp

mp.mp.dps = 30


def test_step6_A4_gamma_bound():
    """Test the A_4 tower series, Gamma ratio bound, and dominated convergence in Theorem 14 step 6."""
    print("=== Test 1: Theorem 14 Step 6 A_4 series and Gamma ratio bound ===")
    r = mp.mpf("0.7")
    test_Ys = [
        mp.mpc("0.5", "0"),
        mp.mpc("0.9", "0"),
        mp.mpc("0.4", "2.5"),
        mp.mpc("0.0", "1.7"),
        mp.mpc("-0.5", "0"),
        mp.mpc("-0.5", "3.0"),
        mp.mpc("-1.7", "0.8"),
        mp.mpc("-2.3", "-1.9"),
    ]
    for Ys in test_Ys:
        sig = mp.re(Ys)
        # Check asymptotic limit c(Ys) * lam^(-Ys)
        c_exact = mp.gamma(Ys) * mp.gamma(1 + r) * mp.gamma(1 - Ys) / mp.gamma(1 + r - Ys)
        max_ratio_over_bound = mp.mpf("0")
        for lam in [mp.mpf("50"), mp.mpf("500"), mp.mpf("5000")]:
            for k in [0, 1, 2, 5, 20, 100, 1000, 10000]:
                lhs = abs(mp.gamma(lam + k) / mp.gamma(Ys + lam + k))
                bound = (lam ** (-sig)) * ((1 + k) ** max(mp.mpf("0"), -sig))
                ratio = lhs / bound
                if ratio > max_ratio_over_bound:
                    max_ratio_over_bound = ratio
        # Compute A_4 via tower series at lam = 10000 (sum enough terms)
        lam = mp.mpf("10000")
        s = mp.mpc("0")
        for k in range(3000):
            term = (r / (r + k)) * mp.gamma(Ys + k) * mp.gamma(lam + k) / (mp.factorial(k) * mp.gamma(Ys + lam + k))
            s += term
        # Compare with exact 3F2 / Gauss integral or high-k tail
        pred = c_exact * (lam ** (-Ys))
        rel_err = abs(s - pred) / abs(pred)
        # Also test at lam = 1000 to verify convergence
        lam2 = mp.mpf("1000")
        s2 = mp.mpc("0")
        for k in range(2000):
            s2 += (r / (r + k)) * mp.gamma(Ys + k) * mp.gamma(lam2 + k) / (mp.factorial(k) * mp.gamma(Ys + lam2 + k))
        rel_err2 = abs(s2 - c_exact * (lam2 ** (-Ys))) / abs(c_exact * (lam2 ** (-Ys)))
        print(f"  Ys={Ys}: max(ratio/bound)={float(max_ratio_over_bound):.4f}, "
              f"rel_err(1e3)={float(rel_err2):.3e}, rel_err(1e4)={float(rel_err):.3e}")
        assert max_ratio_over_bound < 20, f"Bound failed at Ys={Ys}"
        assert rel_err < rel_err2, f"Not converging at Ys={Ys}"

    # Verify Ys = 1 diverges in the bound (max(Re Ys, 0) - 2 = -1, not summable)
    # and A_4(1, lam) ~ r log(lam)/lam
    lam = mp.mpf("5000")
    s1 = mp.nsum(lambda k: (r / (r + k)) / (lam + k), [0, mp.inf])
    print(f"  Ys=1 check: A_4(1, 5000) / (r*log(5000)/5000) = {float(s1 / (r * mp.log(lam) / lam)):.5f}")


def k_N(xi, N):
    q = xi ** mp.mpf("-0.25")
    s = mp.mpc("0")
    term = mp.mpc("1")
    for i in range(N):
        s += term
        term *= q / (i + 1)
    return 1 - mp.exp(-q) * s


def test_step2_smoothing_and_step6_P():
    """Test Step 2(ii)-(iii) on k_N(xY), k_N(xy^2), and Step 6 / Class 3 saturation."""
    print("\n=== Test 2: Step 2 smoothing & Step 6/Class 3 bounds ===")
    # Concrete real C_c^infty bump rho(s) = 1 on [-0.5, 0.5], supported in [-1.5, 1.5]
    def bump(t):
        if t <= 0:
            return mp.mpf("0")
        return mp.exp(-1 / t)

    def rho(s):
        a = abs(s)
        if a <= mp.mpf("0.5"):
            return mp.mpf("1")
        if a >= mp.mpf("1.5"):
            return mp.mpf("0")
        u = a - mp.mpf("0.5")  # in (0, 1)
        b1 = bump(1 - u)
        b2 = bump(u)
        return b1 / (b1 + b2)

    # Precompute K(Y) with numpy/complex128 for fast, accurate trapezoidal quadrature on [-1.5, 1.5]
    import numpy as np
    M_pts = 1200
    ds = 3.0 / M_pts
    s_grid = -1.5 + (np.arange(M_pts) + 0.5) * ds
    rho_vals = np.array([float(rho(mp.mpf(s))) for s in s_grid])

    def K_vec(Y_arr):
        return ds * np.exp(-np.outer(Y_arr, s_grid)) @ rho_vals

    T_max = 250.0
    N_tau = 4000
    dtau = 2 * T_max / N_tau
    tau_grid = -T_max + (np.arange(N_tau) + 0.5) * dtau

    Y_test = -1.3 + 0.7j
    K_shifted = K_vec(Y_test - 1j * tau_grid)
    for deg in [0, 1, 2]:
        val = (dtau / (2 * np.pi)) * np.sum(((1j * tau_grid) ** deg) * K_shifted)
        err = abs(val - Y_test ** deg)
        print(f"  Poly reproduction deg={deg} at Y={Y_test}: err={err:.3e}")
        assert err < 1e-5

    def kN_vec(xi_arr, N=8):
        q = xi_arr ** (-0.25)
        s = np.zeros_like(q)
        term = np.ones_like(q)
        for i in range(N):
            s = s + term
            term = term * q / (i + 1)
        return 1.0 - np.exp(-q) * s

    def kN_y2_boundary_vec(x, tau_arr, N=8):
        q = (x ** -0.25) * (np.abs(tau_arr) ** -0.5) * np.exp((-1j * np.pi / 4) * np.sign(tau_arr))
        s = np.zeros_like(q)
        term = np.ones_like(q)
        for i in range(N):
            s = s + term
            term = term * q / (i + 1)
        return 1.0 - np.exp(-q) * s

    for y_eval in [0.0 + 0.0j, -0.8 + 0.3j]:
        Ky = K_vec(y_eval - 1j * tau_grid)
        errs = []
        for x in [1e-6, 1e-8, 1e-10, 1e-12]:
            val = (dtau / (2 * np.pi)) * np.sum(kN_y2_boundary_vec(x, tau_grid, 8) * Ky)
            errs.append(float(abs(val - 1.0)))
        print(f"  |k_8~(x y^2) - 1| at y={y_eval} for x=1e-6,1e-8,1e-10,1e-12: {errs}")
        assert errs[-1] < 1e-6

    print("  Testing small-xi behaviour of smoothed (xY)^2 k_16(xY) at x=xi/lam, Y=lam:")
    K_itau = K_vec(1j * tau_grid)
    for xi in [0.01, 0.001]:
        for lam in [10.0, 1000.0]:
            z = xi - 1j * xi * tau_grid / lam
            val = (dtau / (2 * np.pi)) * np.sum((z ** 2) * kN_vec(z, 16) * K_itau)
            print(f"    xi={xi}, lam={lam}: val/xi^2 = {val.real/(xi**2):.6f} + {val.imag/(xi**2):.2e}i")

    # Check Class 3 saturation at Re Y_b = 2 (log factor!) and Re Y_b = 3 (lambda^-2)
    print("  Testing Class 3 decay of unsmoothed p_b(Y_b; lam) = int_0^(2/3) x^(Y_b-1) k_8(lam x) dx:")
    for Yb in [mp.mpf("1.5"), mp.mpf("2.0"), mp.mpf("3.0")]:
        vals = []
        for lam in [mp.mpf("100"), mp.mpf("1000"), mp.mpf("10000")]:
            I = mp.quad(lambda x: (x ** (Yb - 1)) * k_N(lam * x, 8), [0, mp.mpf("1") / lam, mp.mpf("2") / 3])
            if Yb == 2:
                scaled = I * (lam ** 2) / mp.log(lam)
            else:
                scaled = I * (lam ** min(Yb, mp.mpf("2")))
            vals.append(float(mp.re(scaled)))
        print(f"    Yb={float(Yb)}: scaled at lam=1e2,1e3,1e4 -> {vals}")


def test_theorem24_kinematics():
    """Symbolically verify the Theorem 24(b) 5-point kinematic identities."""
    print("\n=== Test 3: Theorem 24(b) 5-point kinematics ===")
    # Express dot products in terms of planar invariants X13, X14, X24, X25, X35 and m2
    # Planar vars: X13=(p1+p2)^2, X14=(p4+p5)^2, X24=(p2+p3)^2, X25=(p5+p1)^2, X35=(p3+p4)^2
    m2, a, b = sp.symbols("m2 a b")
    Y24, Y25, Y35 = sp.symbols("Y24 Y25 Y35")
    X13 = -m2 - a
    X14 = -m2 - b
    X24 = Y24 - m2
    X25 = Y25 - m2
    X35 = Y35 - m2
    # Pairwise 2 p_i.p_j from X_ij:
    # (p1+p2)^2 = -2m2 + 2p1.p2 => p1.p2 = (X13 + 2m2)/2
    p12 = (X13 + 2 * m2) / 2
    p23 = (X24 + 2 * m2) / 2
    p34 = (X35 + 2 * m2) / 2
    p45 = (X14 + 2 * m2) / 2
    p51 = (X25 + 2 * m2) / 2
    # Remaining 5 dot products from sum_j p_i.p_j = 0 (with p_i^2 = -m2):
    # p1.(p2+p3+p4+p5) = m2, etc.
    p13, p14, p24, p25, p35 = sp.symbols("p13 p14 p24 p25 p35")
    eqs = [
        p12 + p13 + p14 + p51 - m2,
        p12 + p23 + p24 + p25 - m2,
        p13 + p23 + p34 + p35 - m2,
        p14 + p24 + p34 + p45 - m2,
        p51 + p25 + p35 + p45 - m2,
    ]
    sol = sp.solve(eqs, [p13, p14, p24, p25, p35])
    # P = p1+p2, Q = p4+p5, kL = (p1-p2)/2, kR = (p4-p5)/2
    def dot(v1, v2):
        # vectors represented as dicts {i: coeff}
        table = {
            (1, 1): -m2, (2, 2): -m2, (3, 3): -m2, (4, 4): -m2, (5, 5): -m2,
            (1, 2): p12, (2, 3): p23, (3, 4): p34, (4, 5): p45, (1, 5): p51,
            (1, 3): sol[p13], (1, 4): sol[p14], (2, 4): sol[p24], (2, 5): sol[p25], (3, 5): sol[p35],
        }
        res = 0
        for i, ci in v1.items():
            for j, cj in v2.items():
                key = (min(i, j), max(i, j))
                res += ci * cj * table[key]
        return sp.simplify(res)

    P = {1: 1, 2: 1}
    Q = {4: 1, 5: 1}
    p3 = {3: 1}
    kL = {1: sp.Rational(1, 2), 2: -sp.Rational(1, 2)}
    kR = {4: sp.Rational(1, 2), 5: -sp.Rational(1, 2)}

    print("  P.Q   =", dot(P, Q))
    print("  P.p3  =", dot(P, p3))
    print("  Q.p3  =", dot(Q, p3))
    print("  kL.P  =", dot(kL, P))
    print("  kR.Q  =", dot(kR, Q))
    print("  kL^2  =", dot(kL, kL))
    print("  kR^2  =", dot(kR, kR))
    print("  kL.Q  =", dot(kL, Q))
    print("  kR.P  =", dot(kR, P))
    print("  kL.kR =", dot(kL, kR))
    assert dot(kL, P) == 0 and dot(kR, Q) == 0
    assert dot(P, Q).free_symbols.isdisjoint({Y24, Y25, Y35})
    assert sp.Poly(dot(kL, Q), Y24, Y25, Y35).total_degree() == 1
    assert sp.Poly(dot(kR, P), Y24, Y25, Y35).total_degree() == 1
    assert sp.Poly(dot(kL, kR), Y24, Y25, Y35).total_degree() == 1


def test_theorem25_satellite_and_limits():
    """Verify Theorem 25(a) satellite poles & Theorem 25 Limits K>=1 level 4 claim for r=-1/4,1/3,1/2,1,2."""
    print("\n=== Test 4: Theorem 25 satellite and K>=1 level 4 checks ===")
    c, Y24 = sp.symbols("c Y24")
    # Satellite B_-(c - Y24, Y24) = int_0^inf x^(c-Y24-1) (1+x)^(Y24-1) (-x)(1+x) dx
    # = - int_0^inf x^(c-Y24) (1+x)^Y24 dx = - Gamma(c-Y24+1) Gamma(-1-c) / Gamma(-Y24)
    B_sat_minus = -sp.gamma(c - Y24 + 1) * sp.gamma(-1 - c) / sp.gamma(-Y24)
    res_K1 = sp.simplify(sp.residue(B_sat_minus, c, -1))
    res_K0 = sp.simplify(sp.residue(B_sat_minus, c, 0))
    print(f"  Satellite B_- residue at c=-1 (K=1): {res_K1}")
    print(f"  Satellite B_- residue at c=0  (K=0): {res_K0}")
    assert res_K1 == 1 and res_K0 == Y24

    # Independent check of single-constant K>=1 pairing at levels <= 4 for r in {0, -1/4, 1/3, 1/2, 1, 2}
    # Use H4 symmetry (1 chart R_{a,b}(p,q,c) with R_{a,b}(p,q,c) = R_{b,a}(q,p,c)) to keep matrix small and fast!
    # Wait: if inconsistent WITH H4, let's check BOTH with H4 (if inconsistent, wait: H4 is MORE constraints, so
    # inconsistent without H4 implies inconsistent with H4, NOT vice versa! So we should test WITHOUT H4, just like pairing.py!)
    # Let's check using pairing.py's exact system OR build our own independent no-H4 solver!
    def rho(n, Y, r):
        num = Fraction(1)
        den = Fraction(1)
        for j in range(n):
            num *= (1 - Y + r + j)
            den *= (1 + r + j)
        return num / den

    def solve_K_ge_1_single_const(L, r_val, use_H4=True):
        """Build exact rational linear system for 5-pt pairing with single-constant Q+ loci, K >= 1."""
        # For each triangulation t in 0..4, chords (e_t, f_t) where cyclic chords are 0:(13), 1:(24), 2:(35), 3:(14), 4:(25)
        # Wait: standard 5-gon chords in cyclic order of pairs:
        # Let chords be labeled by i in 0..4: chord i = (i+1, i+3) mod 5.
        # Then chord i is compatible with i+2 and i+3 (mod 5)!
        # Triangulation t has chords (t, t+2) -> wait:
        # chord 0=(1,3), chord 1=(2,4), chord 2=(3,5), chord 3=(4,1)=(1,4), chord 4=(5,2)=(2,5).
        # Compatible pairs: (0,3)=(13,14), (1,4)=(24,25), (2,0)=(35,13), (3,1)=(14,24), (4,2)=(25,35).
        # Cyclic order of triangulations: T_t = (chord t, chord (t+3)%5).
        # Check: T_0=(13,14), T_1=(24,25), T_2=(35,13), T_3=(14,24), T_4=(25,35).
        # In T_0=(13,14): remaining chords are p=Y_24 (chord 1), q=Y_35 (chord 2), y=Y_25 (chord 4).
        # Degree bounds for R^{(t)}_{a,b}(p, q, y): deg_{p,y} <= a, deg_{q,y} <= b.
        # Wait: in (p, q, y), a monomial p^i q^j y^k satisfies i+k <= a and j+k <= b.
        # Reflection of T_0=(13,14) swaps 13 <-> 14 and p <-> q, keeping y fixed!
        # Let's index basis monomials (i, j, k) with i+k <= a, j+k <= b.
        def basis(a, b):
            return [(i, j, k) for k in range(min(a, b) + 1)
                    for i in range(a - k + 1)
                    for j in range(b - k + 1)]

        # Unknowns: for t in (0 if use_H4 else 0..4), 1 <= a <= L, 1 <= b <= L
        # (with H4: R_{a,b}(p,q,y) = R_{b,a}(q,p,y), so only a <= b, and if a==b only i<=j)
        var_map = {}
        n_vars = 0
        charts = [0] if use_H4 else list(range(5))
        for t in charts:
            for a in range(1, L + 1):
                for b in range(1, L + 1):
                    if use_H4 and a > b:
                        continue
                    for (i, j, k) in basis(a, b):
                        if use_H4 and a == b and i > j:
                            continue
                        var_map[(t, a, b, i, j, k)] = n_vars
                        n_vars += 1

        def eval_R_coeffs(t, a, b, p_val, q_val, y_val):
            """Return (dict var_idx -> coeff, const_val) for R^{(t)}_{a,b}(p, q, y)."""
            if a == 0:
                return {}, rho(b, q_val, r_val)
            if b == 0:
                return {}, rho(a, p_val, r_val)
            if use_H4:
                t_eff = 0
                if a > b:
                    a, b = b, a
                    p_val, q_val = q_val, p_val
            else:
                t_eff = t
            coeffs = {}
            for (i, j, k) in basis(a, b):
                val = (p_val ** i) * (q_val ** j) * (y_val ** k)
                if val == 0:
                    continue
                if use_H4 and a == b and i > j:
                    idx = var_map[(0, a, b, j, i, k)]
                else:
                    idx = var_map[(t_eff, a, b, i, j, k)]
                coeffs[idx] = coeffs.get(idx, Fraction(0)) + val
            return coeffs, Fraction(0)

        # Single-constant Q+ flips in each of the 5 cyclic positions:
        # Common chord is chord (t+3)%5 at level h in 0..L.
        # Flip chord t (level a) <-> chord (t+1)%5 (level d).
        # Let's check for t = 0: common chord is 3=(14) at level h.
        # T_0 = (0, 3) = (13, 14) with levels (a, h), variables (p=Y1, q=Y2, y=Y4) = (Y24, Y35, Y25).
        # T_3 = (3, 1) = (14, 24) with levels (h, d), variables (p'=Y2, q'=Y4, y'=Y0) = (Y35, Y25, Y13).
        # Wait: check T_3 = (chord 3, chord 1) = (14, 24)!
        # Cyclic shift of T_0=(13,14) by +3 gives (41, 42) = (14, 24)!
        # Under cyclic shift +3: 0->3, 1->4, 2->0, 3->1, 4->2!
        # Wait: check chords under cyclic shift of vertices +3 (1->4,2->5,3->1,4->2,5->3):
        # chord 0=(1,3)->(4,1)=3; chord 3=(1,4)->(4,2)=1!
        # chord 1=(2,4)->(5,2)=4; chord 2=(3,5)->(1,3)=0; chord 4=(2,5)->(5,3)=2!
        # So for T_3=(14,24), p'=chord 4=(25), q'=chord 0=(13), y'=chord 2=(35)!
        # Wait: verify! In T_3=(14,24), chord 14 cuts off (4,5) -> crossing chords are (35) and (13)?
        # Let's check which chords cross 14=(1,4): (2,5)=4 and (3,5)=2!
        # Which chords cross 24=(2,4): (1,3)=0 and (3,5)=2!
        # So p' (crosses 14 only) = (2,5)=4; q' (crosses 24 only) = (1,3)=0; y' (crosses both) = (3,5)=2!
        # YES! Look: in T_0=(0,3): p=1, q=2, y=4. Shift all chord indices by +3 mod 5:
        # T_3=(3,1): p'=4, q'=0, y'=2!
        # Single constant for flip 0 <-> 1 with common chord 3 at level h:
        # c = Y_0 + Y_1 - Y_3 = -a - d + h = -K.
        # For K >= 1: a + d = h + K >= h + 1!
        # Remaining free variables: Y_2 (q in T_0, y' in T_3) and Y_4 (y in T_0, p' in T_3).
        # Wait: in T_0, R^{(0)}_{a,h}(p=-d, q=Y2, y=Y4) has degree <= h in (Y2, Y4) (since a is fixed, wait:
        # deg in Y4 is <= min(a, h)? No, deg_{p,y} <= a and deg_{q,y} <= h, so total deg in (Y2, Y4) is <= h!).
        # In T_3, R^{(3)}_{h,d}(p'=Y4, q'=-a, y'=Y2) has total deg in (Y4, Y2) <= h!
        # So equating at (h+1)(h+2)/2 generic points (Y2, Y4) imposes exact polynomial equality!
        rows = []
        rhs = []
        flip_ts = [0] if use_H4 else list(range(5))
        for t in flip_ts:
            t2 = (t + 3) % 5
            for h in range(0, L + 1):
                for a in range(0, L + 1):
                    for d in range(0, L + 1):
                        K = a + d - h
                        if K < 1:
                            continue
                        # Sample (Y2, Y4) on triangle grid i+j <= h
                        for i in range(h + 1):
                            for j in range(h - i + 1):
                                y2 = Fraction(i + 1)
                                y4 = Fraction(j + 2)
                                cL, kL = eval_R_coeffs(t, a, h, Fraction(-d), y2, y4)
                                cR, kR = eval_R_coeffs(t2, h, d, y4, Fraction(-a), y2)
                                # cL - cR = kR - kL
                                diff = dict(cL)
                                for idx, v in cR.items():
                                    diff[idx] = diff.get(idx, Fraction(0)) - v
                                diff = {k: v for k, v in diff.items() if v != 0}
                                bval = kR - kL
                                if diff or bval != 0:
                                    rows.append(diff)
                                    rhs.append(bval)

        # Exact Gaussian elimination over Q
        # Pivot on columns
        pivots = {}  # col -> (dict_row, rhs_val)
        inconsistent = False
        for row, bval in zip(rows, rhs):
            r_cur = dict(row)
            b_cur = bval
            while r_cur:
                col = min(r_cur.keys())
                if col not in pivots:
                    # normalize
                    inv = Fraction(1) / r_cur[col]
                    r_cur = {k: v * inv for k, v in r_cur.items()}
                    b_cur *= inv
                    pivots[col] = (r_cur, b_cur)
                    break
                else:
                    factor = r_cur[col]
                    p_row, p_b = pivots[col]
                    for k, v in p_row.items():
                        nv = r_cur.get(k, Fraction(0)) - factor * v
                        if nv == 0:
                            r_cur.pop(k, None)
                        else:
                            r_cur[k] = nv
                    b_cur -= factor * p_b
            else:
                if b_cur != 0:
                    inconsistent = True
                    break
        return (None if inconsistent else n_vars - len(pivots)), n_vars, len(pivots)

    print("  Single-constant K>=1, WITH H4 (exact Q elimination):")
    for r_str in ["0", "1/2", "-1/4", "1/3", "1", "2"]:
        r_val = Fraction(r_str)
        dim3, nv3, rk3 = solve_K_ge_1_single_const(3, r_val, use_H4=True)
        dim4, nv4, rk4 = solve_K_ge_1_single_const(4, r_val, use_H4=True)
        print(f"    r={r_str:>4}: L<=3 -> dim={dim3} (vars={nv3}, rk={rk3}); L<=4 -> dim={dim4} (vars={nv4}, rk={rk4})")

    print("  Single-constant K>=1, WITHOUT H4 (exact Q elimination):")
    for r_str in ["0", "1/2", "-1/4", "1/3", "1", "2"]:
        r_val = Fraction(r_str)
        dim3, nv3, rk3 = solve_K_ge_1_single_const(3, r_val, use_H4=False)
        dim4, nv4, rk4 = solve_K_ge_1_single_const(4, r_val, use_H4=False)
        print(f"    r={r_str:>4}: L<=3 -> dim={dim3} (vars={nv3}, rk={rk3}); L<=4 -> dim={dim4} (vars={nv4}, rk={rk4})")


if __name__ == "__main__":
    test_step6_A4_gamma_bound()
    test_step2_smoothing_and_step6_P()
    test_theorem24_kinematics()
    test_theorem25_satellite_and_limits()
