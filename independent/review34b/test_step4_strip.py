"""Independent test of Step 4's strip argument at n=5:
1. F = F' R (right ratio rational) vs F = R F' (left ratio NOT rational!).
2. Exact poles of R(z): s_{2T} = -k (k>=1) and s'_{1T} = +k (i.e. s_{1T} = |T|K + k), NOT s_{1T} = -k!
3. Boundedness of F'(z) on half-strips |Im z| >= Y vs breakdown near z = 0^-.
4. Stirling ratio 1/det F(z) on vertical lines in the strip.
5. Limit z^{s12} F(z) -> M via dominated convergence on |arg z| < pi/2.
"""
import numpy as np
from scipy.integrate import dblquad
from scipy.special import gamma, loggamma

# At n=5, basis (5, 4, 3, 2, 1) and (5, 3, 4, 2, 1) (reversed of (1,2,3,4,5) and (1,2,4,3,5))
# Frame: z_5 = 0, z_2 = 1, z_1 = inf; integration coords u_3, u_4 in (0, 1).
# Chambers (rows pi):
#   row 0: (5, 4, 3, 2, 1) -> 0 < u_4 < u_3 < 1
#   row 1: (5, 3, 4, 2, 1) -> 0 < u_3 < u_4 < 1
# Wait: check reversed orderings!
#   (1, 2, 3, 4, 5) reversed is (5, 4, 3, 2, 1) -> z_5=0 < u_4 < u_3 < z_2=1 < z_1=inf.
#   (1, 2, 4, 3, 5) reversed is (5, 3, 4, 2, 1) -> z_5=0 < u_3 < u_4 < z_2=1 < z_1=inf.
# MSS forms (columns sigma) with z_5=0, z_2=1, z_1=inf:
#   col 0 (5, 4, 3, 2, 1): w_0 = (s_54 / u_4) * (s_53 / u_3 + s_43 / (u_3 - u_4)) du_4 du_3
#   col 1 (5, 3, 4, 2, 1): w_1 = (s_53 / u_3) * (s_54 / u_4 + s_34 / (u_4 - u_3)) du_3 du_4
# Wait: check orientation / signs of F_5 at s -> 0 (must give F(0) = I_2)!
# On 0 < u_4 < u_3 < 1: u_4 = t x, u_3 = t (0 < x < 1, 0 < t < 1), du_4 du_3 = t dx dt.
#   KN = t^{s_54 + s_53 + s_34} x^{s_54} (1-x)^{s_34} (1-t)^{s_23} (1-tx)^{s_24}.
#   Note s_54 + s_53 + s_34 = s_{345} = s_{12}!
#   w_0: (s_54 / (t x)) * (s_53 / t + s_34 / (t(1-x))) * t dx dt
#      = (1/t) [ s_54 s_53 / x + s_54 s_34 / (x(1-x)) ] dx dt.
#   As s -> 0: int_0^1 t^{s12-1} dt = 1/s12, int x^{s54-1} (1-x)^{s34} dx ~ 1/s54,
#   int x^{s54-1} (1-x)^{s34-1} dx ~ 1/s54 + 1/s34.
#   So F_{00}(0) = (1/s12) [ s_54 s_53 (1/s54) + s_54 s_34 (1/s54 + 1/s34) ] = (s_53 + s_34 + s_54)/s12 = 1!
#   And w_1 on 0 < u_4 < u_3 < 1: (s_53 / t) * (s_54 / (t x) - s_34 / (t(1-x))) * t dx dt
#      = (1/t) [ s_53 s_54 / x - s_53 s_34 / (1-x) ] dx dt.
#   As s -> 0: (1/s12) [ s_53 s_54 (1/s54) - s_53 s_34 (1/s34) ] = (s_53 - s_53)/s12 = 0!
# EXACT! F(0) = I_2!

def compute_F5(s53, s54, s34, s23, s24):
    """Compute 2x2 F_5(s) in coordinates (t, x) in (0,1)^2 when Re(s53,s54,s34) > 0 and Re(s23,s24) > -1."""
    s12 = s53 + s54 + s34
    # Change variables x = y^p? Better: for s53,s54,s34 > 1 and Re(s23,s24) > 0, integrands are smooth!
    # We'll choose s53, s54, s34 > 2 so t^{s12-1} x^{s54-1} (1-x)^{s34-1} vanishes at all boundaries!
    def eval_int(fn):
        re, _ = dblquad(lambda x, t: fn(t, x).real, 0.0, 1.0, 0.0, 1.0, epsabs=1e-11, epsrel=1e-11)
        im, _ = dblquad(lambda x, t: fn(t, x).imag, 0.0, 1.0, 0.0, 1.0, epsabs=1e-11, epsrel=1e-11)
        return re + 1j * im

    # Row 0: 0 < u_4 < u_3 < 1: u_4 = t x, u_3 = t
    def kn0(t, x):
        return (t**(s12 - 1.0)) * (x**s54) * ((1.0 - x)**s34) * ((1.0 - t)**s23) * ((1.0 - t*x)**s24)

    F00 = eval_int(lambda t, x: kn0(t, x) * (s54*s53/x + s54*s34/(x*(1.0 - x))))
    F01 = eval_int(lambda t, x: kn0(t, x) * (s53*s54/x - s53*s34/(1.0 - x)))

    # Row 1: 0 < u_3 < u_4 < 1: swap 3 <-> 4 (u_3 = t x, u_4 = t)
    def kn1(t, x):
        return (t**(s12 - 1.0)) * (x**s53) * ((1.0 - x)**s34) * ((1.0 - t)**s24) * ((1.0 - t*x)**s23)

    F10 = eval_int(lambda t, x: kn1(t, x) * (s54*s53/x - s54*s34/(1.0 - x)))
    F11 = eval_int(lambda t, x: kn1(t, x) * (s53*s54/x + s53*s34/(x*(1.0 - x))))

    return np.array([[F00, F01], [F10, F11]], dtype=np.complex128)


def det_F5_L1(s53, s54, s34, s23, s24):
    """Exact L1 determinant formula for 2x2 F_5."""
    s12 = s53 + s54 + s34
    # From momentum conservation at n=5:
    # s13 + s23 + s34 + s53 = 0 => s13 = -(s23 + s34 + s53)
    # s14 + s24 + s34 + s54 = 0 => s14 = -(s24 + s34 + s54)
    # s234 = s23 + s24 + s34; s134 = s13 + s14 + s34 = -(s23 + s24 + s34 + s53 + s54) = -s234 - s53 - s54
    # Wait: check s134 = s25! Let's verify: (p1+p3+p4)^2 = (p2+p5)^2 = s25.
    # And s234 = s15!
    s13 = -(s23 + s34 + s53)
    s14 = -(s24 + s34 + s54)
    s234 = s23 + s24 + s34
    s134 = s13 + s14 + s34
    # Basis (5, rho, 2, 1), rho in {(4,3), (3,4)}:
    # Numerator (planar in some ordering):
    #   {5,4}: m=1 (s54), {5,3}: m=1 (s53), {3,4}: m=1 (s34), {5,3,4}={1,2}: m=1 (s12),
    #   {2,3}: m=1 (s23), {2,4}: m=1 (s24), {2,3,4}: m=1 (s234)
    # Denominator ({1} U S, S subset {3,4}):
    #   {1,3}: m=1 (s13), {1,4}: m=1 (s14), {1,3,4}: m=1 (s134)
    num = (gamma(1+s54) * gamma(1+s53) * gamma(1+s34) * gamma(1+s12)
           * gamma(1+s23) * gamma(1+s24) * gamma(1+s234))
    den = gamma(1-s13) * gamma(1-s14) * gamma(1-s134)
    return num / den


def main():
    # Choose Step-4-like kinematics with s53, s54, s34 > 2 so quadrature is super fast & accurate
    s53 = 2.3
    s54 = 2.7
    s34 = 2.1
    s12 = s53 + s54 + s34  # 7.1
    c3, b3, d3 = 1.3, 0.4, 0.9
    c4, b4, d4 = 1.7, -0.3, 1.1

    def s_at(z, K=0):
        s23 = c3 * z + b3 + d3 / z + K
        s24 = c4 * z + b4 + d4 / z + K
        return s23, s24

    # 1. Verify det F5 against L1 first!
    z0 = 3.0 + 2.0j
    s23, s24 = s_at(z0, 0)
    F0 = compute_F5(s53, s54, s34, s23, s24)
    d_num = np.linalg.det(F0)
    d_L1 = det_F5_L1(s53, s54, s34, s23, s24)
    print(f"L1 check at z={z0}: rel err = {abs(d_num - d_L1)/abs(d_L1):.2e}")
    assert abs(d_num - d_L1) / abs(d_L1) < 1e-9

    # 2. Test F = F' R (right ratio: C = F^{-1} F', R = F'^{-1} F) vs F = R F' (left ratio: F F'^{-1})!
    #    For K = 1, C(s) = F(s)^{-1} F(s') MUST be a RATIONAL function of (s23, s24) (exact degree-2/3 rational)!
    #    Let's test at 6 values of s23 (holding s24 fixed) and check if C_ij and L_ij fit a low-degree rational function!
    #    Even simpler: at fixed s53, s54, s34, test the EXACT IBP matrix C(s) for K=1!
    #    Wait: C(s) is invariant under changing the INTEGRATION CONTOUR (row pi), while L(s) = F C^{-1} F^{-1} is NOT!
    #    EVEN BETTER: evaluate F(s) and F(s') at 8 points z_k with K=1 and check rational interpolation
    #    of C = F^{-1} F' (and R_right = F'^{-1} F) vs R_left = F F'^{-1}!
    print("\n=== Test 1: Right ratio R_right = F'^{-1} F vs Left ratio R_left = F F'^{-1} (K=1) ===")
    # Evaluate on a grid of real s23 (fixed s24 = 2.5) so we can check rational function in ONE variable s23!
    s24_fix = 2.5
    s23_vals = np.array([1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0])
    C_list = []
    Rright_list = []
    Rleft_list = []
    for s23_v in s23_vals:
        Fa = compute_F5(s53, s54, s34, s23_v, s24_fix)
        Fb = compute_F5(s53, s54, s34, s23_v + 1.0, s24_fix + 1.0)  # K = 1 shift
        C_list.append(np.linalg.inv(Fa) @ Fb)
        Rright_list.append(np.linalg.inv(Fb) @ Fa)
        Rleft_list.append(Fa @ np.linalg.inv(Fb))
    C_arr = np.array(C_list)
    Rright_arr = np.array(Rright_list)
    Rleft_arr = np.array(Rleft_list)

    # Check exact denominator of R_right vs R_left!
    # For K=1: det(F'^{-1} F) = det(F)/det(F'):
    #   num(det F)/num(det F') = 1 / [(1+s23)(1+s24)(1+s234)(2+s234)]
    #   den(det F')/den(det F) = (1-s13)(1-s14)(1-s134)(2-s134)
    # Wait: look at the poles of C = F^{-1} F' (moving s -> s+1):
    #   det C = det F' / det F = [(1+s23)(1+s24)(1+s234)(2+s234)] / [(1-s13)(1-s14)(1-s134)(2-s134)]!
    # Look at the DENOMINATOR of C(s): (1-s13)(1-s14)(1-s134)(2-s134) = (1+s23+s34+s53)(1+s24+s34+s54)...
    # Notice: for C = F^{-1} F', multiplying by D_C(s23) = (1 - s13)(1 - s134)(2 - s134) should give a POLYNOMIAL in s23 of degree <= 3!
    # And for R_right = C^{-1} = F'^{-1} F, multiplying by D_R(s23) = (1 + s23)(1 + s234)(2 + s234) should give a POLYNOMIAL in s23 of degree <= 3!
    # Let's test polynomial fit (degree 3) on D_R * R_right vs D_R * R_left!
    def check_poly_deg(x, y, deg):
        # Fit on first deg+1 points, measure max residual on remaining points!
        p = np.polyfit(x[:deg+1], y[:deg+1], deg)
        pred = np.polyval(p, x[deg+1:])
        return np.max(np.abs(pred - y[deg+1:])) / np.max(np.abs(y))

    D_C = np.array([(1 + s23_v + s34 + s53) * (1 + s23_v + s24_fix + s34 + s53 + s54) * (2 + s23_v + s24_fix + s34 + s53 + s54) for s23_v in s23_vals])
    D_R = np.array([(1 + s23_v) * (1 + s23_v + s24_fix + s34) * (2 + s23_v + s24_fix + s34) for s23_v in s23_vals])

    for i in range(2):
        for j in range(2):
            err_C = check_poly_deg(s23_vals, (D_C * C_arr[:, i, j]).real, 3)
            err_Rr = check_poly_deg(s23_vals, (D_R * Rright_arr[:, i, j]).real, 3)
            err_Rl = check_poly_deg(s23_vals, (D_R * Rleft_arr[:, i, j]).real, 3)
            # Also try higher degree (deg 5) on R_left just in case
            err_Rl5 = check_poly_deg(s23_vals, (D_R * Rleft_arr[:, i, j]).real, 5)
            print(f"  entry ({i},{j}): D_C*C deg3 err = {err_C:.2e} | D_R*R_right deg3 err = {err_Rr:.2e} | D_R*R_left deg3 err = {err_Rl:.2e}, deg5 err = {err_Rl5:.2e}")

    # 3. Also test general rational fit (Pade deg (4,4)) to R_left vs R_right to confirm R_left is genuinely TRANSCENDENTAL!
    #    Check off-diagonal entry (0, 1):
    def pade_err(x, y, deg_p, deg_q):
        # Solve sum_{a=0}^{deg_p} p_a x^a - y sum_{b=1}^{deg_q} q_b x^b = y on first deg_p+deg_q+1 pts
        m = deg_p + deg_q + 1
        A = np.zeros((m, m))
        for a in range(deg_p + 1):
            A[:, a] = x[:m]**a
        for b in range(1, deg_q + 1):
            A[:, deg_p + b] = -y[:m] * (x[:m]**b)
        sol = np.linalg.solve(A, y[:m])
        p_c = sol[:deg_p+1]
        q_c = np.concatenate([[1.0], sol[deg_p+1:]])
        # Evaluate on remaining points
        num = sum(p_c[a] * (x[m:]**a) for a in range(deg_p + 1))
        den = sum(q_c[b] * (x[m:]**b) for b in range(deg_q + 1))
        return np.max(np.abs(num/den - y[m:])) / np.max(np.abs(y))

    print(f"  Pade (3,3) on R_right(0,1): {pade_err(s23_vals, Rright_arr[:,0,1].real, 3, 3):.2e}")
    print(f"  Pade (3,3) on R_left (0,1): {pade_err(s23_vals, Rleft_arr[:,0,1].real, 3, 3):.2e}")
    print(f"  Pade (4,4) on R_left (0,1): {pade_err(s23_vals, Rleft_arr[:,0,1].real, 4, 4):.2e}")

    # 4. Check exact poles of R_right(s23) at K=1 AND check whether R_right has ANY pole at s13 = -1 vs s23 = -1!
    #    Look at D_R = (1 + s23)(1 + s234)(2 + s234)!!
    #    Let's check ALL poles of R_right for K=1:
    #    Are there ANY poles at s13 = -1 (i.e. s23 = 1 - s34 - s53 = -3.4) or at s13 = +1 or +2?!
    #    Wait: D_R * R_right was an EXACT polynomial of degree 3! That means R_right's ONLY poles in s23 are:
    #    s23 = -1, s234 = -1, s234 = -2!!
    #    WAIT A SECOND!! Check WHY there was NO pole at s'_{1T} = +k in R_right for K = 1?!
    #    OH!! Look at det C = det F' / det F = [(1+s23)(1+s24)(1+s234)(2+s234)] / [(1-s13)(1-s14)(1-s134)(2-s134)]!
    #    When you invert C to get R_right = C^{-1}:
    #    R_right = adj(C) / det(C)!!
    #    WAIT: adj(C) has poles at (1-s13), (1-s14), (1-s134), (2-s134), AND det(C) ALSO has (1-s13)(1-s14)(1-s134)(2-s134) in its DENOMINATOR,
    #    so in adj(C)/det(C), those factors CANCEL, leaving ONLY (1+s23)(1+s24)(1+s234)(2+s234) in the denominator of R_right??
    #    Wait: for 2x2 matrices, adj(C) has the SAME entries as C, so if C has pole 1/P, then adj(C) has 1/P while det(C) has 1/P -> cancels!
    #    WAIT: what if n = 6 (6x6 matrix), where adj(C) is 5x5 minors (can have 1/P^k with k > multiplicity of P in det(C))?!
    #    OR what if C has a pole at s'_{1T} = +k (i.e. 1 - s'_{1T} = 0, -1, ...) = s_{1T} = |T|K + k?!
    #    Notice: in det(C) = det(F') / det(F):
    #    Gamma(1 - s_{1T}) / Gamma(1 - s_{1T} + |T|K) = 1 / [(1 - s_{1T})(2 - s_{1T}) ... (|T|K - s_{1T})]!!
    #    Its poles are at s_{1T} = 1, 2, ..., |T|K (POSITIVE integers, NOT negative integers -k!!).
    #    Let's print the EXACT coefficients of D_R * R_right at K=1!
    print("\n=== Test 2: Exact rational structure of R_right (K=1) ===")
    for i in range(2):
        for j in range(2):
            p = np.polyfit(s23_vals[:4], (D_R * Rright_arr[:, i, j]).real[:4], 3)
            err = np.max(np.abs(np.polyval(p, s23_vals) - (D_R * Rright_arr[:, i, j]).real))
            print(f"  (D_R * R_right)[{i},{j}]: poly coeffs = {np.round(p, 5)}, max err = {err:.2e}")

    # 5. Check Stirling behavior of 1/det F(z) along vertical line Re z = -0.5, Im z = 10, 50, 200, 1000!
    print("\n=== Test 3: Stirling bound on 1/det F(z) on vertical strip line Re z = -0.5 (using loggamma) ===")
    def log_inv_det_F5(s53, s54, s34, s23, s24):
        s12 = s53 + s54 + s34
        s13 = -(s23 + s34 + s53)
        s14 = -(s24 + s34 + s54)
        s234 = s23 + s24 + s34
        s134 = s13 + s14 + s34
        log_num = (loggamma(1+s54) + loggamma(1+s53) + loggamma(1+s34) + loggamma(1+s12)
                   + loggamma(1+s23) + loggamma(1+s24) + loggamma(1+s234))
        log_den = loggamma(1-s13) + loggamma(1-s14) + loggamma(1-s134)
        return log_den - log_num

    ys = [10.0, 50.0, 200.0, 1000.0, 5000.0]
    log_vals = []
    for y in ys:
        z = -0.5 + 1j * y
        s23, s24 = s_at(z, 0)
        log_vals.append(log_inv_det_F5(s53, s54, s34, s23, s24).real)
    for k in range(len(ys) - 1):
        exp = (log_vals[k+1] - log_vals[k]) / np.log(ys[k+1] / ys[k])
        print(f"  y={ys[k]:6.1f}->{ys[k+1]:6.1f}: |1/det F| exponent = {exp:.6f} (predicted (n-3)!*s12 = {2*s12:.6f})")
        assert abs(exp - 2*s12) < 0.06 if ys[k] == 10.0 else abs(exp - 2*s12) < 0.005

    # 5b. Check that R_left = F F'^{-1} fails rational extrapolation to s23 = 15, while R_right matches to 1e-8!
    print("\n=== Test 3b: Extrapolate R_right vs R_left to s23 = 15.0 ===")
    s23_test = 15.0
    Fa = compute_F5(s53, s54, s34, s23_test, s24_fix)
    Fb = compute_F5(s53, s54, s34, s23_test + 1.0, s24_fix + 1.0)
    Rr_true = np.linalg.inv(Fb) @ Fa
    Rl_true = Fa @ np.linalg.inv(Fb)
    D_R_test = (1 + s23_test) * (1 + s23_test + s24_fix + s34) * (2 + s23_test + s24_fix + s34)
    p_Rr01 = np.polyfit(s23_vals[:4], (D_R * Rright_arr[:, 0, 1]).real[:4], 3)
    err_Rr_extrap = abs(np.polyval(p_Rr01, s23_test) / D_R_test - Rr_true[0, 1].real) / abs(Rr_true[0, 1].real)
    # Pade (4,4) fitted on s23_vals[:9] extrapolated to 15.0:
    def pade_eval(x_fit, y_fit, x_new, dp, dq):
        m = dp + dq + 1
        A = np.zeros((m, m))
        for a in range(dp + 1): A[:, a] = x_fit[:m]**a
        for b in range(1, dq + 1): A[:, dp + b] = -y_fit[:m] * (x_fit[:m]**b)
        sol = np.linalg.solve(A, y_fit[:m])
        num = sum(sol[a] * (x_new**a) for a in range(dp + 1))
        den = 1.0 + sum(sol[dp + b] * (x_new**b) for b in range(1, dq + 1))
        return num / den
    Rl_pred = pade_eval(s23_vals, Rleft_arr[:, 0, 1].real, s23_test, 4, 4)
    err_Rl_extrap = abs(Rl_pred - Rl_true[0, 1].real) / abs(Rl_true[0, 1].real)
    print(f"  At s23=15.0: R_right(0,1) exact deg-3 rational extrap err = {err_Rr_extrap:.2e}")
    print(f"  At s23=15.0: R_left (0,1) Pade (4,4)           extrap err = {err_Rl_extrap:.2e}")

    # 5c. Check A_4^string(2,1,3,4) has poles on z > 0 (showing M4's '1 and 2 exchanged' must use -z)!
    print("\n=== Test 3c: Check poles of F_4(s12, s13) for exchanged ordering (2,1,3,4) on Re z > 0 ===")
    # With s12 = 2.3, s23 = 1.5*z + 0.4 + 0.8/z, s13 = -s12 - s23 = -1.5*z - 2.7 - 0.8/z:
    # Poles of Gamma(1 + s13) at s13 = -k (k = 4, 5, 6, ...): solve 1.5 z^2 + (2.7 - k) z + 0.8 = 0
    for k in [4, 5, 10, 100]:
        roots = np.roots([1.5, 2.7 - k, 0.8])
        print(f"  s13 = -{k:3d}: positive real pole of A_4^string(2,1,3,4) at z = {max(roots):.5f}")

    # 6. Check breakdown of Re s'_{2j} > 0 near z = 0^- for any fixed K!
    print("\n=== Test 4: Breakdown of shift near z = 0^- in the strip |Re z| <= a ===")
    K = 10
    for eps in [1e-1, 1e-2, 1e-3]:
        z = -eps
        s23p, s24p = s_at(z, K)
        print(f"  K={K}, z={z:+.3f}: s'_{'{23}'} = {s23p.real:+.2f}, s'_{'{24}'} = {s24p.real:+.2f}")

if __name__ == "__main__":
    main()
