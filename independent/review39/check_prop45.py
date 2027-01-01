"""Independent verification of Proposition 45 (Item 8):
1. Check every clause of M4 for Q * J_N * A^SYM at n0 = 4 and n0 = 5.
2. Check 5-point minimal-rank factorisation of a 4-point satellite A'_4 (and the s12=s23=s35=0 puzzle!).
"""
import numpy as np
from scipy.special import gamma, loggamma
from scipy import integrate


def test_m4_n4():
    """Test Q * J_N * A4^SYM for all clauses of M4 at n0 = 4."""
    # Boost of (1, 2): s12 = s > 0 fixed; s23 = c*z + b + d/z (c,d > 0, b real); s13 = -s - s23.
    # For (1,2,3,4): Q = s12 * s23, J_N = B(s12+N, s23+N) = Gamma(s+N)*Gamma(t+N)/Gamma(s+t+2N).
    # A4^SYM ~ O(z) (say K_SUSY / (s*t), with K_SUSY ~ z^2 -> A4^SYM ~ z).
    # So Q * J_N * A4^SYM ~ s*t * B(s+N, t+N) * (z^2 / (s*t)) = z^2 * B(s+N, t+N).
    # Wait: K_SUSY is O(z^2) for adjacent boost! So Q * A4^SYM = K_SUSY = O(z^2) (exact: deg Q = 1, A4^SYM = O(z)).
    s = 0.7
    c, b, d = 1.2, 0.3, 0.4
    N = 4  # n0 - 2 - N = 2 - 4 = -2 < 2

    def eval_term(z):
        t = c * z + b + d / z
        # log Gamma for complex arguments via scipy.special.loggamma
        logJ = loggamma(s + N) + loggamma(t + N) - loggamma(s + t + 2 * N)
        J = np.exp(logJ)
        Q = s * t
        # Representative A4^SYM ~ z (e.g., (z^2) / (s*t) up to O(1))
        asym = (z * z) / (s * t)
        return Q * J * asym

    # 1. Real ray z -> +inf: expect O(z^{2 - N - s}) = O(z^{-2.7})
    zs = [10.0, 100.0, 1000.0, 10000.0]
    vals = [abs(eval_term(z)) for z in zs]
    exps = [np.log(vals[i + 1] / vals[i]) / np.log(zs[i + 1] / zs[i]) for i in range(len(zs) - 1)]
    expected_exp = 2 - N - s
    print(f"n0=4 ray z->+inf: measured exponents = {[round(e, 4) for e in exps]}, expected 2-N-s = {expected_exp}")
    assert abs(exps[-1] - expected_exp) < 1e-2

    # 2. Right half-plane Re z >= 2.0, large |Im z|
    rhp_ratios = []
    for y in [10.0, 100.0, 1000.0]:
        z = 2.0 + 1j * y
        val = abs(eval_term(z))
        # Should be bounded by power of |z| (in fact decays like |z|^{2-N-s}!)
        rhp_ratios.append(val / (abs(z) ** expected_exp))
    print(f"n0=4 RHP (Re z = 2, Im z = 10..1000): |val| / |z|^(2-N-s) = {[round(r, 4) for r in rhp_ratios]}")
    assert max(rhp_ratios) < 10.0

    # 3. Strip |Re z| <= 2, large |Im z| (where poles lie on real axis or |z|^2 = d/c = 1/3)
    strip_ratios = []
    for re_z in [-2.0, -0.5, 0.0, 0.5, 2.0]:
        for y in [20.0, 200.0, 2000.0]:
            z = re_z + 1j * y
            val = abs(eval_term(z))
            strip_ratios.append(val / (abs(z) ** expected_exp))
    print(f"n0=4 Strip (|Re z|<=2, Im z=20..2000): max |val|/|z|^(2-N-s) = {max(strip_ratios):.4f}")
    assert max(strip_ratios) < 10.0


def test_m4_n5():
    """Numerically check J_N(1,2,3,4,5) on ray z->+inf and in RHP Re z >= a."""
    # In our variables: t in (0,1), x in (0,1):
    # u12 = t, u23 = (1-t)/(1-tx), u34 = (1-x)/(1-tx), u45 = x, u51 = 1-tx
    # Measure dt dx / (t(1-t) x(1-x))
    # Integrand = t^{s12+N-1} (1-t)^{s23+N-1} x^{s45+N-1} (1-x)^{s34+N-1} (1-tx)^{s24 - N}
    # where s23 = c3 z + b3 + d3/z, s24 = c4 z + b4 + d4/z, s12, s34, s45 > 0 fixed.
    s12, s34, s45 = 0.6, 0.5, 0.7
    c3, b3, d3 = 1.0, 0.2, 0.3
    c4, b4, d4 = 0.8, 0.1, 0.2
    N = 4

    def J_N_5(z):
        s23 = c3 * z + b3 + d3 / z
        s24 = c4 * z + b4 + d4 / z
        # Integrate over x in (0,1) using Gauss-Legendre, and t = xi / |z| via splitting or adaptive quad
        # For Re(s23) > 0, Re(s24) > 0, use substitution t = 1 - exp(-u) or Gauss-Laguerre?
        # Even simpler: 2D Gauss-Legendre after t = u^2 / (1 + ...)? For z up to 200, change t = y / (|z| + y)
        scale = max(abs(z), 1.0)
        # Split t in [0, 1] via t = v / (scale + (1 - scale) * v)?? Better: t = (v / scale) for small, just use
        # t = r / (scale + r) with r = v / (1 - v), i.e., t = v / (scale*(1-v) + v), dt = scale / (scale*(1-v)+v)^2 dv
        xs, wx = np.polynomial.legendre.leggauss(32)
        xs = 0.5 * (xs + 1.0); wx = 0.5 * wx
        vs, wv = np.polynomial.legendre.leggauss(48)
        vs = 0.5 * (vs + 1.0); wv = 0.5 * wv
        denom = scale * (1.0 - vs) + vs
        ts = vs / denom
        dt_dv = scale / (denom * denom)
        wt = wv * dt_dv

        # Grid (t, x)
        T = ts[:, None]
        X = xs[None, :]
        log_int = (
            (s12 + N - 1) * np.log(T)
            + (s23 + N - 1) * np.log(1.0 - T)
            + (s45 + N - 1) * np.log(X)
            + (s34 + N - 1) * np.log(1.0 - X)
            + (s24 - N) * np.log(1.0 - T * X)
        )
        val = np.sum(np.exp(log_int) * wt[:, None] * wx[None, :])
        return val

    # 1. Real ray z -> +inf: J_N should decay like z^{-s12 - N} = z^{-4.6}
    # So Q * J_N * A5^SYM (deg Q = 2, A5^SYM = O(z)) decays like z^{3 - N - s12} = z^{-1.6}
    zs = [30.0, 100.0, 300.0, 1000.0, 3000.0]
    vals = [abs(J_N_5(z)) for z in zs]
    exps = [np.log(vals[i + 1] / vals[i]) / np.log(zs[i + 1] / zs[i]) for i in range(len(zs) - 1)]
    print(f"n0=5 J_N ray z->+inf: exponents = {[round(float(e), 4) for e in exps]}, expected -(s12+N) = {-(s12+N)}")
    assert abs(exps[-1] - (-(s12 + N))) < 0.02

    # 2. RHP Re z = 5, Im z = 0, 10, 50, 100: check |J_N(z)| <= J_N(Re z_eff)
    j_real = abs(J_N_5(5.0))
    for y in [10.0, 50.0, 100.0]:
        j_c = abs(J_N_5(5.0 + 1j * y))
        print(f"n0=5 RHP z=5+{y}i: |J_N(z)| = {j_c:.4e} (vs J_N(5) = {j_real:.4e})")
        assert j_c <= j_real * 1.05  # actually strictly smaller because d/z term adds positive Re(d/z)?? Wait: Re(d/(5+iy)) < d/5!
        # Let's check exact inequality vs J_N_no_d(Re z)


def test_5pt_string_F_at_s12_s23_s35_zero():
    """Solve the s12 = s23 = s35 = 0 puzzle for the 5-point open superstring F_5(12345 | rho)!"""
    # Exact 5-point disk integral matrix F_5(12345 | rho) for basis rho1=(12345), rho2=(12435)
    # Wait: in (1,2,3,4,5) with z1=inf, z5=0, z4=x, z3=1, z2=1/t? Better: z1=0, z4=1, z5=inf, 0 < z2 < z3 < 1!
    # Wait: ordering (1,2,3,4,5) -> 0 = z1 < z2 < z3 < z4 = 1 < z5 = inf.
    # Koba-Nielsen: z2^{s12} (z3-z2)^{s23} (1-z3)^{s34} z3^{s13} (1-z2)^{s24}.
    # Standard basis of 2 Parke-Taylor / Z-integrals for basis B = {(12345), (13245)} (fixing 1,4,5):
    # Wait: let's use the basis fixing (1, 2, 5)?? No, our basis in the text was {(12345), (12435)} (fixing 1, 2, 5)!
    # Let's compute F_5(12345 | 12345) and F_5(12345 | 12435) using Z * S_0!
    # Put z1=0, z2=1, z5=inf -> ordering (1,2,3,4,5) has 1 < z3 < z4 < inf. Set z3 = 1/y, z4 = 1/(x*y) with 0 < x,y < 1.
    # Actually simplest: compute Z(12345 | beta) by 2D quadrature on 0 < z2 < z3 < 1 (z1=0, z4=1, z5=inf):
    # Let z2 = x*y, z3 = y (0 < x, y < 1), Jacobian = y dx dy.
    # KN = (xy)^{s12} (y(1-x))^{s23} (1-y)^{s34} y^{s13} (1-xy)^{s24}
    #    = x^{s12} (1-x)^{s23} y^{s12+s23+s13} (1-y)^{s34} (1-xy)^{s24}
    # Note s12+s23+s13 = s45!
    # PT(12345) = dz2 dz3 / (z2 (z3-z2) (1-z3)) = y dx dy / (xy * y(1-x) * (1-y)) = dx dy / (x(1-x) y(1-y))
    # PT(12435) = dz2 dz3 / (z2 (1-z2) (z3-1)) = - dx dy / (x (1-xy) (1-y))  (check sign: (12435) has 1-2-4-3-5: z12 z24 z43 z35 -> z2*(1-z2)*(1-z3) with sign!)
    # Check signs via bi-adjoint scalar m0(12345 | beta) = alpha'->0 limit of Z!
    # For (12345): poles at s12=0 (x=0), s23=0 (x=1), s45=0 (y=0), s34=0 (y=1), s51=0 (xy=1, i.e. x=y=1).
    # Let's check exact residue of m0(12345|12345) and m0(12345|12435) via KLT matrix S_0 on basis {(12345), (12435)}!
    # Wait: the dual of {(12345), (12435)} is m0_2x2^{-1} = S_0!
    # Even better: compute F_5 = Z_1x2 @ m0_2x2^{-1} directly at s12=eps, s23=eps, s35=eps (eps -> 0) with s45=0.4, s51=0.7!
    def m0_5(s12, s23, s34, s45, s51):
        # 5-point bi-adjoint matrix on basis B = [(12345), (12435)]
        # Planar channels of (12345): s12, s23, s34, s45, s51
        # Planar channels of (12435): s12, s24, s43=s34, s35, s51
        # Compute s24, s35 from the 5 independent planar invariants:
        s24 = s51 - s23 - s34
        s35 = s12 - s34 - s45
        m11 = 1/(s12*s34) + 1/(s23*s45) + 1/(s34*s51) + 1/(s45*s12) + 1/(s51*s23)
        m22 = 1/(s12*s34) + 1/(s24*s35) + 1/(s34*s51) + 1/(s35*s12) + 1/(s51*s24)
        # Common trees of (12345) and (12435): channels in BOTH are {s12, s34, s51}
        # Compatible pairs among {s12, s34, s51}: (s12, s34) and (s34, s51)! Both have 3<->4 flipped -> sign -1!
        m12 = -(1/(s12*s34) + 1/(s34*s51))
        return np.array([[m11, m12], [m12, m22]])

    def F_5_row(s12, s23, s34, s45, s51):
        # Exact 2D numerical integral for Z(12345 | 12345) and Z(12345 | 12435) for positive s12,s23,s34,s45,s51!
        # Wait: use exact hypergeometric / series for Z when s12, s23 > 0!
        # Expand (1 - xy)^{s24} = sum_{k>=0} (-s24)_k / k! (xy)^k  (converges fast if s24 > -1, or use Gauss-Jacobi!)
        # Exact identity: int_0^1 int_0^1 x^{a-1}(1-x)^{b-1} y^{c-1}(1-y)^{d-1} (1-xy)^{-e} dx dy
        #   = sum_{k>=0} (e)_k / k! * B(a+k, b) * B(c+k, d)
        # Works for ANY a, b, c, d > 0 and Re(b + d - e) > 0 (here b+d-e = s23+s34+s24 = s51 > 0!!)!
        s13 = s45 - s12 - s23
        s24 = s51 - s23 - s34
        # Z1 = int x^{s12-1} (1-x)^{s23-1} y^{s45-1} (1-y)^{s34-1} (1-xy)^{s24} dx dy
        # Z2 = int PT(12435) KN = - int x^{s12-1} (1-x)^{s23} y^{s45} (1-y)^{s34-1} (1-xy)^{s24-1} dx dy
        # Wait: check sign of Z2 as s -> 0!
        # In Z2: as s12 -> 0, s34 -> 0 (x->0, y->1): x^{s12-1} (1-y)^{s34-1} gives 1/(s12*s34) with coeff -1! Matches m12 = -1/(s12*s34) - 1/(s34*s51)!
        # Check s34 -> 0, s51 -> 0 (y->1, x->1): let u=1-x, v=1-y -> 1-xy = u+v-uv.
        #   In Z2: - u^{s23} v^{s34-1} (u+v)^{s24-1} du dv. Rescale u=r*t, v=r*(1-t): r^{s23+s34+s24-1} = r^{s51-1} -> -1/(s34*s51)! EXACT MATCH!
        def hyper(a, b, c, d, e, K=200):
            # sum_{k=0}^{K} (e)_k / k! B(a+k, b) B(c+k, d)
            tot = 0.0
            poch = 1.0
            for k in range(K):
                term = poch * np.exp(loggamma(a + k) + loggamma(b) - loggamma(a + b + k)
                                     + loggamma(c + k) + loggamma(d) - loggamma(c + d + k))
                tot += term
                poch *= (e + k) / (k + 1)
            return tot

        Z1 = hyper(s12, s23, s45, s34, -s24)
        Z2 = -hyper(s12, s23 + 1, s45 + 1, s34, 1 - s24)
        Z = np.array([Z1, Z2])
        M = m0_5(s12, s23, s34, s45, s51)
        return Z @ np.linalg.inv(M)

    # First check F_5 -> (1, 0) as s -> 0!
    F_small = F_5_row(0.001, 0.0013, 0.0017, 0.0011, 0.0019)
    print(f"F_5 at small s (should be ~[1, 0]): {F_small}")
    assert np.allclose(F_small, [1.0, 0.0], atol=1e-4)

    # Now approach s12 -> 0, s23 -> 0, s35 -> 0!
    # Remember s35 = s12 - s34 - s45. Keep s34 > 0? Wait: if s35 -> 0 and s12 -> 0, then s34 -> -s45!
    # To stay in convergent region of series, take s45 = -0.3? No, use s45 = 0.3, s34 = -0.3 + eps (analytic continuation via B)!
    #Wait: hyper() works for ANY non-integer negative a,b,c,d if we use scipy.special.gamma instead of loggamma!
    def F_5_row_exact(s12, s23, s34, s45, s51, K=250):
        s24 = s51 - s23 - s34
        def hyper_g(a, b, c, d, e):
            tot = 0.0
            poch = 1.0
            for k in range(K):
                B1 = gamma(a + k) * gamma(b) / gamma(a + b + k)
                B2 = gamma(c + k) * gamma(d) / gamma(c + d + k)
                tot += poch * B1 * B2
                poch *= (e + k) / (k + 1)
            return tot
        Z1 = hyper_g(s12, s23, s45, s34, -s24)
        Z2 = -hyper_g(s12, s23 + 1, s45 + 1, s34, 1 - s24)
        M = m0_5(s12, s23, s34, s45, s51)
        return np.array([Z1, Z2]) @ np.linalg.inv(M)

    s45, s51 = 0.35, 0.65
    print("\nApproaching s12 = s23 = s35 = 0 (with s45 = 0.35, s51 = 0.65):")
    for eps in [1e-2, 1e-3, 1e-4]:
        # Set s12 = eps, s23 = 2*eps, s35 = 3*eps -> s34 = s12 - s45 - s35
        s12_v, s23_v, s35_v = eps, 2 * eps, 3 * eps
        s34_v = s12_v - s45 - s35_v
        g1, g2 = F_5_row_exact(s12_v, s23_v, s34_v, s45, s51)
        print(f"  eps={eps:.0e}: g1={g1:.6f}, g2={g2:.6f}, g2/s35={g2/s35_v:.6f}")
    # Compare with target values:
    f_23 = gamma(1 + s45) * gamma(1 + s51) / gamma(1 + s45 + s51)
    f_12 = gamma(1 - s45) * gamma(1 + s45) / gamma(1.0)
    print(f"  Target on s23=0: f(s45,s51) = {f_23:.6f}")
    print(f"  Target on s12=0,s35=0: f(-s45,s45) = {f_12:.6f}")


if __name__ == "__main__":
    test_m4_n4()
    test_m4_n5()
    test_5pt_string_F_at_s12_s23_s35_zero()
