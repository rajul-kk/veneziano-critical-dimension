"""Independent numerical verification of the analytic building blocks of Theorem 14."""
import numpy as np
import mpmath as mp

mp.mp.dps = 30


def k_N(xi, N=8):
    """Compute k_N(xi) = 1 - exp(-q) * sum_{i<N} q^i / i!, q = xi^{-1/4} (principal branch)."""
    if xi == 0:
        return mp.mpc(1)
    q = mp.power(xi, -mp.mpf('0.25'))
    s = mp.mpc(0)
    term = mp.mpc(1)
    for i in range(N):
        s += term
        term = term * q / (i + 1)
    return 1 - mp.exp(-q) * s


def test_k_N():
    """Item (a): test boundedness on cut plane, global decay bound, flatness at 0, y^2 smoothness."""
    print("=== TEST A: k_N(xi) properties ===")
    N = 8
    # 1. Cut plane boundedness & global bound |k_N(xi)| <= |xi|^{-N/4} / N!
    max_val = mp.mpf(0)
    max_ratio = mp.mpf(0)
    for r_exp in np.linspace(-4, 4, 17):
        r = mp.power(10, r_exp)
        for angle in [0, 0.5, 1.5, 2.5, 3.0, 3.141, -3.141]:
            xi = r * mp.exp(1j * angle)
            val = k_N(xi, N)
            av = abs(val)
            if av > max_val:
                max_val = av
            bound = mp.power(r, -mp.mpf(N) / 4) / mp.factorial(N)
            ratio = av / bound
            if ratio > max_ratio:
                max_ratio = ratio
    print(f"  N={N}: max |k_N| on cut plane grid = {float(max_val):.6f}")
    print(f"  N={N}: max |k_N(xi)| / (|xi|^(-N/4)/N!) = {float(max_ratio):.6f} (must be <= 1)")
    assert max_ratio <= mp.mpf('1.0000001')

    # 2. Flatness at 0 along various rays in cut plane (including near cut)
    for angle in [0.0, 1.5, 3.14]:
        errs = []
        for x in [1e-4, 1e-5, 1e-6, 1e-7, 1e-8]:
            xi = x * mp.exp(1j * angle)
            errs.append(float(abs(k_N(xi, N) - 1)))
        print(f"  Flatness |k_8(x e^{{i*{angle}}}) - 1| at x=1e-4..1e-8: {[f'{e:.3e}' for e in errs]}")

    # 3. Check k_N(x * y^2) along imaginary axis y = i*v (approaching from Re y > 0)
    print("  Check y -> i*v limit of k_8(x * y^2) at x=1e-4, v=1e-2:")
    y_pos = mp.mpc('1e-12', '1e-2')
    y_neg = mp.mpc('1e-12', '-1e-2')
    v_pos = k_N(mp.mpf('1e-4') * y_pos**2, N)
    v_neg = k_N(mp.mpf('1e-4') * y_neg**2, N)
    print(f"    y=1e-12+0.01i: k_8 - 1 = {complex(v_pos - 1):.3e}")
    print(f"    y=1e-12-0.01i: k_8 - 1 = {complex(v_neg - 1):.3e} (conjugate diff: {float(abs(v_pos - mp.conj(v_neg))):.2e})")
    assert abs(v_pos - mp.conj(v_neg)) < 1e-25


def bump_eta(s, a=0.5, A=1.5):
    """Smooth compactly supported even real function: 1 on [-a, a], 0 outside [-A, A]."""
    s = np.abs(s)
    res = np.zeros_like(s, dtype=float)
    res[s <= a] = 1.0
    mask = (s > a) & (s < A)
    t = (s[mask] - a) / (A - a)
    # Standard C^infty transition: f(t) = exp(-1/(1-t)) / (exp(-1/(1-t)) + exp(-1/t))
    e1 = np.exp(-1.0 / (1.0 - t))
    e2 = np.exp(-1.0 / t)
    res[mask] = e1 / (e1 + e2)
    return res


_KERNEL_CACHE = {}


def build_eta_hat_grid(Delta=0.0, a=0.25, A=1.75, u_max=300.0, n_u=18001):
    """Compute (1/(2*pi)) * int_{-A}^A eta(s) * exp(s*Delta) * exp(i*s*u) ds on a u-grid."""
    key = (round(float(Delta), 10), a, A, u_max, n_u)
    if key in _KERNEL_CACHE:
        return _KERNEL_CACHE[key]
    n_s = 800
    s = np.linspace(-A, A, n_s)
    ds = s[1] - s[0]
    w_s = bump_eta(s, a, A) * np.exp(s * Delta)
    u = np.linspace(-u_max, u_max, n_u)
    du = u[1] - u[0]
    kernel = np.empty(n_u, dtype=np.complex128)
    chunk = 2000
    for i in range(0, n_u, chunk):
        uc = u[i:i + chunk]
        kernel[i:i + chunk] = (ds / (2.0 * np.pi)) * (np.exp(1j * np.outer(uc, s)) @ w_s)
    _KERNEL_CACHE[key] = (u, du, kernel)
    return u, du, kernel


def k_N_vec(xi, N=8):
    """Vectorised numpy k_N(xi) on cut plane."""
    xi = np.asarray(xi, dtype=np.complex128)
    out = np.ones_like(xi)
    nz = xi != 0
    q = np.power(xi[nz], -0.25)
    s = np.zeros_like(q)
    term = np.ones_like(q)
    for i in range(N):
        s += term
        term = term * q / (i + 1)
    out[nz] = 1.0 - np.exp(-q) * s
    return out


def smooth_eval(func, Y, sigma0=None, a=0.25, A=1.75):
    """Evaluate smoothed entire function F_tilde(Y) for F in H^infty(Re Y > 0)."""
    sigma = np.real(Y)
    omega = np.imag(Y)
    if sigma0 is None:
        sigma0 = max(sigma, 0.5)
    Delta = sigma0 - sigma
    u, du, kernel = build_eta_hat_grid(Delta=Delta, a=a, A=A, u_max=300.0, n_u=18001)
    vals = func(sigma0 + 1j * (omega + u))
    return np.sum(vals * kernel) * du


def test_smoothing():
    """Item (b): test smoothing entireness, Taylor preservation at x=0 (incl. Re Y < 0 and y^2), Regge limit, products."""
    print("\n=== TEST B: Smoothing properties (Method A & B, Re Y < 0, y^2, Regge) ===")
    # 0. Sanity check: smoothing a polynomial P(Y) = Y^2 - 3Y + 2 returns P(Y) identically even at Re Y < 0!
    poly = lambda z: z**2 - 3*z + 2
    for Y in [1.5 + 0.7j, -2.0 + 1.3j, 0.0]:
        val = smooth_eval(poly, Y, sigma0=1.0)
        err = abs(val - poly(Y))
        print(f"  Poly reproduction at Y={Y}: err={err:.3e}")
        assert err < 1e-6, f"Polynomial reproduction failed at {Y}: err={err}"

    # 1. Flatness at x -> 0 for smoothed k_8(x*Y) at Re Y > 0, Re Y = 0, Re Y < 0
    for Y in [1.2 + 0.5j, 0.0 + 2.0j, -1.5 + 0.7j]:
        errs = []
        for x in [1e-4, 1e-5, 1e-6, 1e-7]:
            val = smooth_eval(lambda z: k_N_vec(x * z, 8), Y, sigma0=1.0)
            errs.append(abs(val - 1.0))
        print(f"  |k_8_tilde(x; Y={Y}) - 1| for x=1e-4..1e-7: {[f'{e:.3e}' for e in errs]}")
        assert errs[-1] < 1e-7

    # 2. Flatness at x -> 0 for smoothed k_8(x*y^2) at y=0, y=1.5, y=-1.2+0.5j (NO sqrt(x) term!)
    for y in [0.0, 1.5, -1.2 + 0.5j]:
        errs = []
        for x in [1e-4, 1e-6, 1e-8, 1e-10]:
            val = smooth_eval(lambda z: k_N_vec(x * z**2, 8), y, sigma0=1.0)
            errs.append(abs(val - 1.0))
        print(f"  |k_8_sq_tilde(x; y={y}) - 1| for x=1e-4..1e-10: {[f'{e:.3e}' for e in errs]}")
        assert errs[-1] < 1e-7

    # 3. Product smoothing (Method A): (y^2 * k_12(x*y^2))_tilde -> y^2 as x -> 0 (incl. y=0, y=-1+i)
    for y in [0.0, 1.5, -1.0 + 1.0j]:
        errs = []
        for x in [1e-6, 1e-8, 1e-10, 1e-12]:
            val = smooth_eval(lambda z: (z**2) * k_N_vec(x * z**2, 12), y, sigma0=1.0)
            errs.append(abs(val - y**2))
        print(f"  Method A |(y^2 k_12(x y^2))_tilde - y^2| at y={y} (x=1e-6..1e-12): {[f'{e:.3e}' for e in errs]}")
        assert errs[-1] < 1e-6

    # 4. Regge limit of smoothed k_8(x * lambda * eta) at fixed xi = lambda * x
    xi = 1.5
    eta0 = 0.7
    target = float(np.real(k_N_vec(xi * eta0, 8)))
    vals = []
    for lam in [1e1, 1e2, 1e3, 1e4]:
        x = xi / lam
        v = smooth_eval(lambda z: k_N_vec(x * z, 8), lam * eta0, sigma0=lam * eta0)
        vals.append(abs(v - target))
    print(f"  Regge limit |k_8_tilde(xi/lam; lam*eta) - k_8(xi*eta)| at lam=10..1e4: {[f'{e:.3e}' for e in vals]}")
    assert vals[-1] < 1e-6


def chi_cut(x):
    """Smooth cutoff chi(x): 1 on [0, 1/3], 0 on [2/3, inf)."""
    x = np.asarray(x, dtype=float)
    res = np.zeros_like(x)
    res[x <= 1.0 / 3.0] = 1.0
    mask = (x > 1.0 / 3.0) & (x < 2.0 / 3.0)
    t = (x[mask] - 1.0 / 3.0) / (1.0 / 3.0)
    e1 = np.exp(-1.0 / (1.0 - t))
    e2 = np.exp(-1.0 / t)
    res[mask] = e1 / (e1 + e2)
    return res


def test_p_b():
    """Item (c): test p_b poles, residue, Regge limit for Re Y_b < 0 and Re Y_b > 2, and growth at -R."""
    print("\n=== TEST C: Dressed propagator p_b ===")
    # Use unsmoothed k_8 for fast high-precision Mellin check (smoothing agrees in Regge limit & at x=0)
    # Formula valid for ALL Y_b != 0: p_b(Y_b; Y') = 1/Y_b + int_0^1 x^{Y_b - 1} (chi(x) k_8(x Y') - 1) dx
    def p_b_val(Yb, Yp, N=8):
        # Integrate on [0, 1] using change of variable x = exp(-t) for t in [0, inf)
        def integrand(t):
            x = mp.exp(-t)
            if x >= mp.mpf(2) / 3:
                h = mp.mpc(0)
            elif x <= mp.mpf(1) / 3:
                h = k_N(x * Yp, N)
            else:
                u = (x - mp.mpf(1) / 3) * 3
                e1 = mp.exp(-1 / (1 - u))
                e2 = mp.exp(-1 / u)
                h = (e1 / (e1 + e2)) * k_N(x * Yp, N)
            return mp.exp(-Yb * t) * (h - 1)
        # Note: for x -> 0 (t -> inf), h - 1 = O(exp(-c exp(t/4))), super-exponential decay!
        val = mp.quad(integrand, [0, 1, 5, 20, 60])
        return 1 / Yb + val

    # 1. Check pole at Y_b = 0 (residue = 1) and NO poles at Y_b = -1, -2
    Yp = mp.mpf('1.7')
    eps = mp.mpf('1e-6')
    res0 = eps * p_b_val(eps, Yp)
    val_m1 = p_b_val(mp.mpf('-1'), Yp)
    val_m2 = p_b_val(mp.mpf('-2'), Yp)
    print(f"  Res at Y_b=0: {float(mp.re(res0)):.10f} (expected 1)")
    print(f"  Finite at Y_b=-1: {float(mp.re(val_m1)):.6f}; at Y_b=-2: {float(mp.re(val_m2)):.6f}")
    assert abs(res0 - 1) < 1e-4

    # 2. Check Regge limit lambda^{Y_b} p_b(Y_b; lambda) for Re Y_b in (-2, 1) including negative & complex!
    for Yb in [mp.mpf('0.4'), mp.mpc('0.4', '0.9'), mp.mpf('-0.5'), mp.mpc('-0.5', '1.1'), mp.mpf('-1.5')]:
        ratios = []
        for lam in [1e2, 1e3, 1e4]:
            v = p_b_val(Yb, mp.mpf(lam))
            ratios.append(complex(mp.power(lam, Yb) * v))
        print(f"  lam^{{Yb}} p_b(Yb={Yb}; lam) at 1e2..1e4: {[f'{r.real:.5f}{r.imag:+.5f}j' for r in ratios]}")
        assert abs(ratios[-1] - ratios[-2]) / abs(ratios[-1]) < 1e-4

    # 3. Check saturation at lambda^{-2} (NOT lambda^{-Re Y_b}) when Re Y_b = 3.5 > N/4 = 2!
    # Since k_8(xi) = xi^{-2}/8! * (1 - O(xi^{-1/4})), convergence of lam^2 * p_b is O(lam^{-1/4}).
    Yb = mp.mpf('3.5')
    def chi_int(x):
        if x <= mp.mpf(1) / 3:
            c = mp.mpf(1)
        elif x >= mp.mpf(2) / 3:
            c = mp.mpf(0)
        else:
            u = (x - mp.mpf(1) / 3) * 3
            e1 = mp.exp(-1 / (1 - u))
            e2 = mp.exp(-1 / u)
            c = e1 / (e1 + e2)
        return c * mp.power(x, Yb - 3)
    target_sat = mp.quad(chi_int, [0, mp.mpf(1)/3, mp.mpf(2)/3]) / mp.factorial(8)
    vals_sat = [float(mp.re(mp.power(lam, 2) * p_b_val(Yb, mp.mpf(lam)))) for lam in [1e2, 1e4, 1e6, 1e8]]
    print(f"  Saturation check at Y_b=3.5 (N=8): lam^2 * p_b at 1e2..1e8 = {[f'{v:.6e}' for v in vals_sat]}")
    print(f"    Exact asymptotic target (1/8!)*int chi(x) x^{{0.5}} dx = {float(target_sat):.6e}")
    assert abs(vals_sat[-1] - float(target_sat)) / float(target_sat) < 2e-2

    # 4. Check super-exponential growth as Y_b = -R -> -inf vs exact Gamma(8+4R)/(7!*(-R)) * Yp^R
    print("  Growth of |p_b(-R; 1.7)| for R = 1, 2, 4, 6:")
    for R in [1, 2, 4, 6]:
        v = abs(p_b_val(mp.mpf(-R), Yp))
        exact_asymp = abs(mp.gamma(8 + 4 * R) / (mp.factorial(7) * R) * mp.power(Yp, R))
        print(f"    R={R}: |p_b(-R)| = {float(v):.6e}, Gamma(8+4R)/(7!R)*Yp^R = {float(exact_asymp):.6e}")


def A4_series(Ys, Yt, r):
    """Compute A_4(Ys, Yt) via the convergent tower sum (exact for all Ys, Yt != 0,-1,-2,...)."""
    if r == 0:
        return mp.gamma(Ys) * mp.gamma(Yt) / mp.gamma(Ys + Yt)
    # Use _3F_2(Ys, Yt, r; Ys+Yt, r+1; 1) * Beta(Ys, Yt)
    return (mp.gamma(Ys) * mp.gamma(Yt) / mp.gamma(Ys + Yt)) * mp.hyper([Ys, Yt, r], [Ys + Yt, r + 1], 1)


def test_A4_asymptotics():
    """Item (e): test A_4(Ys, lambda) asymptotics for Re Ys <= 0, complex Ys, Ys = 1, Ys > 1."""
    print("\n=== TEST E: A_4(Ys, lambda) asymptotics (incl. Re Ys <= 0 and complex) ===")
    r = mp.mpf('0.7')
    for Ys in [mp.mpf('0.4'), mp.mpc('0.4', '1.3'), mp.mpc('0.0', '1.2'),
               mp.mpf('-0.5'), mp.mpc('-0.5', '0.8'), mp.mpf('-1.4'), mp.mpf('1.5')]:
        c_regge = mp.gamma(Ys) * mp.gamma(1 - Ys) * mp.gamma(1 + r) / mp.gamma(1 + r - Ys)
        c_fixed = r / (Ys - 1)
        errs = []
        for lam in [1e2, 1e4, 1e6]:
            val = A4_series(Ys, mp.mpf(lam), r)
            asymp = c_regge * mp.power(lam, -Ys) + c_fixed / lam
            errs.append(float(abs(val - asymp) / abs(asymp)))
        print(f"  r=0.7, Ys={str(Ys):14s}: rel err vs (c*lam^-Ys + r/((Ys-1)lam)) at 1e2..1e6 = {[f'{e:.2e}' for e in errs]}")
        assert errs[-1] < 1e-4

    # Check Ys = 1: log(lambda)/lambda behaviour!
    print("  Special point Ys = 1 (excluded by Re Ys < 1): lam * A_4(1, lam) / (r * log(lam)):")
    for lam in [1e2, 1e4, 1e6]:
        val = A4_series(mp.mpf(1), mp.mpf(lam), r)
        ratio = float(mp.re(lam * val / (r * mp.log(lam))))
        print(f"    lam={lam:.0e}: ratio = {ratio:.6f}")


if __name__ == "__main__":
    test_k_N()
    test_smoothing()
    test_p_b()
    test_A4_asymptotics()
