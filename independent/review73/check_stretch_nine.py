"""Independent checks for STRETCH.md and NINE.md. Usage: python -B -X utf8 check_stretch_nine.py"""
import numpy as np
from math import pi, sqrt, gamma, lgamma, log
from scipy.integrate import quad
from scipy.special import eval_gegenbauer, ellipk, kve, gamma as sp_gamma, loggamma


def check_stretch_lemma():
    print("=== 1. STRETCH.md Lemma & Polarisations ===")
    # K0 = (4 pi^2 alpha')^k g^4 / (2^10 pi^7 alpha'^2)
    # With g_d^2 = 2 (2 pi)^(d-3) alpha'^((d-4)/2) g_s (tr T^a T^b = 1/2), kappa_10^2 = (2 pi)^7 alpha'^4 g_s^2 / 2
    alpha, gs = 1.3, 0.7
    kappa10_sq = 0.5 * (2 * pi) ** 7 * alpha ** 4 * gs ** 2
    for d in (10, 9, 8, 4):
        k = 10 - d
        g_sq = 2.0 * (2 * pi) ** (d - 3) * alpha ** ((d - 4) / 2.0) * gs
        K0 = (4 * pi ** 2 * alpha) ** k * g_sq ** 2 / (2 ** 10 * pi ** 7 * alpha ** 2)
        print(f"  d={d} (k={k}): K0/kappa10^2 = {K0 / kappa10_sq:.12f}")

    # Verify d=4 coefficient 3/(8 pi^4) and Cohn-Elkies 0.103
    v6 = pi ** 3 / 6.0
    K0_4_coeff = (4 * pi ** 2) ** 6 / (2 ** 10 * pi ** 7)  # coeff of alpha'^4 g^4
    hh_coeff = K0_4_coeff / (v6 * (2 * pi) ** 6)           # coeff of nu g^4 / alpha'^2
    print(f"  d=4 HH coeff: {hh_coeff:.10f} vs 3/(8 pi^4) = {3 / (8 * pi ** 4):.10f}")
    ce_coeff = K0_4_coeff * 5.17 / (2 * pi) ** 6
    print(f"  d=4 CE coeff (A6=5.17): {ce_coeff:.6f} (text: 0.103)")

    # Check t8 F^4 for e1=e2 perp e3=e4 vs e1=e2=e3=e4 in d=4 (all orthogonal to momenta)
    rng = np.random.default_rng(42)
    eta = np.diag([-1.0, 1.0, 1.0, 1.0, 1.0])  # 5D so we can compare both in one test
    P = 0.7
    E = 2.1
    # k1+k2 = (0, P, 0, 0, 0), k1 = (E, P/2, kx, 0, 0), k2 = (-E, P/2, -kx, 0, 0)
    # Wait: use physical s=-P^2 (t-channel scattering): k1, k4 incoming? Just pick massless k1..k4 with sum=0
    # k1 = (E, E, 0, 0, 0), k4 = (E, -E, 0, 0, 0), k2 = (-E, -E cos th, -E sin th, 0, 0), k3 = (-E, E cos th, E sin th, 0, 0)
    th = 0.83
    k1 = np.array([E, E, 0, 0, 0])
    k4 = np.array([E, -E, 0, 0, 0])
    k2 = np.array([-E, -E * np.cos(th), -E * np.sin(th), 0, 0])
    k3 = np.array([-E, E * np.cos(th), E * np.sin(th), 0, 0])
    dot = lambda a, b: float(a @ eta @ b)
    s = 2 * dot(k1, k2)
    t = 2 * dot(k1, k4)
    u = 2 * dot(k1, k3)
    # Check: P^2 = s (spacelike > 0), t < 0 (here incoming 1,4 so (k1+k4)^2 = -4 E^2 < 0)
    eA = np.array([0, 0, 0, 1.0, 0])
    eB = np.array([0, 0, 0, 0, 1.0])

    def t8F4(es):
        ks = [k1, k2, k3, k4]
        Fs = [np.outer(k, e) - np.outer(e, k) for k, e in zip(ks, es)]
        # F^mu_nu = F^{mu alpha} eta_{alpha nu}
        Fm = [F @ eta for F in Fs]
        tr2 = lambda i, j: np.trace(Fm[i] @ Fm[j])
        tr4 = lambda i, j, k, l: np.trace(Fm[i] @ Fm[j] @ Fm[k] @ Fm[l])
        return (-0.5 * (tr2(0, 1) * tr2(2, 3) + tr2(0, 2) * tr2(1, 3) + tr2(0, 3) * tr2(1, 2))
                + 2.0 * (tr4(0, 1, 2, 3) + tr4(0, 2, 1, 3) + tr4(0, 1, 3, 2)))

    v_perp = t8F4([eA, eA, eB, eB])
    v_same = t8F4([eA, eA, eA, eA])
    z = (t + s / 2.0) ** 2  # x = t - P^2/2 = t + (-s)/2; wait: s = +P^2 > 0, t+u = -s
    # Here k1+k2+k3+k4=0, s+t+u=0, x = (t-u)/2 = t + s/2, z = x^2
    print(f"  t8F4(perp): {v_perp:.8f} vs -tu = {-t * u:.8f} (z - s^2/4 = {z - s**2/4:.8f})")
    print(f"  t8F4(same): {v_same:.8f} vs z + 3 s^2/4 = {z + 0.75 * s**2:.8f}")

    # Check Koba-Nielsen average I(w; P, z=-P^4) - 1 at w=1.0 (use higher N to kill sin(pi x) endpoint discretization)
    def kn_avg(w, P, eta_z=1.0, N=32):
        q = np.exp(-pi * w)
        a = P * P
        t_val = P * P * (0.5 + 1j * sqrt(eta_z))
        a13 = -t_val
        a14 = -a - a13
        # Split 1D integrals vs 3D integral: (2 sin(pi x))^a has exact 1D integral Gamma(1+a)/Gamma(1+a/2)^2
        # Check the FULL 3D integral at N=24 and N=48 to see discretization vs true P-scaling
        x = (np.arange(N) + 0.5) / N
        x12, x34, rho = np.meshgrid(x, x, x, indexing='ij')

        def th1_ratio(z_arr):
            val = np.ones_like(z_arr)
            for n in range(1, 8):
                qn = q ** (2 * n)
                val = val * (1.0 - 2.0 * qn * np.cos(2 * pi * z_arr) + qn * qn)
            return val

        def th4_norm(z_arr):
            val = np.ones_like(z_arr)
            for n in range(1, 8):
                qn = q ** (2 * n - 1)
                val = val * (1.0 - 2.0 * qn * np.cos(2 * pi * z_arr) + qn * qn)
            return val

        # Multiply by exact Phi(a) / midpoint_avg(2 sin(pi x))^2 to eliminate 1D log-singularity quadrature error
        s_mid = ((2.0 * np.sin(pi * x)) ** a).mean()
        phi_1d = gamma(1.0 + a) / (gamma(1.0 + a / 2.0) ** 2)
        kn = ((2.0 * np.sin(pi * x12) * th1_ratio(x12)) * (2.0 * np.sin(pi * x34) * th1_ratio(x34))) ** a
        kn = kn * (th4_norm(rho + x12 - x34) * th4_norm(rho)) ** a13
        kn = kn * (th4_norm(rho + x12) * th4_norm(rho - x34)) ** a14
        return kn.mean() * (phi_1d / s_mid) ** 2

    print("  Koba-Nielsen I(w; P, z=-P^4) - 1 at w=1.0 (singularity-corrected, checking order in P^4):")
    for Pval in (0.2, 0.1, 0.05):
        diff = kn_avg(1.0, Pval, N=24) - 1.0
        print(f"    P={Pval:.2f}: I-1 = {diff.real:+.3e}{diff.imag:+.3e}j, (I-1)/P^4 = {diff.real/Pval**4:+.6f}")

    # Check 9D massless box at z = -eta P^4 vs z = -eps (scaling with |z|^(-1/2))
    # Toy model F(z) = (-t)^alpha + (-u)^alpha for alpha = 5/2 (since Im A ~ g^4 t^(5/2) in d=9)
    # Wait: compute actual derivative d/dz [(-t)^(5/2) + (-u)^(5/2)] at P=1, z = -delta
    print("  9D overlapping-cut model F(z) = (-t)^(5/2) + (-u)^(5/2), P=1, z=-delta:")
    Pval = 1.0
    for delta in (1e-2, 1e-4, 1e-6):
        h = delta * 1e-4
        def Fz(zval):
            y = sqrt(-zval)
            # t = P^2/2 + i y -> -t = e^{-i pi}(P^2/2 + i y), u = P^2/2 - i y -> -u = e^{+i pi}(P^2/2 - i y)
            r = sqrt((Pval ** 2 / 2) ** 2 + y ** 2)
            phi = np.arctan2(y, Pval ** 2 / 2)
            return 2.0 * (r ** 2.5) * np.cos(2.5 * (pi - phi))
        dF = (Fz(-delta + h) - Fz(-delta - h)) / (2 * h)
        print(f"    delta={delta:.0e}: dF/dz * sqrt(delta) = {dF * sqrt(delta):.6f}")


def check_stretch_gg_hh():
    print("\n=== 2. STRETCH.md Theorems GG & HH ===")
    # GG test: average of two incommensurate circles L1=1, L2=sqrt(2) with weights p, 1-p
    L1, L2 = 1.0, sqrt(2.0)
    w1, w2 = 0.6, 0.4
    # Open side: 2 delta(x) + sum_n (2 w1 delta(x - n L1) + 2 w2 delta(x - n L2) + neg)
    # Closed side: 2 (w1/L1 + w2/L2) + ... so 1/L = w1/L1 + w2/L2
    L_eff = 1.0 / (w1 / L1 + w2 / L2)
    l1 = min(L1, L2)
    n = np.arange(1, 3001)
    ell = np.concatenate([n * L1, n * L2])
    mult = np.concatenate([np.full_like(n, 2 * w1, dtype=float), np.full_like(n, 2 * w2, dtype=float)])
    mu = np.concatenate([2 * pi * n / L1, 2 * pi * n / L2])
    # r_i on closed side: (2/L_eff) r_i = 2 * (w1/L1) * 2 -> r_i = 2 * w1 * L_eff / L1
    r = np.concatenate([np.full_like(n, 2 * w1 * L_eff / L1, dtype=float),
                        np.full_like(n, 2 * w2 * L_eff / L2, dtype=float)])
    idx = np.argsort(mu)
    mu, r = mu[idx], r[idx]
    P = np.array([0.3, 1.0, 3.0])
    opened = 1.0 + (mult * np.exp(-np.outer(P, ell))).sum(1)
    closed = (2.0 / L_eff) * (1.0 / P + (r * P[:, None] / (P[:, None] ** 2 + mu ** 2)).sum(1))
    M_test = mu[:400]
    up = max(1.0 + r[mu <= m].sum() - L_eff * m / pi - L_eff / l1 for m in M_test)
    lo = min(1.0 + r[mu < m].sum() - L_eff * m / pi + L_eff / l1 for m in M_test)
    print(f"  Two-circle mix (L1=1, L2=sqrt2, L_eff={L_eff:.4f}, l1={l1:.3f}<=L_eff):")
    print(f"    open/closed = {np.round(opened / closed, 5)}, excess up={up:.4f}<=0, lo={lo:.4f}>=0")

    # HH Mellin transform of K(u) = -u^(k+1) G_k'(u; 1)
    # G_k(u; 1) = (2 pi)^(-k/2) u^(1 - k/2) K_{k/2 - 1}(u)
    # -G_k'(u; 1) = (2 pi)^(-k/2) u^(1 - k/2) K_{k/2}(u)  (since d/du [u^(-nu) K_nu(u)] = -u^(-nu) K_{nu+1}(u))
    print("  HH Mellin transform check:")
    for k in (2, 6):
        for t_val in (0.0, 1.5, 4.0):
            # K(u)/u = -u^k G_k'(u; 1) = (2 pi)^(-k/2) u^(1 + k/2) K_{k/2}(u)
            def integrand_re(u):
                return ((2 * pi) ** (-k / 2.0) * (u ** (1 + k / 2.0)) * kve(k / 2.0, u) * np.exp(-u)
                        * np.cos(t_val * log(u)))
            def integrand_im(u):
                return ((2 * pi) ** (-k / 2.0) * (u ** (1 + k / 2.0)) * kve(k / 2.0, u) * np.exp(-u)
                        * np.sin(t_val * log(u)))
            num = quad(integrand_re, 0, np.inf, limit=200)[0] + 1j * quad(integrand_im, 0, np.inf, limit=200)[0]
            exact = (2.0 ** (1j * t_val)) / (pi ** (k / 2.0)) * sp_gamma(k / 2.0 + 1.0 + 0.5j * t_val) * sp_gamma(1.0 + 0.5j * t_val)
            print(f"    k={k}, t={t_val:.1f}: num={num:.8f}, exact={exact:.8f}, err={abs(num - exact):.2e}")

    # HH: Check absolute divergence of KK sum on T^6 for separated D3-branes (y != 0)
    # Sum_{|n| <= R} |cos(2 pi n . y)| / (P^2 + (2 pi n)^2) in 6D
    y_vec = np.array([0.13, 0.27, 0.31, 0.07, 0.41, 0.19])
    P0 = 0.5
    print("  6D separated-brane KK sum (absolute vs signed) as cutoff R grows:")
    for R in (2, 4, 6):
        grid = np.arange(-R, R + 1)
        # Compute by shells to keep RAM tiny
        abs_sum = 0.0
        sig_sum = 0.0
        # Use 3D + 3D split for speed: n = (a, b)
        a = np.stack(np.meshgrid(grid, grid, grid, indexing='ij'), axis=-1).reshape(-1, 3)
        a2 = (a * a).sum(1)
        ay1 = a @ y_vec[:3]
        ay2 = a @ y_vec[3:]
        for i in range(len(a)):
            n2 = a2[i] + a2
            mask = (n2 > 0) & (n2 <= R * R)
            if not np.any(mask):
                continue
            ph = 2 * pi * (ay1[i] + ay2[mask])
            denom = P0 * P0 + (2 * pi) ** 2 * n2[mask]
            c = np.cos(ph)
            abs_sum += (np.abs(c) / denom).sum()
            sig_sum += (c / denom).sum()
        print(f"    R={R}: sum |cos|/(P^2+q^2) = {abs_sum:.4f} (~R^4), signed sum = {sig_sum:+.4f}")


def check_nine():
    print("\n=== 3. NINE.md Theorems EE, FF & d=8 ===")
    # Exact constants
    a1 = 65.0 / 24.0
    a2 = 26.0 / 3.0
    m2 = 4.0 / 21.0
    ee_c = a1 * a1 / (16.0 * a2)
    A_prime_ratio = a1 * sqrt(m2)
    ratio_bounds = 16.0 * a2 * m2
    start_M = 16.0 * a2 * sqrt(m2) / a1
    quad_excl_R = 4.0 * (A_prime_ratio ** 3) / (ee_c ** 2)
    quad_excl_lam0L = 3.0 * quad_excl_R
    print(f"  a1={a1:.6f}, a2={a2:.6f}, m2={m2:.6f}")
    print(f"  a1^2/(16 a2) = {ee_c:.8f} (text: .053 -> rounded UP by {(0.053/ee_c - 1)*100:.2f}%)")
    print(f"  A'/A = {A_prime_ratio:.6f} (text: 1.18), 1/sqrt(m2) = {1/sqrt(m2):.6f} (text: 2.3)")
    print(f"  bound ratio = {ratio_bounds:.4f} A^2 (text: 26 A^2), start M = {start_M:.4f} A/L (text: 22 A/L)")
    print(f"  pure M^2 exclusion: lambda0*L > {quad_excl_lam0L:.1f} A^3 (text: 1700 A^3 -> off by 4x!)")
    print(f"  8*a2/a1^2 = {8*a2/a1**2:.4f} (text: 9.5); circle h=6/pi={6/pi:.4f} -> {8*a2/a1**2 * 6/pi:.2f}, end h=24/pi={24/pi:.4f} -> {8*a2/a1**2 * 24/pi:.2f}")

    # Recompute +.46 sqrt(alpha') finite term in EE.1 using SHEET.md closed form for f_v(w) = 1 - f_s(w)
    # In SHEET.md: q = exp(-pi w), x = k^2 = (theta_2(q)/theta_3(q))^4, Y = (pi/(2 K(x)))^2 = 1/theta_3(q)^4
    def f_v_closed(w):
        if w < 1e-6:
            return 31.0 / 45.0
        q = np.exp(-pi * w)
        if w > 8.0:
            # Asymptotic expansion in q = exp(-pi w): x ~ 16 q - 128 q^2, Y ~ 1 - 8 q + 40 q^2 -> 2 f_v - 1 = 24/15 q = (8/5) q? Check directly!
            # Actually at w = 8, q = 1.2e-11, so 2 f_v - 1 ~ O(q) < 1e-10
            return 0.5
        # Use modular transformation for small w (w < 1): q_open = exp(-pi / w)
        if w < 1.0:
            qo = np.exp(-pi / w)
            k_arr = np.arange(1, 20)
            t3_o = 1.0 + 2.0 * (qo ** (k_arr * k_arr)).sum()
            t4_o = 1.0 + 2.0 * (((-1) ** k_arr) * (qo ** (k_arr * k_arr))).sum()
            t3 = t3_o / sqrt(w)
            t2 = t4_o / sqrt(w)
        else:
            k_arr = np.arange(1, 20)
            t3 = 1.0 + 2.0 * (q ** (k_arr * k_arr)).sum()
            t2 = 2.0 * (q ** ((k_arr - 0.5) ** 2)).sum()
        x = (t2 / t3) ** 4
        Y = 1.0 / (t3 ** 4)
        # Cancel 1 - Y = (t3^4 - 1)/t3^4 to avoid float cancellation for w in [3, 8]
        d = t3 ** 4 - 1.0
        # fs = [-1 + 16x - x^2 + 5(1+x)Y - 4 Y^2] / (45 x)
        # Let u = 1 - Y = d / t3^4: -1 + 5Y - 4Y^2 = u(3 - 4u), 16x + 5xY - x^2 = x(21 - 5u - x)
        u = d / (t3 ** 4)
        fs = (u * (3.0 - 4.0 * u) + x * (21.0 - 5.0 * u - x)) / (45.0 * x)
        return 1.0 - fs

    # Verify endpoints of f_v(w)
    print(f"  f_v(0.01)={f_v_closed(0.01):.8f} (31/45={31/45:.8f}), f_v(1)={f_v_closed(1.0):.8f}, f_v(5)={f_v_closed(5.0):.8f}")
    # Integrate smoothly on [0, 1] and [1, 2.8] (at v=2.8, w=7.84, 2 f_v - 1 < 1e-10)
    fin_term = sqrt(2.0) * (quad(lambda v: 2.0 * f_v_closed(v * v) - 1.0, 0, 1.0, limit=100)[0]
                            + quad(lambda v: 2.0 * f_v_closed(v * v) - 1.0, 1.0, 2.8, limit=100)[0])
    print(f"  EE.1 finite term coeff: {fin_term:.8f} (text: +.46)")

    # Check single heavy state counterexample: L = 100, mu = 1, r = 626 (pointwise vs averaged)
    def w9(p):
        return p ** 4 * (1 - p) ** 7 * (1 + 7 * p)
    norm9 = quad(w9, 0, 1)[0]
    m9 = lambda f: quad(lambda p: w9(p) * f(p), 0, 1)[0] / norm9
    r_pt = max((P * P + 1.0) * (100.0 / (2 * P) - 1.0 / (P * P)) for P in np.geomspace(0.01, 2.0, 200))
    r_avg = max((a1 * 100.0 / (2 * lam) - a2 / (lam * lam)) / m9(lambda p: 1.0 / ((lam * p) ** 2 + 1.0))
                for lam in np.geomspace(0.05, 2.0, 40))
    print(f"  Single heavy state at mu=1, L=100: pointwise r = {r_pt:.2f} (text: 626), averaged r = {r_avg:.2f}")

    # Check one-level-per-decade counterexample: mu_k = mu0 * 10^k, r_k = r0 * 10^k
    # Choose r0 / mu0 so average matches circle: circle has r=2 at step 2 pi -> density 1/pi
    # For 10^k, sum_{mu_k < M} r_k ~ (10/9) r_k; let's check optimal r0/mu0 for A
    ks = np.arange(-10, 15, dtype=float)
    mu_dec = 10.0 ** ks
    r_dec_unit = 10.0 ** ks
    # Scale by c so <sum r/(P^2+mu^2)> >= a1/(2 lam) - a2/lam^2 (for L=1, large lam -> A_min = max/min!)
    vals = [sum(ri * m9(lambda p: 1.0 / ((lam * p) ** 2 + mi * mi)) for mi, ri in zip(mu_dec, r_dec_unit)) * 2 * lam / a1
            for lam in np.geomspace(0.1, 10.0, 40)]
    print(f"  One-level-per-decade: ratio max/min of averaged force = {max(vals)/min(vals):.4f} (text: A = 1.07)")

    # CRITICAL CHECK: Partial-wave positivity WITH the actual z-subtraction kernel in d=9 and d=8!
    print("  Partial-wave positivity check WITH z-kernel (1 - P^2/(2t)) / ((z-z1)(z-z2)):")
    x, w = np.polynomial.legendre.leggauss(300)
    r_arr, w_arr = (x + 1.0) / 2.0, w / 2.0
    # Confirm P^5 fails in d=9 (S^5) as noted in NINE.md
    low_p5 = np.inf
    for ratio in (1.01, 1.5, 4.0, 25.0):
        l = np.arange(0, 60)[:, None]
        c1 = np.exp(loggamma(l + 4) - loggamma(l + 1) - loggamma(4))
        wave = eval_gegenbauer(l, 2.0, 1.0 - 2.0 * (r_arr ** 2) / ratio) / c1
        base5 = w_arr * (r_arr ** 5) * ((1.0 - r_arr) ** 7) * (1.0 + 7.0 * r_arr)
        low_p5 = min(low_p5, (base5 * wave).sum(1).min())
    print(f"    d=9 (S^5) with P^5 (unscaled): min={low_p5:+.3e} (negative, confirms NINE.md)")

    for dim, p_pow, geg_alpha in ((9, 4, 2.0), (8, 3, 1.5)):
        low_no_ker = np.inf
        low_jac = np.inf
        low_z_small = np.inf
        low_z_eq = np.inf
        worst_info = None
        for ratio in (1.001, 1.05, 1.2, 1.5, 2.0, 4.0, 10.0, 50.0, 500.0):
            l = np.arange(0, 80)[:, None]
            P2_over_t = (r_arr ** 2) / ratio
            c1 = np.exp(loggamma(l + 2 * geg_alpha) - loggamma(l + 1) - loggamma(2 * geg_alpha))
            wave = eval_gegenbauer(l, geg_alpha, 1.0 - 2.0 * P2_over_t) / c1
            base = w_arr * (r_arr ** p_pow) * ((1.0 - r_arr) ** 7) * (1.0 + 7.0 * r_arr)
            v0 = (base * wave).sum(1)
            jac = 1.0 - 0.5 * P2_over_t
            v1 = (base * jac * wave).sum(1)
            for frac, tag in ((0.2, 'small'), (1.0, 'edge')):
                t_val = ratio * (frac ** 2)
                P2 = (r_arr * frac) ** 2
                z = (t_val - 0.5 * P2) ** 2
                ker = jac * ((t_val ** 2 + 1.0) / (z + 1.0)) ** 2
                vz = (base * ker * wave).sum(1)
                mval = vz.min()
                if tag == 'small':
                    low_z_small = min(low_z_small, mval)
                else:
                    if mval < low_z_eq:
                        low_z_eq = mval
                        worst_info = (ratio, int(np.argmin(vz)), mval)
            low_no_ker = min(low_no_ker, v0.min())
            low_jac = min(low_jac, v1.min())
        print(f"    d={dim} (S^{dim-4}, P^{p_pow}) [unscaled]: no_ker={low_no_ker:+.2e}, jac_only={low_jac:+.2e}, "
              f"lam=0.2*lam0={low_z_small:+.2e}, lam=lam0={low_z_eq:+.2e} (worst: ratio={worst_info[0]}, l={worst_info[1]})")


if __name__ == '__main__':
    check_stretch_lemma()
    check_stretch_gg_hh()
    check_nine()
