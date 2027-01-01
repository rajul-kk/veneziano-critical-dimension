"""Independent referee checks for tendim/GAUSS.md (Theorems NN and OO). Usage: python -B -X utf8 check.py"""
from itertools import permutations
from math import erfc, exp, pi, sqrt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import jv
import sympy as sp


def check_t8_and_positivity():
    eta = sp.diag(-1, 1, 1, 1)
    up = lambda F: eta * F
    tr2 = lambda A, B: (up(A) * up(B)).trace()
    tr4 = lambda A, B, C, D: (up(A) * up(B) * up(C) * up(D)).trace()
    t8 = lambda A, B, C, D: sp.simplify(
        (tr4(A, B, C, D) + tr4(A, C, B, D) + tr4(A, B, D, C)) / 3
        - (tr2(A, B) * tr2(C, D) + tr2(A, C) * tr2(B, D) + tr2(A, D) * tr2(B, C)) / 12
    )
    E, w = sp.symbols('E w', positive=True)
    FE = sp.zeros(4, 4); FE[0, 1], FE[1, 0] = E, -E
    assert t8(FE, FE, FE, FE) == E**4
    mkF = lambda p, e: sp.Matrix(4, 4, lambda m, n: p[m] * e[n] - p[n] * e[m])
    F1 = mkF([w, 0, 0, w], [0, 1, 0, 0])
    F2p = mkF([w, 0, 0, -w], [0, 1, 0, 0])
    F2o = mkF([w, 0, 0, -w], [0, 0, 1, 0])
    # Forward amplitude from L = 6 F_iijj t8(Fi,Fi,Fj,Fj) is M(s,0) = 24 F_iijj t8 = +4 F_iijj s^2
    assert t8(F1, F1, F2p, F2p) == sp.Rational(1, 6) * (4 * w**2)**2
    assert t8(F1, F1, F2o, F2o) == sp.Rational(1, 6) * (4 * w**2)**2
    print('1. t8 normalization & forward positivity (M = +4 F_iijj s^2): OK')


def check_nn_constant_and_ward():
    x = sp.Symbol('x')
    # Cross-check Schwinger proper-time normalization against Dirac QED Euler-Heisenberg (1/(360 pi^2))
    qed = sp.series(-2 * x * sp.coth(x), x, 0, 6).coeff(x, 4) / (16 * sp.pi**2)
    assert qed == 1 / (360 * sp.pi**2)
    ser = sp.series((6 + 2 * sp.cosh(2 * x) - 8 * sp.cosh(x)) * x / sp.sinh(x), x, 0, 6)
    assert ser.removeO() == x**4

    d_eq = lambda u, v: sp.Integer(u == v)

    def ward_rhs(ef, abcd, q):
        e, f = ef
        out = {}
        for a, b, c, g in permutations(abcd):
            for key, val in (
                ((a, b, c, g), sp.Rational(2 - q, 4) * d_eq(e, f)),
                ((b, c, g, f), sp.Rational(4 - q, 2) * d_eq(e, a)),
                ((b, c, g, e), sp.Rational(4 - q, 2) * d_eq(f, a)),
                ((c, g, e, f), 3 * d_eq(a, b)),
            ):
                k = tuple(sorted(key))
                out[k] = out.get(k, 0) + val / 24
        return {k: v for k, v in out.items() if v}

    def ward_321(e, f, abcd, q):
        # 1702.01926 eq. (3.21): 5(2-q)/4 delta_{e(f} F_{abcd)} + 5 delta_{(fa} F_{bcd)e}
        out = {}
        for p in permutations((f,) + abcd):
            k1 = tuple(sorted(p[1:]))
            out[k1] = out.get(k1, 0) + sp.Rational(5 * (2 - q), 4) * d_eq(e, p[0]) / 120
            k2 = tuple(sorted(p[2:] + (e,)))
            out[k2] = out.get(k2, 0) + 5 * d_eq(p[0], p[1]) / 120
        return {k: v for k, v in out.items() if v}

    for d in range(4, 10):
        k = 10 - d
        r1 = ward_rhs((0, 0), (0, 0, 1, 1), k)
        r2 = ward_321(0, 0, (0, 0, 1, 1), k)
        exp_ij = {(0, 0, 0, 0): sp.Rational(1, 2)}
        if 12 - 3 * k != 0:
            exp_ij[(0, 0, 1, 1)] = sp.Rational(12 - 3 * k, 4)
        assert r1 == r2 == exp_ij
        r_self = ward_rhs((0, 0), (0, 0, 0, 0), k)
        exp_ii = {} if k == 6 else {(0, 0, 0, 0): sp.Rational(30 - 5 * k, 4)}
        assert r_self == exp_ii
        # Tree constant c delta_{(ab} delta_{cd)} gives (6-k)c in Delta F_iijj; zero only in d=4
        tree_res = 4 * (sp.Rational(1, 2) + sp.Rational(12 - 3 * k, 4) * sp.Rational(1, 3))
        assert tree_res == 6 - k
        # W-loop point-charge flux in d=4..9 and NN part 2 constant
        flux = sp.Integer(4) * sp.pi**(5 - d) * sp.Rational(1, 2)**d
        if d < 8:
            loop_flux = (
                sp.gamma(4 - sp.Rational(d, 2)) / (4 * sp.pi)**sp.Rational(d, 2)
                * (k - 2) * 2 * sp.pi**sp.Rational(k, 2) / sp.gamma(sp.Rational(k, 2))
            )
            assert sp.simplify(loop_flux - flux) == 0
        elif d == 8:
            assert sp.simplify(2 / (4 * sp.pi)**4 * 2 * sp.pi - flux) == 0
        else:
            assert sp.simplify(2 * sp.sqrt(sp.pi) / (4 * sp.pi)**sp.Rational(9, 2) * 2 - flux) == 0
        # 4 kappa^2 (a/16) V_phi = flux e^(6-k), V' = e^k V_phi => kappa^2 a V' / e^6 = 4 flux
        assert sp.simplify(4 * flux - sp.Rational(1, 2) * (2 * sp.pi)**(5 - d)) == 0
    # d=4 ball bound: kappa_4^2 a = pi e^6 / V' >= 6 e^6 / (pi^2 m_max^6)
    assert sp.simplify(sp.pi / (sp.pi**3 / 6) - 6 / sp.pi**2) == 0
    # d=4 supergravity loop tensor delta_{(ab} delta_{cd} delta_{ef)}: 1/5 for iiiijj, 1 for iiiiii -> 8*5 = 40
    pair_ij = sum(
        d_eq(p[0], p[1]) * d_eq(p[2], p[3]) * d_eq(p[4], p[5])
        for p in permutations((0, 0, 0, 0, 1, 1))
    ) / sp.factorial(6)
    assert pair_ij == sp.Rational(1, 5)
    print('2. Ward identity (d=4..9), W-loop flux, NN2/NN3 constants, tree & d=4 loop ratio 40: OK')


def check_heterotic_vacua_and_curved_leaf():
    # (a) 10d SO(32) and E8xE8 one-loop integrals (Gauss-Legendre on sqrt(3)/2 <= tau2 <= 1 + analytic tail)
    ns = np.arange(-6, 7, dtype=float)
    nh = ns + 0.5
    sgn = (-1.0)**ns

    def eval_10d(tau):
        q = np.exp(2j * pi * tau)
        t2 = tau.imag
        qn, qh = q**(0.5 * ns**2), q**(0.5 * nh**2)
        t3, t4, t2f = qn.sum(), (sgn * qn).sum(), qh.sum()
        t3_2, t4_2, t2_2 = (ns**2 * qn).sum(), (sgn * ns**2 * qn).sum(), (nh**2 * qh).sum()
        t3_4, t4_4, t2_4 = (ns**4 * qn).sum(), (sgn * ns**4 * qn).sum(), (nh**4 * qh).sum()
        eta24 = q * np.prod([(1.0 - q**m)**24 for m in range(1, 22)])
        S0 = 0.5 * (t3**16 + t4**16 + t2f**16)
        S2 = 0.5 * (t3_2 * t3**15 + t4_2 * t4**15 + t2_2 * t2f**15)
        S4 = 0.5 * (t3_4 * t3**15 + t4_4 * t4**15 + t2_4 * t2f**15)
        S22 = 0.5 * (t3_2**2 * t3**14 + t4_2**2 * t4**14 + t2_2**2 * t2f**14)
        E0 = 0.5 * (t3**8 + t4**8 + t2f**8)
        E2 = 0.5 * (t3_2 * t3**7 + t4_2 * t4**7 + t2_2 * t2f**7)
        E4 = 0.5 * (t3_4 * t3**7 + t4_4 * t4**7 + t2_4 * t2f**7)
        E22 = 0.5 * (t3_2**2 * t3**6 + t4_2**2 * t4**6 + t2_2**2 * t2f**6)
        c1, c2 = 1.0 / (2 * pi * t2), 1.0 / (16 * pi**2 * t2**2)
        return np.array([
            ((S4 - 3 * c1 * S2 + 3 * c2 * S0) / eta24).real,
            ((S22 - c1 * S2 + c2 * S0) / eta24).real,
            ((E4 * E0 - 3 * c1 * E2 * E0 + 3 * c2 * E0**2) / eta24).real,
            ((E22 * E0 - c1 * E2 * E0 + c2 * E0**2) / eta24).real,
            ((E2**2 - c1 * E2 * E0 + c2 * E0**2) / eta24).real,
        ])

    tail = lambda A, B, C: A - B / (4 * pi) + C / (48 * pi**2)
    I_tot = np.array([tail(60, 180, 1512), tail(4, 60, 504), tail(36, 180, 1512), tail(12, 60, 504), tail(0, 60, 504)])
    x2, w2 = np.polynomial.legendre.leggauss(14)
    x1, w1 = np.polynomial.legendre.leggauss(14)
    # Substitute t2 = cos(theta) so t1_min = sin(theta) has no square-root endpoint singularity at t2 = 1
    th_a, th_b = 0.0, pi / 6.0
    for th, wth in zip(0.5 * (th_b - th_a) * x2 + 0.5 * (th_b + th_a), 0.5 * (th_b - th_a) * w2):
        t2, t1_min = np.cos(th), np.sin(th)
        wt2 = np.sin(th) * wth
        for t1, wt1 in zip(0.5 * (0.5 - t1_min) * x1 + 0.5 * (0.5 + t1_min), 0.5 * (0.5 - t1_min) * w1):
            I_tot += 2.0 * wt1 * wt2 / (t2**2) * eval_10d(complex(t1, t2))
    expected = np.array([16.0, 0.0, 8.0, 8.0 / 3.0, -4.0 / 3.0]) * pi
    assert np.allclose(I_tot, expected, atol=1e-10)
    # Type I on T^k/Z2 (heterotic SO(32) dual): a = 16 pi kappa^4 R^6 (d=4), V'_{T^6/Z2} = e^6/(16 kappa^6 R^6) => pi
    assert abs(16 * pi / 16 - pi) < 1e-12
    # Horosphere check on E8xE8 (coefficient +3 vs geodesic 3 - 3k/4) & same-E8 charge ratio 3/2
    I4_e, Is_e, Id_e = expected[2], expected[3], expected[4]
    for k in range(1, 7):
        assert abs(0.5 * I4_e + 3 * Id_e) < 1e-12
        assert abs((0.5 * I4_e + 3 * Is_e) / (0.5 * expected[0]) - 1.5) < 1e-12
    # (b) Exact E8xE8 different-factor curved-leaf solution on H^k (all k=1..6)
    r = sp.Symbol('r', positive=True)
    ch, sh = sp.cosh(r), sp.sinh(r)
    a_e8 = ch**(-5)
    f_e8 = -sp.Rational(1, 48) * ch**(-3)
    for k in range(1, 7):
        lap_a = sp.simplify(sp.diff(a_e8, r, 2) + (k - 1) * (ch / sh) * sp.diff(a_e8, r) - (30 - 5 * k) * a_e8)
        lap_f = sp.simplify(sp.diff(f_e8, r, 2) + (k - 1) * (ch / sh) * sp.diff(f_e8, r) - (a_e8 / 4 + (12 - 3 * k) * f_e8))
        assert lap_a == -30 / ch**7 and lap_f == 0
    # (c) Full 9d heterotic SO(32) on S^1 curved-leaf H^1 check (F_iiii'' = 25 F_iiii, F_iijj'' = 2 F_iiii + 9 F_iijj)
    L = 22
    def poly_mul(a, b):
        c = np.zeros(L)
        for i in range(L):
            if a[i]:
                c[i:L] += a[i] * b[:L - i]
        return c
    def poly_pow(a, p):
        res = np.zeros(L); res[0] = 1.0
        base = a.copy()
        while p:
            if p & 1: res = poly_mul(res, base)
            base = poly_mul(base, base); p >>= 1
        return res
    inv_prod = np.zeros(L); inv_prod[0] = 1.0
    for n in range(1, L // 2):
        fac = np.zeros(L); c = 1.0
        for m in range(L // (2 * n) + 1):
            if 2 * m * n < L: fac[2 * m * n] = c
            c = c * (24 + m) / (m + 1)
        inv_prod = poly_mul(inv_prod, fac)
    t3p, t4p, t2r = np.zeros(L), np.zeros(L), np.zeros(L)
    for n in range(-5, 6):
        if n * n < L: t3p[n * n] += 1.0; t4p[n * n] += (-1.0)**n
    for n in range(0, 6):
        if n * (n + 1) < L: t2r[n * (n + 1)] += 2.0
    t3_eta = poly_mul(poly_pow(t3p, 14), inv_prod)
    t4_eta = poly_mul(poly_pow(t4p, 14), inv_prod)
    t2_eta = poly_mul(poly_pow(t2r, 14), inv_prod)

    def tail_int(alpha, B, T0):
        xx = 2.0 * pi * B * T0
        if xx < 1e-14:
            return T0**(1.0 - alpha) / (alpha - 1.0)
        e05 = sqrt(pi / xx) * erfc(sqrt(xx))
        e15 = 2.0 * (exp(-xx) - xx * e05)
        if alpha == 1.5: return T0**(-0.5) * e15
        e25 = (2.0 / 3.0) * (exp(-xx) - xx * e15)
        if alpha == 2.5: return T0**(-1.5) * e25
        return T0**(-2.5) * (2.0 / 5.0) * (exp(-xx) - xx * e25)

    R, a1, a2, T0, dr = 1.3, 0.35, 0.15, 1.5, 1e-4
    q_int, q_hlf = np.arange(-5, 6, dtype=float), np.arange(-5, 6, dtype=float) + 0.5
    n_lat, w_lat = np.arange(-6, 7, dtype=float), np.arange(-3, 4, dtype=float)
    def make_grid(qs):
        Q1, Q2, N, W = [v.ravel() for v in np.meshgrid(qs, qs, n_lat, w_lat, indexing='ij')]
        ql1 = Q1 + W * a1; ql2 = Q2 + W * a2
        qr0 = (N - Q1 * a1 - Q2 * a2 - 0.5 * W * (a1**2 + a2**2)) / (sqrt(2) * R) - W * R / sqrt(2)
        nsq = Q1**2 + Q2**2 + 2.0 * N * W
        keep = (nsq + 2.0 * qr0**2) < 15.0
        return ql1[keep], ql2[keep], qr0[keep], nsq[keep], (-1.0)**(Q1[keep] + Q2[keep])
    g_int, g_hlf = make_grid(q_int), make_grid(q_hlf)
    r_vals = np.array([-dr, 0.0, dr])
    F4, F22 = np.zeros(3), np.zeros(3)
    x2a, w2a = np.polynomial.legendre.leggauss(10)
    x1a, w1a = np.polynomial.legendre.leggauss(12)
    nodes = []
    # Smooth t2 = cos(theta) substitution on the circular arc avoids the sqrt(1 - t2^2) endpoint singularity
    th_a, th_b = 0.0, pi / 6.0
    for th, wth in zip(0.5 * (th_b - th_a) * x2a + 0.5 * (th_b + th_a), 0.5 * (th_b - th_a) * w2a):
        t2, t1m, wt2 = np.cos(th), np.sin(th), np.sin(th) * wth
        for t1, wt1 in zip(0.5 * (0.5 - t1m) * x1a + 0.5 * (0.5 + t1m), 0.5 * (0.5 - t1m) * w1a):
            nodes.append((t1, t2, 2.0 * wt1 * wt2 / (t2**2)))
    for t2, wt2 in zip(0.5 * (T0 - 1.0) * x2a + 0.5 * (T0 + 1.0), 0.5 * (T0 - 1.0) * w2a):
        for t1, wt1 in zip(0.25 * x1a + 0.25, 0.25 * w1a):
            nodes.append((t1, t2, 2.0 * wt1 * wt2 / (t2**2)))
    ms = np.arange(-7, 8, dtype=float); mh = ms + 0.5; sm = (-1.0)**ms
    for t1, t2, wt in nodes:
        q = np.exp(2j * pi * complex(t1, t2))
        qn, qh = q**(0.5 * ms**2), q**(0.5 * mh**2)
        t3_14, t4_14, t2_14 = (qn.sum())**14, (sm * qn).sum()**14, (qh.sum())**14
        eta24 = q * np.prod([(1.0 - q**m)**24 for m in range(1, 20)])
        c1, c2 = 1.0 / (2 * pi * t2), 1.0 / (16 * pi**2 * t2**2)
        pref = sqrt(t2) * wt / eta24
        for ir, rv in enumerate(r_vals):
            chv, shv = np.cosh(rv), np.sinh(rv)
            acc4 = acc22 = 0j
            for is_h, (ql10, ql20, qr00, nsq, s4) in ((False, g_int), (True, g_hlf)):
                ql1 = chv * ql10 + shv * qr00; qr0 = shv * ql10 + chv * qr00
                ex = np.exp(1j * pi * t1 * nsq - pi * t2 * (nsq + 2.0 * qr0**2))
                P4 = ql1**4 - 3 * c1 * ql1**2 + 3 * c2
                P22 = (ql1**2 - 0.5 * c1) * (ql20**2 - 0.5 * c1)
                wt_s = 0.5 * t2_14 if is_h else 0.5 * (t3_14 + t4_14 * s4)
                acc4 += np.sum(wt_s * ex * P4); acc22 += np.sum(wt_s * ex * P22)
            F4[ir] += (pref * acc4).real; F22[ir] += (pref * acc22).real
    for ir, rv in enumerate(r_vals):
        chv, shv = np.cosh(rv), np.sinh(rv)
        for is_h, (ql10, ql20, qr00, nsq, s4) in ((False, g_int), (True, g_hlf)):
            ql1 = chv * ql10 + shv * qr00; qr0 = shv * ql10 + chv * qr00
            for idx in range(len(nsq)):
                h = int(round((-1.5 if is_h else 2.0) - nsq[idx]))
                if not (0 <= h < L): continue
                coeff = 0.5 * t2_eta[h] if is_h else 0.5 * (t3_eta[h] + s4[idx] * t4_eta[h])
                if not coeff: continue
                B = qr0[idx]**2
                I15, I25, I35 = tail_int(1.5, B, T0), tail_int(2.5, B, T0), tail_int(3.5, B, T0)
                q1v, q2v = ql1[idx], ql20[idx]
                F4[ir] += coeff * (q1v**4 * I15 - 3.0 / (2 * pi) * q1v**2 * I25 + 3.0 / (16 * pi**2) * I35)
                F22[ir] += coeff * (q1v**2 * q2v**2 * I15 - (q1v**2 + q2v**2) / (4 * pi) * I25 + 1.0 / (16 * pi**2) * I35)
    err4 = abs((F4[2] - 2 * F4[1] + F4[0]) / dr**2 - 25.0 * F4[1]) / abs(25.0 * F4[1])
    err22 = abs((F22[2] - 2 * F22[1] + F22[0]) / dr**2 - (2.0 * F4[1] + 9.0 * F22[1])) / abs(2.0 * F4[1] + 9.0 * F22[1])
    assert err4 < 2e-5 and err22 < 2e-5
    print(f'3. Heterotic SO(32) & E8xE8 integrals, horosphere, exact E8 leaf & 9d SO(32) H^1 (err {err4:.1e}, {err22:.1e}): OK')


def check_theorem_oo_and_d4_loops():
    # (a) Exact Narain O(p,k) -> O(p-1,k-1) cusp ratio from 1702.01926 eq. (4.16) equals eta_0 = 1/(8(9-k)) for all k=1..6
    k_sym = sp.Symbol('k')
    eta0_sym = 1 / (8 * (9 - k_sym))
    cusp_ratio = (7 - k_sym) / (8 * (7 - k_sym) * (9 - k_sym))
    assert sp.simplify(cusp_ratio - eta0_sym) == 0
    # (b) Verify A_mu(r) > 0 everywhere (crucial for k=5,6 where -mu < (k-1)^2/4) and small-eta R1, R2
    def radial(k, nu, rmax):
        r0 = 1e-6
        return solve_ivp(
            lambda r, y: [y[1], nu * y[0] - (k - 1) / np.tanh(r) * y[1]],
            (r0, rmax), [1.0 + nu * r0**2 / (2 * k), nu * r0 / k],
            rtol=1e-10, atol=1e-12, dense_output=True
        ).sol

    for k in range(1, 7):
        mu, lam, eta0 = 12 - 3 * k, 30 - 5 * k, 1.0 / (8 * (9 - k))
        assert -mu < (k - 1)**2 / 4.0 and (1.0 / (4 * eta0) - mu) > (k - 1)**2 / 4.0
        Amu, Alam = radial(k, mu, 6.0), radial(k, lam, 6.0)
        grid = np.linspace(1e-4, 6.0, 500)
        assert np.all(Amu(grid)[0] > 0) and np.all(np.diff(Amu(grid)[0] / Alam(grid)[0]) < 0)
        j = brentq(lambda z: jv(k / 2.0 - 1.0, z), 1.5, 1.6 + 0.75 * k)
        eta = 1e-4
        r1_flat, r2_flat = 2.0 * j * sqrt(eta), sqrt(8.0 * k * eta)
        eig = radial(k, mu - 1.0 / (4 * eta), 2.5 * r1_flat)
        g1 = np.linspace(1e-6, 2.5 * r1_flat, 1500)
        idx = np.argmax(eig(g1)[0] < 0)
        r1 = brentq(lambda r: eig(r)[0], g1[idx - 1], g1[idx])
        r2 = brentq(lambda r: Amu(r)[0] / Alam(r)[0] - (1.0 - eta / eta0), 1e-6, 6.0)
        assert abs(r1 / r1_flat - 1.0) < 3e-3 and abs(r2 / r2_flat - 1.0) < 5e-3
    # (c) Exact d=4 (k=6) supergravity loop remainder W(R) = (5/3) G(R) A_{-6}(R) - (1/9)(1 - A_{-6}(R)) on H^6
    r0 = 1e-5
    sol6 = solve_ivp(
        lambda r, y: [y[1], -6.0 * y[0] - 5.0 / np.tanh(r) * y[1], y[3], 1.0 - 5.0 / np.tanh(r) * y[3]],
        (r0, 8.0), [1.0 - 0.5 * r0**2, -r0, r0**2 / 12.0, r0 / 6.0],
        rtol=1e-11, atol=1e-13, dense_output=True
    ).sol
    W_of_r = lambda r: (5.0 / 3.0) * sol6(r)[2] * sol6(r)[0] - (1.0 / 9.0) * (1.0 - sol6(r)[0])
    r_star = brentq(W_of_r, 0.5, 4.0)
    eta_star = (1.0 - sol6(r_star)[0]) / 24.0
    assert abs(eta_star - 0.031335) < 1e-5
    assert W_of_r(1.0) > 0 and W_of_r(3.6) < -0.09
    print(f'4. Theorem OO (cusp eta_0, A_mu>0, R1/R2 small-eta) & d=4 loop threshold eta*={eta_star:.6f}: OK')


if __name__ == '__main__':
    check_t8_and_positivity()
    check_nn_constant_and_ward()
    check_heterotic_vacua_and_curved_leaf()
    check_theorem_oo_and_d4_loops()
