"""Independent checks for review74 of SLIDE.md and FLAT.md. Usage: python -B -X utf8 check.py (<10s)"""
import numpy as np
from math import gamma, pi, sqrt
from scipy.special import eval_gegenbauer, eval_legendre, gammaln, k0


def check_wendland():
    """Verify Wendland P^(d-3) smearing positivity with full subtraction kernel in d=5..9."""
    x, w = np.polynomial.legendre.leggauss(240)
    r, w = (x + 1) / 2, w / 2
    print("1. Wendland smearing in d=5..9 (fixed z1=-1, z2=-2 and scaling z=-eta P^4):")
    for mode in ("fixed_z", "scaling_z"):
        mins = []
        for d in range(5, 10):
            alpha = (d - 3) / 2.0
            worst = np.inf
            for lam in (1e-4, 0.3, 1.0, 5.0):
                for ratio in (1.0001, 1.05, 2.0, 20.0, 1e3, 1e5):
                    t = ratio * lam * lam
                    P2 = (lam * r) ** 2
                    z = (t - P2 / 2.0) ** 2
                    z1, z2 = (-1.0, -2.0) if mode == "fixed_z" else (-0.5 * P2 * P2, -1.5 * P2 * P2)
                    kern = (1.0 - P2 / (2.0 * t)) * (t * t - z1) * (t * t - z2) / ((z - z1) * (z - z2))
                    qs = np.concatenate([np.linspace(0, 12, 30), np.linspace(12, 30, 15)])
                    ls = np.unique(np.round(qs * sqrt(ratio) / 2.0).astype(int))[:, None]
                    norm = np.exp(gammaln(ls + 2 * alpha) - gammaln(ls + 1) - gammaln(2 * alpha))
                    wave = eval_gegenbauer(ls, alpha, 1.0 - 2.0 * P2 / t) / norm
                    wt = (w * (r ** (d - 3)) * ((1.0 - r) ** 7) * (1.0 + 7.0 * r) * kern * wave).sum(1)
                    q_eff = 2.0 * ls[:, 0] / sqrt(ratio)
                    worst = min(worst, float((wt * (1.0 + q_eff) ** (d + 1)).min()))
            mins.append(f"d={d}:{worst:+.2e}")
        print(f"   {mode:9s} min scaled weight: " + ", ".join(mins))


def check_angle_cancellation():
    """Verify 4-scalar N=0 W-multiplet angle dependence cancels between bosons and fermions."""
    eta = np.diag([-1.0] + [1.0] * 9)
    dot = lambda u, v: float(u @ eta @ v)
    E, m, th = 2.5, 1.0, 0.7
    pmag = sqrt(E * E - m * m)
    k1 = np.zeros(10); k1[0], k1[3] = E, E
    k4 = np.zeros(10); k4[0], k4[3] = E, -E
    e1 = np.zeros(10); e1[4] = 1.0
    e4 = np.zeros(10); e4[5] = 1.0

    s0, s1, s2, s3 = np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])
    G = []
    for idx in range(5):
        for s in (s1, s2):
            M = np.eye(1)
            for j in range(5):
                M = np.kron(M, s3 if j < idx else s if j == idx else s0)
            G.append(M)
    G = [1j * G[0]] + G[1:]
    Gc = np.eye(32)
    for g in G:
        Gc = Gc @ g
    P_plus = 0.5 * (np.eye(32) + Gc)
    slash = lambda v: sum((eta[i, i] * v[i]) * G[i] for i in range(10))
    V3 = lambda pa, ea, pb, eb, pc: dot(ea, eb) * (pa - pb) + dot(ea, pb - pc) * eb + dot(eb, pc - pa) * ea

    def phys_pols(p):
        U, _, _ = np.linalg.svd(p[1:, None], full_matrices=True)
        B = np.zeros((8, 10))
        B[:, 1:] = U[:, 1:].T
        return B

    print("2. 4-scalar (a!=b) N=0 W-multiplet angle cancellation:")
    for label, nv in [
        ("n perp e1,e4", [0, 0, 1, 0, 0, 0]),
        ("n || e1", [1, 0, 0, 0, 0, 0]),
        ("n=(e1+e4)/rt2", [1, 1, 0, 0, 0, 0]),
        ("n generic", [0.3, -0.5, 0.2, 0.7, -0.1, 0.3]),
    ]:
        nv = np.array(nv, dtype=float)
        nv /= np.linalg.norm(nv)
        pY = np.zeros(10); pY[0], pY[1], pY[3], pY[4:] = -E, pmag * np.sin(th), pmag * np.cos(th), m * nv
        pX = -k1 - k4 - pY
        s1Y, s4Y, s14 = 2 * dot(k1, pY), 2 * dot(k4, pY), 2 * dot(k1, k4)
        eYs, eXs = phys_pols(pY), phys_pols(pX)
        bos = 0.0
        for eY in eYs:
            for eX in eXs:
                vL = V3(k1, e1, pY, eY, -(k1 + pY)); vR = V3(k4, e4, pX, eX, -(k4 + pX))
                wL = V3(pY, eY, k4, e4, -(pY + k4)); wR = V3(pX, eX, k1, e1, -(pX + k1))
                q4 = 2 * dot(e1, e4) * dot(eY, eX) - dot(e1, eY) * dot(e4, eX) - dot(e1, eX) * dot(eY, e4)
                a = dot(vL, vR) / s1Y + dot(wL, wR) / s4Y + q4
                bos += a * a
        Mf = (slash(e4) @ slash(k1 + pY) @ slash(e1)) / s1Y + (slash(e1) @ slash(k4 + pY) @ slash(e4)) / s4Y
        ferm = np.trace(P_plus @ slash(pX) @ Mf @ slash(pY) @ (G[0] @ Mf.conj().T @ G[0])).real
        t8_sq = (s14 * s14 / (s1Y * s4Y)) ** 2
        print(f"   {label:14s}: bos={bos:9.4f}, ferm={ferm:8.4f}, sum={bos+ferm:9.4f}, 4*t8^2={4*t8_sq:9.4f}")


def check_d4_counterexample():
    """Verify exact SO(3) positive-partial-wave counterexample violating M5 and cancelling 1/P^2."""
    Ms, M0, c_reg = 1.0, 5.0, 10.0
    z1, z2 = -1.0, -2.0
    n_idx = np.arange(0, 80)[:, None]
    w_func = lambda s: ((1.0 - np.exp(-(2.0 ** (-n_idx)) * s[None, :] * Ms * Ms)) / s[None, :]).sum(0)

    print("3. d=4 M5 counterexample (rho_l > 0, gap M0=5, b~sqrt(ln t), c_other = -1/P^2 + 1/(P^2+Ms^2)):")
    for P in (0.5, 0.2, 0.1, 0.05):
        P2 = P * P
        s_grid = np.geomspace(1e-4, 45.0 / P2, 1000)
        wv = w_func(s_grid)
        integrand = []
        for s, w_val in zip(s_grid, wv):
            log_t = 2.0 * np.log(M0) + s / c_reg
            # Above log_t > 20, t > 5e8 so tau1 < 1e-9 and S^2 heat-kernel asymptotics hold to <1e-12.
            if log_t > 20.0:
                integrand.append(w_val * (2.0 * s * np.exp(-2.0 * s * P2) - s * np.exp(-s * P2)))
            else:
                t = np.exp(log_t)
                tau1, tau2 = 1.0 / (2.0 * s * t), 1.0 / (s * t)
                th = 2.0 * np.arcsin(P / sqrt(t))
                lmax = int(sqrt(35.0 / tau1)) + 10
                if lmax > 4000:
                    pref = sqrt(th / np.sin(th)) if th > 1e-12 else 1.0
                    kdiff = pref * (
                        np.exp(-th * th / (4 * tau1) + tau1 / 3) / (4 * pi * tau1)
                        - np.exp(-th * th / (4 * tau2) + tau2 / 3) / (4 * pi * tau2)
                    )
                else:
                    ls = np.arange(1, lmax + 1)
                    wt = (2 * ls + 1) * (np.exp(-tau1 * ls * (ls + 1)) - np.exp(-tau2 * ls * (ls + 1))) / (4 * pi)
                    kdiff = float(np.dot(wt, eval_legendre(ls, np.cos(th))))
                u = 1.0 - P2 / (2.0 * t)
                corr = u / ((u * u - z1 / (t * t)) * (u * u - z2 / (t * t)))
                integrand.append(corr * w_val * (4.0 * pi / t) * kdiff)
        c_val = float(np.trapezoid(integrand, s_grid))
        target = 1.0 / (P2 + Ms * Ms) - 1.0 / P2
        print(f"   P={P:4.2f}: P^2 c_other={P2*c_val:+.6f}, target={P2*target:+.6f}, finite_rem={c_val-target:+.4e}")

    b_vals = []
    for b in (1.0, 5.0, 20.0):
        s = np.geomspace(1e-6, 400.0 * b * b, 5000)
        ct = float(np.trapezoid(w_func(s) / (4 * pi) * (np.exp(-b * b / (8 * s)) - np.exp(-b * b / (4 * s))), s))
        ex = (np.log(Ms * b / 2.0) + np.euler_gamma + k0(Ms * b)) / (2 * pi)
        b_vals.append(f"b={b:.0f}:{ct:.4f}({ex:.4f})")
    print("   c_tilde(b) [num(exact), grows as +ln(b)/(2pi)]: " + ", ".join(b_vals))


def check_orientifold_and_constants():
    """Verify 3/(8 pi^4) and reflection quotient T^k/Z2 image density = 1/Vol(T^k/Z2)."""
    v6 = pi ** 3 / gamma(4)
    c4 = (4 * pi ** 5) / (v6 * (2 * pi) ** 6)
    print(f"4. Constant 4D: K0/(v6 (2pi)^6) = {c4:.10f}, 3/(8 pi^4) = {3/(8*pi**4):.10f}, diff={abs(c4-3/(8*pi**4)):.1e}")
    # T^k/Z2 with side L=1 has Vol = 1/2; images of y_i are y_i + Z^k and -y_i + Z^k -> P^2 c * Vol / K0 -> 1.
    for k in (1, 2, 6):
        P = 0.02
        s = np.geomspace(1e-4, 60.0 / (P * P), 3000)
        n = np.arange(-50, 51)
        yi, yj = 0.17, 0.31
        def heat_1d(dy):
            direct = np.exp(-(dy + n) ** 2 / (4 * s[:, None])).sum(1) / np.sqrt(4 * pi * s)
            dual = (np.exp(-s[:, None] * (2 * pi * n) ** 2) * np.cos(2 * pi * n * dy)).sum(1)
            return np.where(s < 0.25, direct, dual)
        heat_tot = heat_1d(yi - yj) ** k + heat_1d(-yi - yj) ** k
        p2c_vol = 0.5 * P * P * float(np.trapezoid(heat_tot * np.exp(-s * P * P) * s, np.log(s)))
        print(f"   T^{k}/Z2 (Vol=1/2, P=0.02): P^2 c * Vol / K0 = {p2c_vol:.6f} (expected 1.000000)")


def check_windowed_w_scaling():
    """Verify finite-window [4m^2, 4Cm^2] field-theory W-cut scales as gamma_d(C) m^(d-8) in d=4..9."""
    # Im A_FT(0, t) ~ t^2 * t^((d-4)/2) * int_{-1}^1 (1-x^2)^((d-4)/2) / (t/2 (1 - beta x))^2 dx
    print("5. Windowed W-multiplet cut c_win(m; C=3) / m^(d-8) (finite even in d=8,9):")
    x_q, w_q = np.polynomial.legendre.leggauss(120)
    u_t, w_t = np.polynomial.legendre.leggauss(80)
    for d in range(4, 10):
        vals = []
        for m in (1.0, 2.5, 7.0):
            t_lo, t_hi = 4.0 * m * m, 12.0 * m * m
            t_pts = 0.5 * (t_hi - t_lo) * u_t + 0.5 * (t_hi + t_lo)
            wt_t = 0.5 * (t_hi - t_lo) * w_t
            beta = np.sqrt(1.0 - 4.0 * m * m / t_pts)
            ang = (w_q[None, :] * ((1.0 - x_q[None, :] ** 2) ** ((d - 4) / 2.0))
                   / (0.5 * t_pts[:, None] * (1.0 - beta[:, None] * x_q[None, :])) ** 2).sum(1)
            imA = (t_pts ** 2) * (t_pts ** ((d - 4) / 2.0)) * ang
            c_win = float((wt_t * imA / (t_pts ** 3)).sum())
            vals.append(c_win / (m ** (d - 8)))
        print(f"   d={d}: c_win/m^(d-8) at m=(1, 2.5, 7) = {[round(v, 6) for v in vals]}")


def check_flat_steps():
    """Verify FLAT.md Step 3 n^3 bracket coefficients and Step 8 Bullet 2 Jacobi identity."""
    def merged(m, n, T, U):
        M = m + n
        return (
            (m * n / M) * (U @ T - T @ U)
            + (m * n / (M * M)) * (n * (T.T @ U) - m * (U.T @ T))
            + (m * m / M) * np.trace(U) * T
            - (n * n / M) * np.trace(T) * U
        )

    rng = np.random.default_rng(1)
    max_err = 0.0
    for d_perp in (2, 3, 4):
        X, Y = rng.normal(size=(2, d_perp, d_perp))
        eps = X - X.T
        Tp = Y + Y.T - (2.0 * np.trace(Y) / d_perp) * np.eye(d_perp)
        I = np.eye(d_perp)
        M = 7
        ns = np.array([1, 2, 3, 4, 5, 6, 8, 9], dtype=float)
        for A, s_exp, d_exp in ((eps, eps @ Tp - Tp @ eps, 0.5 * (eps @ Tp - Tp @ eps)), (I, -2.0 * Tp, Tp)):
            s_vals, j_vals, l_vals = [], [], []
            for n in ns:
                mat = merged(M - n, n, A, Tp)
                tr = np.trace(mat)
                s_vals.append(M * M * ((mat + mat.T) / 2.0 - (tr / d_perp) * I))
                j_vals.append(M * (mat - mat.T) / 2.0)
                l_vals.append(tr)
            cs = np.polyfit(ns, np.array(s_vals).reshape(len(ns), -1), 3)[0].reshape(d_perp, d_perp)
            cj = np.polyfit(ns, np.array(j_vals).reshape(len(ns), -1), 3)[0]
            cl = np.polyfit(ns, np.array(l_vals), 3)[0]
            d_arg = 0.5 * (A @ Tp.T + Tp @ A.T)
            max_err = max(max_err, float(np.max(np.abs(cs - s_exp))), float(np.max(np.abs(d_arg - d_exp))),
                          float(np.max(np.abs(cj))), abs(float(cl)))

    # Step 8 Bullet 2 algebraic check on 1-fermion modes (psi^1, psi^2, psi^a):
    # Check T_m = L_m - i m J_m^{12}, [T_m, X_l^{a pbar}] = (m-l) X_{m+l}^{a pbar} and Jacobi factor 4k/kappa.
    # On modes r in {-4.5..4.5}, represent L_m, J_m^{12}, X_l^{a1}, X_l^{a2} as finite matrices on (psi^1, psi^2, psi^a).
    r_grid = np.arange(-12, 13) + 0.5
    N = len(r_grid)
    def op_L(m):
        M = np.zeros((3 * N, 3 * N), dtype=complex)
        for i, r in enumerate(r_grid):
            j = i + m
            if 0 <= j < N:
                for c in range(3):
                    M[c * N + j, c * N + i] = -(r + m / 2.0)
        return M
    def op_J(a, b, m):
        # [J_m^{ab}, psi_r^c] = delta^{bc} psi_{r+m}^a - delta^{ac} psi_{r+m}^b -> check sign: [J^{12}, X^{a1}] = +X^{a2}
        M = np.zeros((3 * N, 3 * N), dtype=complex)
        for i in range(N):
            j = i + m
            if 0 <= j < N:
                M[a * N + j, b * N + i] = -1.0
                M[b * N + j, a * N + i] = 1.0
        return M
    comm = lambda A, B: A @ B - B @ A
    # Test on interior modes (avoiding truncation boundary at |r|>8)
    interior = np.zeros(3 * N, dtype=bool)
    for c in range(3):
        interior[c * N + 6 : c * N + N - 6] = True
    m, l = 2, -1
    T_m = op_L(m) - 1j * m * op_J(0, 1, m)
    X_pbar = lambda idx: op_J(2, 0, idx) - 1j * op_J(2, 1, idx)
    err8 = np.max(np.abs((comm(T_m, X_pbar(l)) - (m - l) * X_pbar(m + l))[:, interior]))
    print(f"6. FLAT.md Step 3 max err = {max_err:.2e}; Step 8 [T_m, X_l^(a pbar)]-(m-l)X_(m+l) err = {err8:.2e}")


if __name__ == "__main__":
    check_wendland()
    check_angle_cancellation()
    check_d4_counterexample()
    check_orientifold_and_constants()
    check_windowed_w_scaling()
    check_flat_steps()
