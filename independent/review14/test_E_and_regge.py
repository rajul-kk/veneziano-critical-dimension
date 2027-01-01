"""Fast independent checks of A_4 asymptotics (Re Y_s <= 0, complex), P_b Regge limit, and 2-channel Regge."""
import numpy as np
from scipy.special import loggamma as sp_loggamma
import mpmath as mp

mp.mp.dps = 25


def A4_exact(Ys, Yt, r):
    """Fast high-accuracy A_4(Ys, Yt) via direct tower sum (vectorized) + exact asymptotic tail.

    A_4(Ys, Yt) = sum_{k>=0} (r/(r+k)) * Gamma(Ys+k)*Gamma(Yt+k)/(k! Gamma(Ys+Yt+k)).
    For k >= K (with K = max(50000, 10*Yt)), term(k) = (r/k^2) * (1 - (r + Ys*(Yt-1) + ...)/k + ...).
    Even simpler: sum k = 0..K-1 in float64/complex128 + Euler-Maclaurin on [K, inf) with u = 1/k!
    """
    if r == 0:
        return mp.gamma(Ys) * mp.gamma(Yt) / mp.gamma(Ys + Yt)
    Ys_c = complex(Ys)
    Yt_c = complex(Yt)
    r_f = float(r)
    # First M terms in mpmath to handle Re Ys <= 0 cleanly
    M = max(10, int(-mp.re(Ys)) + 5)
    s0 = mp.mpc(0)
    for k in range(M):
        s0 += (r / (r + k)) * mp.gamma(Ys + k) * mp.gamma(Yt + k) / (mp.factorial(k) * mp.gamma(Ys + Yt + k))
    # Vectorized sum from M to K-1
    K = max(100000, int(20 * abs(Yt_c)))
    ks = np.arange(M, K, dtype=np.float64)
    # Use chunks to keep RAM tiny (< 10 MB)
    s_mid = 0.0 + 0.0j
    chunk = 50000
    for i in range(0, len(ks), chunk):
        kc = ks[i:i + chunk]
        logt = sp_loggamma(Ys_c + kc) + sp_loggamma(Yt_c + kc) - sp_loggamma(kc + 1.0) - sp_loggamma(Ys_c + Yt_c + kc)
        s_mid += np.sum((r_f / (r_f + kc)) * np.exp(logt))
    # Tail k >= K via Euler-Maclaurin: sum_{k>=K} f(k) = int_K^inf f(x) dx + f(K)/2
    # Substitute x = K / u, u in [0, 1]; for u < 1e-6, f(K/u)*K/u^2 = r/K * (1 + O(Yt*u/K))
    def f_tail_u(u):
        if u < mp.mpf('1e-6'):
            return mp.mpc(r) / K
        x = K / u
        logt = mp.loggamma(Ys + x) + mp.loggamma(Yt + x) - mp.loggamma(x + 1) - mp.loggamma(Ys + Yt + x)
        return (r / (r + x)) * mp.exp(logt) * (K / (u * u))
    tail_int = mp.quad(f_tail_u, [0, mp.mpf('1e-6'), 1])
    fK = (r / (r + K)) * mp.exp(mp.loggamma(Ys + K) + mp.loggamma(Yt + K) - mp.loggamma(K + 1) - mp.loggamma(Ys + Yt + K))
    return s0 + mp.mpc(s_mid.real, s_mid.imag) + tail_int + fK / 2


def k_N(xi, N=8):
    if xi == 0:
        return mp.mpc(1)
    q = mp.power(xi, -mp.mpf('0.25'))
    s = mp.mpc(0)
    term = mp.mpc(1)
    for i in range(N):
        s += term
        term = term * q / (i + 1)
    return 1 - mp.exp(-q) * s


def chi_mp(x):
    if x <= mp.mpf(1) / 3:
        return mp.mpf(1)
    if x >= mp.mpf(2) / 3:
        return mp.mpf(0)
    u = (x - mp.mpf(1) / 3) * 3
    e1 = mp.exp(-1 / (1 - u))
    e2 = mp.exp(-1 / u)
    return e1 / (e1 + e2)


def p_b_mp(Yb, partners, N=8):
    """Dressed propagator p_b(Yb; partners) valid for ALL Yb != 0 (unsmoothed k_N)."""
    def integrand(t):
        x = mp.exp(-t)
        h = chi_mp(x)
        if h != 0:
            for Yp in partners:
                h *= k_N(x * Yp, N)
        return mp.exp(-Yb * t) * (h - 1)
    return 1 / Yb + mp.quad(integrand, [0, 1, 5, 20, 60])


def T_m_mp(m, Yb, Yp, P_m=mp.mpf(2)):
    """Level-m term of P_b on-shell (y=0) with N_m(Yt) = (1 - Yt + r)_m / (1+r)_m, r=0.7.

    Valid for ALL Yb != -m via analytic continuation:
      T_m = R_m(Yp)/(Yb + m) + int_0^1 x^{Yb + m - 1} (chi(P_m x) R_m(Yp) k_N(P_m x Yp) - R_m(Yp)) dx
    Wait: for R_m(Yp) polynomial of degree m, R_m(Yp) factors out when unsmoothed, with N = 4m+8.
    """
    r = mp.mpf('0.7')
    Rm = mp.mpf(1)
    for j in range(m):
        Rm *= (1 - Yp + r + j) / (1 + r + j)
    N = 4 * m + 8
    def integrand(t):
        x = mp.exp(-t)
        h = chi_mp(P_m * x)
        if h != 0:
            h *= k_N(P_m * x * Yp, N)
        return mp.exp(-(Yb + m) * t) * (h - 1)
    return Rm * (1 / (Yb + m) + mp.quad(integrand, [0, 1, 5, 20, 60]))


def test_A4_asymptotics():
    print("=== TEST E1: A_4(Ys, lambda) asymptotics (r=0.7 and r=0, Re Ys <= 0 and complex) ===")
    for r in [mp.mpf('0.7'), mp.mpf('0')]:
        for Ys in [mp.mpf('0.4'), mp.mpc('0.4', '1.3'), mp.mpc('0.0', '1.2'),
                   mp.mpf('-0.5'), mp.mpc('-0.5', '0.8'), mp.mpf('-1.4'), mp.mpf('1.5')]:
            if r == 0:
                c_regge = mp.gamma(Ys)
                c_fixed = mp.mpf(0)
            else:
                c_regge = mp.gamma(Ys) * mp.gamma(1 - Ys) * mp.gamma(1 + r) / mp.gamma(1 + r - Ys)
                c_fixed = r / (Ys - 1)
            errs = []
            for lam in [1e2, 1e3, 1e4]:
                val = A4_exact(Ys, mp.mpf(lam), r)
                asymp = c_regge * mp.power(lam, -Ys) + c_fixed / lam
                errs.append(float(abs(val - asymp) / abs(asymp)))
            print(f"  r={float(r):3.1f}, Ys={str(Ys):14s}: rel err at 1e2..1e4 = {[f'{e:.2e}' for e in errs]}")
            assert errs[-1] < 5e-3

    # Check Ys = 1 (logarithmic term)
    r = mp.mpf('0.7')
    print("  Special point Ys = 1 (excluded by Re Ys < 1): lam * A_4(1, lam) / (r * log(lam)):")
    for lam in [1e2, 1e3, 1e4]:
        val = A4_exact(mp.mpf(1), mp.mpf(lam), r)
        ratio = float(mp.re(lam * val / (r * mp.log(lam))))
        print(f"    lam={lam:.0e}: ratio = {ratio:.6f}")

    # Check cancellation of log(lambda) in E at Ys = 0 and Ys = -1!
    print("  Check E(Ys, lam) at poles Ys=0 and Ys=-1 (showing pole AND log(lam) cancel):")
    for m_pole in [0, 1]:
        eps = mp.mpf('1e-6')
        Ys = -m_pole + eps
        vals = []
        for lam in [1e2, 1e3, 1e4]:
            A4_v = A4_exact(Ys, mp.mpf(lam), r)
            if m_pole == 0:
                sub = p_b_mp(Ys, [mp.mpf(lam)])
            else:
                sub = T_m_mp(1, Ys, mp.mpf(lam))
            diff = A4_v - sub
            # Divide by lam^{m_pole}: should stay O(1), no log(lam) growth!
            vals.append(float(mp.re(diff / mp.power(lam, m_pole))))
        print(f"    Ys=-{m_pole}+1e-6: (A_4 - pole_term)/lam^{m_pole} at 1e2..1e4 = {[f'{v:.6f}' for v in vals]}")


def test_Pb_regge_negative_Re():
    print("\n=== TEST D/E2: T_m(Yb; lam) Regge limit for Re Yb <= 0 (incl. Re(Yb+m) < 0!) ===")
    # m=1: test Yb = 0.4, -0.5 (Re(Yb+1) > 0), and -1.5, -1.5+0.7j (Re(Yb+1) < 0, analytic continuation!)
    for Yb in [mp.mpf('0.4'), mp.mpf('-0.5'), mp.mpf('-1.5'), mp.mpc('-1.5', '0.7')]:
        vals = []
        for lam in [1e2, 1e3, 1e4]:
            v = T_m_mp(1, Yb, mp.mpf(lam), P_m=mp.mpf('2.0'))
            vals.append(complex(mp.power(lam, Yb) * v))
        print(f"  m=1, Yb={str(Yb):14s}: lam^{{Yb}} T_1 at 1e2..1e4 = {[f'{z.real:.4f}{z.imag:+.4f}j' for z in vals]}")
        assert abs(vals[-1] - vals[-2]) / abs(vals[-1]) < 5e-3


def test_two_channel_A5_counterexample_neg_Re():
    print("\n=== TEST I: 2-channel Regge of A_5 (0 < Re Y < 1 PASS vs Re Y < 0 FAIL) ===")
    # In A_5, a1 = (1,3), a2 = (1,4). Consider graph S = {(1,3)}:
    # p_{13}(Y13; Y24=lam1, Y25=lam1*lam2) * E(Y14, Y35=lam2).
    # For Re Y13 > 0 (e.g. 0.4) and Re Y14 = 0.5:
    #   p_{13} ~ (lam1*lam2)^{-0.4} << lam1^{-0.4}, so graph / (lam1^{-0.4} lam2^{-0.5}) -> 0!
    # For Re Y13 < 0 (e.g. -0.5) and Re Y14 = 0.5:
    #   p_{13} ~ (lam1*lam2)^{+0.5} >> lam1^{+0.5}, so graph / (lam1^{+0.5} lam2^{-0.5}) ~ lam2^{+0.5} -> INF!
    for Y13 in [mp.mpf('0.4'), mp.mpf('-0.5')]:
        Y14 = mp.mpf('0.5')
        ratios = []
        for lam1 in [10, 100, 1000]:
            lam2 = lam1**2  # power-related
            p13 = p_b_mp(Y13, [mp.mpf(lam1), mp.mpf(lam1 * lam2)])
            # Leading term of E(Y14, lam2) is O(lam2^{-Y14})
            E_proxy = mp.power(lam2, -Y14)
            target = mp.power(lam1, -Y13) * mp.power(lam2, -Y14)
            ratios.append(float(abs(p13 * E_proxy / target)))
        print(f"  Graph S={{(1,3)}}, Y13={float(Y13):+.1f}, Y14=+0.5, lam2=lam1^2: |term / (lam1^-Y13 lam2^-Y14)| at lam1=10..1e3 = {[f'{x:.3e}' for x in ratios]}")


if __name__ == "__main__":
    test_A4_asymptotics()
    test_Pb_regge_negative_Re()
    test_two_channel_A5_counterexample_neg_Re()
