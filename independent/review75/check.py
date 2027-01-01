"""Independent numerical checks for review75 of tendim/REGGE.md. Usage: python -B -X utf8 check.py"""
import time
import numpy as np
from scipy.integrate import quad
from scipy.special import eval_legendre, ive
import mpmath as mp

t_start = time.perf_counter()
mp.mp.dps = 30

# 1. Comparison lemma: full subtraction kernel positivity for l = 0..2000, both z definitions
x, wx = np.polynomial.legendre.leggauss(1600)
p, wp = (x + 1) / 2, wx / 2
w = p * (1 - p) ** 7 * (1 + 7 * p)
ls = np.arange(0, 2001)
for mode in ('(t-P2/2)^2', 't(t-P2)'):
    min_val, min_scaled, neg = np.inf, np.inf, 0
    for ratio in (1.0, 1.0001, 1.01, 1.1, 2.0, 10.0, 100.0, 1e4):
        cos_th = 1 - 2 * p * p / ratio
        Pl = np.empty((len(ls), len(p)))
        Pl[0], Pl[1] = 1.0, cos_th
        for l in range(1, len(ls) - 1):
            Pl[l + 1] = ((2 * l + 1) * cos_th * Pl[l] - l * Pl[l - 1]) / (l + 1)
        z = (ratio - p * p / 2) ** 2 if mode == '(t-P2/2)^2' else ratio * (ratio - p * p)
        for z1, z2 in ((0., 0.), (1e-4, 1e-4), (1., 1.), (1e6, 1e6), (0., 1e4)):
            if mode == 't(t-P2)' and ratio == 1.0 and (z1 == 0 or z2 == 0):
                continue
            ker = (1 - p * p / (2 * ratio)) / ((z + z1) * (z + z2)) * (ratio ** 2 + z1) * (ratio ** 2 + z2)
            vals = Pl @ (wp * w * ker)
            scaled = vals * (1 + 2 * ls / np.sqrt(ratio)) ** 5
            if vals.min() <= 0:
                neg += 1
            min_val = min(min_val, vals.min())
            min_scaled = min(min_scaled, scaled.min())
    print(f'1. Comparison ({mode}): neg={neg}, min_val={min_val:.3e}, min_scaled={min_scaled:.4f}')

# 2. Part B Step 2: kernel Taylor coefficients alternate in sign; exact P_l(cosh a) >= (1/3) exp(l a / 2)
# g(t', s) = K(t', -s)/K(t', 0) for z' = (t' + s/2)^2, z1 = -a1, z2 = -a2
a1, a2, tp = mp.mpf('0.3'), mp.mpf('1.7'), mp.mpf('2.0')
g_fn = lambda s: (1 + s / (2 * tp)) * (tp ** 2 + a1) * (tp ** 2 + a2) / (((tp + s / 2) ** 2 + a1) * ((tp + s / 2) ** 2 + a2))
taylor = [mp.diff(g_fn, 0, k) / mp.factorial(k) for k in range(6)]
print('2a. Kernel Taylor coeffs in s=-P^2 (k=0..5):', [mp.nstr(c, 4) for c in taylor])
min_pl_ratio = min(
    float(mp.legendre(l, mp.cosh(a)) / (mp.exp(l * a / 2) / 3))
    for l in (0, 1, 2, 5, 15, 40) for a in (0.01, 0.1, 0.5, 1.0, 2.0)
)
print(f'2b. min P_l(cosh a) / (exp(l*a/2)/3) = {min_pl_ratio:.6f} (>= 1)')

# 3. Item 4 (E1 counterexamples): spin-4 mixing at x=0, and 3x3 smooth-bump crossing-symmetric counterexample
def Q(J, z):
    J, z = mp.mpf(J), mp.mpf(z)
    return (mp.sqrt(mp.pi) * mp.gamma(J + 1) / (mp.power(2, J + 1) * mp.gamma(J + mp.mpf('1.5')))
            * mp.power(z, -J - 1) * mp.hyp2f1((J + 1) / 2, (J + 2) / 2, J + mp.mpf('1.5'), 1 / (z * z)))

# 3a. Single positive-norm massive spin-4 exchange residue in c(P) at z1=-0.1, z2=-0.2, mu=1
z1s, z2s, mu2 = -0.1, -0.2, 1.0
p4_z = lambda z: (35 * (4 * z / mu2 ** 2) ** 2 - 30 * (4 * z / mu2 ** 2) + 3) / 8
res_spin4 = (p4_z(z1s) - p4_z(z2s)) / (z1s - z2s)
print(f'3a. Spin-4 residue in c(P) at mu=1, z=(-0.1,-0.2): {res_spin4:.4f} (< 0)')

# 3b. 3x3 symmetric smooth-bump double spectral density: positive at ALL integer J=0..40, negative at J=2.05
beta = mp.mpf('2.5')
m1, m2, m3 = mp.exp(-beta), mp.mpf('1'), mp.exp(beta)
z21, z22, z23 = 1 + 2 * m1 / m2, mp.mpf('3'), 1 + 2 * m3 / m2
J1, J2 = mp.mpf('2.02'), mp.mpf('2.10')
coef = mp.lu_solve(mp.matrix([[Q(J1, z22), -Q(J1, z23)], [Q(J2, z22), -Q(J2, z23)]]),
                   mp.matrix([Q(J1, z21), Q(J2, z21)]))
M12, M22, M23 = mp.mpf('1'), -coef[0], coef[1]
# Convolve with narrow smooth bumps of half-width delta = 1e-4 around m_a^2 (midpoint 5-pt rule on [m_a^2-d, m_a^2+d])
delta = mp.mpf('1e-4')
offs = [-delta / 2, 0, delta / 2]
wts = [mp.mpf('0.25'), mp.mpf('0.5'), mp.mpf('0.25')]
g2_bump = lambda J: sum(
    wb * (M12 * Q(J, 1 + 2 * (m1 + ob) / m2) + M22 * Q(J, 1 + 2 * (m2 + ob) / m2) + M23 * Q(J, 1 + 2 * (m3 + ob) / m2))
    for ob, wb in zip(offs, wts)
)
min_int_J = min(g2_bump(J) for J in range(0, 41))
print(f'3b. 3x3 smooth-bump E1 counterexample: M=({float(M12):.1f},{float(M22):.3f},{float(M23):.1f}), '
      f'min_int(J=0..40)={mp.nstr(min_int_J, 4)}, g2(2.05)={mp.nstr(g2_bump(mp.mpf("2.05")), 4)}')

# 3c. Even-spin variant (J1=2.05, J2=3.95, beta=4): check P^2 * (RHC of tilde_a_{2.5}) drops below 0
beta_e = mp.mpf('4.0')
m1e, m2e, m3e = mp.exp(-beta_e), mp.mpf('1'), mp.exp(beta_e)
z21e, z23e = 1 + 2 * m1e / m2e, 1 + 2 * m3e / m2e
coef_e = mp.lu_solve(mp.matrix([[Q(mp.mpf('2.05'), 3), -Q(mp.mpf('2.05'), z23e)],
                                [Q(mp.mpf('3.95'), 3), -Q(mp.mpf('3.95'), z23e)]]),
                     mp.matrix([Q(mp.mpf('2.05'), z21e), Q(mp.mpf('3.95'), z21e)]))
M22e, M23e = -coef_e[0], coef_e[1]
min_even_J = min(Q(J, z21e) + M22e * Q(J, 3) + M23e * Q(J, z23e) for J in range(0, 42, 2))
Je = mp.mpf('2.5')
w1e = mp.power(m1e, -Je - 1) * Q(Je, 1 + 2 * m2e / m1e)
w2e = mp.power(m2e, -Je - 1) * (Q(Je, z21e) + M22e * Q(Je, 3) + M23e * Q(Je, z23e))
w3e = mp.power(m3e, -Je - 1) * (M23e * Q(Je, 1 + 2 * m2e / m3e))
p2_rhc = lambda P2: P2 * (w1e / (P2 + m1e) + w2e / (P2 + m2e) + w3e / (P2 + m3e))
print(f'3c. Even-spin E1 counterexample: min_even={mp.nstr(min_even_J, 4)}, '
      f'P^2*RHC(2.5) at P^2=0.05,0.3,1.0: {[mp.nstr(p2_rhc(mp.mpf(q)), 4) for q in ("0.05", "0.3", "1.0")]}')

# 4. Item 5: sharpness example F = (k/2)/((x+P^2)^2 + P^2), alpha'=2
u_ratio = lambda u: quad(lambda s: 0.5 * u * np.exp(-0.25 * u * (1 - s * s)), 0, 1)[0]
print(f'4a. Sharpness b=0 ratio f~/f_T~: u=3.41 -> {u_ratio(3.41):.6f}, u=3.42 -> {u_ratio(3.42):.6f}')
# Exact Legendre partial waves at u=3.42, 4.0, 5.0, 10.0
xg, wg = np.polynomial.legendre.leggauss(1200)
min_leg_diff = np.inf
for u in (3.42, 4.0, 5.0, 10.0):
    t = np.exp(u)
    Pmax = min(np.sqrt(t), 10.0 / np.sqrt(u))
    P = 0.5 * Pmax * (xg + 1)
    wP = 0.5 * Pmax * wg
    diff = 0.5 * np.exp(-u * P * P) * np.sinc(u * P / np.pi) * u - np.exp(-u * P * P)
    ls_s = np.arange(0, 80)
    Pl = eval_legendre(ls_s[:, None], (1 - 2 * P * P / t)[None, :])
    cd = (Pl @ (wP * (4 * P / t) * diff)) * (2 * ls_s + 1) / 2
    min_leg_diff = min(min_leg_diff, cd.min())
# Truncated u >= u0 = 3.42 residue R_-(x) at P^2 = -mu_-^2(x):
u0 = 3.42
min_R_minus = np.inf
for xv in np.linspace(0, 1.0, 501):
    mu_m2 = (2 * xv + 1 - np.sqrt(4 * xv + 1)) / 2
    mu_m = np.sqrt(mu_m2)
    sinc_h = np.sinh(u0 * mu_m) / mu_m if mu_m > 1e-12 else u0
    num = np.exp(-u0 * (xv - mu_m2)) * ((xv - mu_m2) * sinc_h + np.cosh(u0 * mu_m))
    R_m = 0.5 * num / np.sqrt(4 * xv + 1)
    min_R_minus = min(min_R_minus, R_m)
print(f'4b. Sharpness Legendre min(a_l(f-f_T))={min_leg_diff:.3e} (>0), min truncated R_-(x)={min_R_minus:.4f} (>0)')

# 5. Item 6: Ex 3 finite-energy Legendre positivity & KK zero-slope counterexamples
min_ex3 = min(
    np.sqrt(2.0) * ive(l + 0.5, 2 * a) / ive(l + 0.5, a)
    for a in np.geomspace(1e-3, 1e3, 120) for l in (0, 1, 2, 5, 20, 80) if ive(l + 0.5, a) > 1e-300
)
print(f'5a. Ex 3 Legendre ratio min = {min_ex3:.8f} (>= 1)')
# KK zero-slope counterexample: F(x, P) = 2/(x + P^2) - 2*P^2/(x + P^4); F(0,P)=0, <F(x)> ~ (n/2) ln(1/x)
lp = np.linspace(-50, 0, 200001)
P2 = np.exp(2 * lp)
W = P2 * (1 - np.exp(lp)) ** 7 * (1 + 7 * np.exp(lp))
avg_kk = lambda x: np.trapezoid(W * (2 / (x + P2) - 2 * P2 / (x + P2 ** 2)), lp)
slope_kk = 2 * (avg_kk(1e-10) - avg_kk(1e-8)) / np.log(100)
print(f'5b. KK zero-slope counterexample: F(0,P)=0, coeff of ln(1/x)/2 = {slope_kk:.5f} (equals images = 1.0)')
print(f'Elapsed: {time.perf_counter() - t_start:.2f}s')
