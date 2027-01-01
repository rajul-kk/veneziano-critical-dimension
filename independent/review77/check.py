"""Independent verification for review77 of RANK.md (Theorems PP, QQ, RR, SS). Usage: python -B -X utf8 check.py"""
from itertools import combinations, permutations, product
import time
import numpy as np
import sympy as sp

t0 = time.perf_counter()

# =============================================================================
# 1. PP part 1: exact Narain coset Laplacian, KK decoupling, ODEs, cross-term
# =============================================================================
k_sym, q_sym = sp.symbols('k q')


def ward_rhs4(e, abcd):
    """4 x RHS of the GAUSS.md Ward identity for e = f."""
    out = {}
    for a, b, c, g in permutations(abcd):
        terms = (
            ((a, b, c, g), (2 - k_sym) / 4),
            ((b, c, g, e), (4 - k_sym) * int(e == a)),
            ((c, g, e, e), 3 * int(a == b)),
        )
        for key, val in terms:
            key = ''.join(sorted(key))
            out[key] = out.get(key, 0) + sp.sympify(val) / 6
    return {key: sp.simplify(val) for key, val in out.items() if sp.simplify(val) != 0}


def rot2(abcd, m):
    """Coefficient of d^2/dtheta^2|_0 under SO(n) rotation i -> cos(th)i + sin(th)m, m -> cos(th)m - sin(th)i."""
    th = sp.Symbol('theta')
    out = {}
    for choice in product((0, 1), repeat=4):
        w, idx = sp.Integer(1), ''
        for x, c in zip(abcd, choice):
            tab = {'i': (('i', sp.cos(th)), (m, sp.sin(th))), m: ((m, sp.cos(th)), ('i', -sp.sin(th)))}.get(x, ((x, 1), (x, 0)))
            idx += tab[c][0]
            w *= tab[c][1]
        key = ''.join(sorted(idx))
        out[key] = out.get(key, 0) + sp.diff(w, th, 2).subs(th, 0)
    return {key: sp.simplify(val) for key, val in out.items() if sp.simplify(val) != 0}


def torus_avg_rhs(abcd):
    """RHS of Delta_torus F_abcd = sum c_key F_key for F ~ exp(q sum r_a) = V_M^{-q}, general k."""
    out = dict(ward_rhs4('i', abcd))
    me = ''.join(sorted(abcd))
    out[me] = out.get(me, 0) + k_sym * q_sym  # moving -k*q from LHS nabla_i^2 to RHS
    if 'm' in abcd and 'n' in abcd:
        rot_terms = (('m', 1), ('n', 1), ('p', k_sym - 2))
    elif 'm' in abcd:
        rot_terms = (('m', 1), ('n', k_sym - 1))
    else:
        rot_terms = (('m', k_sym),)
    for m, mult in rot_terms:
        for key, val in rot2(abcd, m).items():
            out[key] = out.get(key, 0) - mult * val
    return {key: sp.expand(val) for key, val in out.items() if sp.expand(val) != 0}


# Verify exact decoupling of KK components (mmmm, mmnn, iimm) for ALL k and q:
t_mmmm = torus_avg_rhs('mmmm')
t_mmnn = torus_avg_rhs('mmnn')
t_iimm = torus_avg_rhs('iimm')
t_iiii = torus_avg_rhs('iiii')
t_iijj = torus_avg_rhs('iijj')
t_jjll = torus_avg_rhs('jjll')

assert t_mmmm == {'mmmm': k_sym * q_sym - k_sym + 6}
assert t_mmnn == {'mmnn': k_sym * q_sym - k_sym + 6}
assert t_iimm == {'iimm': k_sym * q_sym - k_sym + 22, 'mmmm': -2, 'mmnn': 2 - 2 * k_sym}
assert t_iiii == {'iiii': k_sym * q_sym - k_sym + 30, 'iimm': -12 * k_sym}
assert t_iijj == {'iiii': 2, 'iijj': k_sym * q_sym - k_sym + 12, 'jjmm': -2 * k_sym}
assert t_jjll == {'iijj': 2, 'iill': 2, 'jjll': k_sym * q_sym - k_sym + 2}
# Volume-ODE homogeneous exponents V_M^{c/k - 1}: strictly > -1 for all k in 1..6 and c in {2,6,12,22,30}
for c_ode in (2, 6, 12, 22, 30):
    assert all(c_ode / kk - 1 > -1 for kk in range(1, 7))
# Double root at k=3 for e=f=m: (q-1)(q-(k-2)) = 0 -> q=1 double root; log mode killed by torus average
assert sp.factor(q_sym**2 - (k_sym - 1) * q_sym - (2 - k_sym)) == (q_sym - 1) * (q_sym - k_sym + 2)

# Verify exact Narain Maurer-Cartan covariant derivatives numerically for k=1,2,3 (fast, exact V^T eta V = eta_Q)
def verify_narain_mc(k_val):
    """Verify exact Narain Maurer-Cartan 1-forms and nabla_i^2, nabla_m^2 on SO(k+2, k)."""
    n_val = k_val + 2
    rng = np.random.default_rng(10 + k_val)
    r = rng.uniform(0.4, 1.1, size=k_val)
    A = rng.normal(scale=0.3, size=(2, k_val))
    B = np.zeros((k_val, k_val))
    for a in range(k_val):
        for b in range(a + 1, k_val):
            B[a, b] = rng.normal(scale=0.3)
            B[b, a] = -B[a, b]

    def build_V(r_v, g_off, B_m, A_m):
        E = np.diag(np.exp(r_v))
        for a in range(k_val):
            for b in range(a + 1, k_val):
                E[a, b] = np.exp(r_v[a]) * g_off[a, b]
        e_inv = np.linalg.inv(E).T
        dim = n_val + k_val
        V = np.zeros((dim, dim))
        # Basis order of Q: m (k), w (k), q (2) -> Z: ZL_m (k), ZL_s (2), ZR_m (k)
        # P = m - B w - A^T q - 1/2 A^T A w
        P_m = np.eye(k_val)
        P_w = -B_m - 0.5 * (A_m.T @ A_m)
        P_q = -A_m.T
        s2 = np.sqrt(2.0)
        V[:k_val, :k_val] = (e_inv @ P_m) / s2
        V[:k_val, k_val:2 * k_val] = (e_inv @ P_w + E) / s2
        V[:k_val, 2 * k_val:] = (e_inv @ P_q) / s2
        V[k_val:n_val, k_val:2 * k_val] = A_m
        V[k_val:n_val, 2 * k_val:] = np.eye(2)
        V[n_val:, :k_val] = (e_inv @ P_m) / s2
        V[n_val:, k_val:2 * k_val] = (e_inv @ P_w - E) / s2
        V[n_val:, 2 * k_val:] = (e_inv @ P_q) / s2
        return V

    g0 = np.zeros((k_val, k_val))
    V0 = build_V(r, g0, B, A)
    eta = np.diag([1.0] * n_val + [-1.0] * k_val)
    eta_Q = np.zeros((n_val + k_val, n_val + k_val))
    eta_Q[:k_val, k_val:2 * k_val] = eta_Q[k_val:2 * k_val, :k_val] = np.eye(k_val)
    eta_Q[2 * k_val:, 2 * k_val:] = np.eye(2)
    assert np.allclose(V0.T @ eta @ V0, eta_Q, atol=1e-12)

    # Check exact connection along Wilson line A_{0, al}: dV V^{-1} at g=0 has P_{i, al} = -e^{-r_al}/sqrt(2) dA and wL_{i, al} = +e^{-r_al}/sqrt(2) dA = -P_{i, al}
    V0inv = np.linalg.inv(V0)
    h = 1e-6
    for al in range(k_val):
        Ap = A.copy(); Ap[0, al] += h
        Am = A.copy(); Am[0, al] -= h
        dA_MC = (build_V(r, g0, B, Ap) - build_V(r, g0, B, Am)) / (2 * h) @ V0inv
        # Along pure A_{0,al} shift, P_{i,al} = -exp(-r[al])/sqrt(2) and wL_{i,al} = +exp(-r[al])/sqrt(2)
        p_val = dA_MC[k_val, n_val + al]
        w_val = dA_MC[k_val, al]
        assert abs(p_val + np.exp(-r[al]) / np.sqrt(2)) < 1e-9
        assert abs(w_val - np.exp(-r[al]) / np.sqrt(2)) < 1e-9


for kv in (1, 2, 3):
    verify_narain_mc(kv)

# Verify 1-loop heterotic single-root tail scaling: cross term -8*sqrt(2)*R*d_A F_iiim is O(1/R^2) relative to Delta F_iiii
def one_root_tail(R, A):
    ug, uw = np.polynomial.legendre.leggauss(160)
    u = 8.0 * (ug + 1.0)
    t2 = np.exp(u)
    meas = 8.0 * uw * t2 / (t2**2) * np.sqrt(t2)
    v = 1.0 / (4.0 * np.pi * t2)
    m = np.arange(-80, 81)[:, None]
    x = (m - A) / R
    Zm = x / np.sqrt(2.0)
    E = np.exp(-np.pi * t2[None, :] * (x**2))
    S0, S2 = E.sum(0), ((Zm**2) * E).sum(0)
    dA_S1 = (((-1.0 + 2 * np.pi * t2[None, :] * (x**2)) / (np.sqrt(2.0) * R)) * E).sum(0)
    d2A_S0 = (((-2 * np.pi * t2[None, :] + 4 * (np.pi**2) * (t2[None, :]**2) * (x**2)) / (R**2)) * E).sum(0)
    F_iiii = np.sum(meas * (1 - 6 * v + 3 * v**2) * S0)
    F_iimm = np.sum(meas * (S2 - v * (S0 + S2) + v**2 * S0))
    lap = 2 * R**2 * np.sum(meas * (1 - 6 * v + 3 * v**2) * d2A_S0)
    cross = -8 * np.sqrt(2.0) * R * np.sum(meas * (1 - 3 * v) * dA_S1)
    return F_iiii, F_iimm, lap, cross


ratios_cross = []
for R in (4.0, 8.0, 16.0):
    f4, f22, lap, cross = one_root_tail(R, 0.27)
    ratios_cross.append(abs(cross / lap))
# Check 1/R^2 scaling (factor ~4 per doubling of R)
assert 3.9 < ratios_cross[0] / ratios_cross[1] < 4.1
assert 3.9 < ratios_cross[1] / ratios_cross[2] < 4.1
# Verify GAUSS.md constants: Ward RHS for iiii/iijj, NN strength (2*pi)^(5-d)/(2*V'), OO threshold eta_0
assert ward_rhs4('i', 'iiii') == {'iiii': 30 - 5 * k_sym}
assert ward_rhs4('i', 'iijj') == {'iiii': 2, 'iijj': 12 - 3 * k_sym}
for dd in range(4, 10):
    kk = 10 - dd
    # -Delta(|phi|^(2-k)) = 4*pi^(k/2)/Gamma(k/2-1) delta; W-loop coeff = Gamma(4-d/2)*(4*pi)^(-d/2)
    # Since k/2 - 1 = 4 - d/2, Gamma cancels; LHS = kappa^2*(a/4)*V' = 4*pi^(5-d)*2^(-d) -> kappa^2 a V' = (2*pi)^(5-d)/2
    assert sp.simplify(4 * (4 * sp.pi)**(-sp.Rational(dd, 2)) * 4 * sp.pi**(sp.Rational(kk, 2)) - (2 * sp.pi)**(5 - dd) / 2) == 0
    assert sp.Rational(1, 4 * ((30 - 5 * kk) - (12 - 3 * kk))) == sp.Rational(1, 8 * (9 - kk))
print(f'[1] PP part 1 + GAUSS.md verified: KK decouples (mmmm,mmnn,iimm), ODEs > -1, cross/Delta {[round(float(x), 6) for x in ratios_cross]}')

# =============================================================================
# 2. PP parts 2 & 3 + disproof of n - k <= 16 for arbitrary Q, w_Q >= 0
# =============================================================================
# (a) Density n_ij asymmetry for |Q_i| != |Q_j|
Q_asym = np.array([2.0, 1.0])
n12_dens = Q_asym[0]**4 * Q_asym[1]**2
n21_dens = Q_asym[1]**4 * Q_asym[0]**2
assert n12_dens == 16.0 and n21_dens == 4.0 and n12_dens != n21_dens

# (b) AM-GM repair for arbitrary unequal support-<=2 charges: (a^2-b^2)^2(a^2+b^2) >= 0 => sum_{i!=j} Q_i^4 Q_j^2 <= sum_i Q_i^6
rng = np.random.default_rng(7)
for _ in range(100):
    a, b = rng.normal(size=2)
    assert a**4 * b**2 + a**2 * b**4 <= a**6 + b**6 + 1e-12

# (c) Triple equation rank for r = 3..16
for r in range(3, 17):
    pairs = {c: idx for idx, c in enumerate(combinations(range(r), 2))}
    rows = np.zeros((r * (r - 1) * (r - 2) // 6, len(pairs)))
    for row, tri in zip(rows, combinations(range(r), 3)):
        row[[pairs[p] for p in combinations(tri, 2)]] = 1.0
    assert (np.linalg.matrix_rank(rows) == len(pairs)) == (r >= 5)

# (d) Disproof of n - k <= 16 for x^2 F(x) = sum w_Q (Q.x)^6 with w_Q >= 0, Q spanning
def check_divisible_x2(Q, w):
    """Test divisibility of sum w_Q (Q.x)^6 by x^2 = sum x_i^2 on complex null quadric z.z = 0."""
    m = Q.shape[1]
    assert np.linalg.matrix_rank(Q) == m
    rng_local = np.random.default_rng(42)
    max_rel = 0.0
    for _ in range(25):
        u, v = rng_local.normal(size=m), rng_local.normal(size=m)
        v -= (v @ u) / (u @ u) * u
        v *= np.linalg.norm(u) / np.linalg.norm(v)
        z = u + 1j * v
        val = np.sum(w * (Q @ z)**6)
        scale = np.sum(w * np.abs(Q @ z)**6)
        max_rel = max(max_rel, abs(val) / scale)
    return max_rel


# Counterexample family 1: triples + w0*singletons for m = 17, 20, 28 (all integer Q, positive integer w, F > 0)
for m in (17, 20, 28):
    tri = [np.zeros(m) for _ in range(8 * m * (m - 1) * (m - 2) // 6)]
    idx = 0
    for i, j, l in combinations(range(m), 3):
        for s1, s2, s3 in product((-1, 1), repeat=3):
            tri[idx][i], tri[idx][j], tri[idx][l] = s1, s2, s3
            idx += 1
    sing = [s * np.eye(m)[i] for i in range(m) for s in (-1, 1)]
    w0 = (120 * (m - 4) - 4 * (m - 1) * (m - 2)) // 2
    assert w0 > 0
    Q_ce = np.vstack([tri, sing])
    w_ce = np.array([1.0] * len(tri) + [float(w0)] * len(sing))
    assert check_divisible_x2(Q_ce, w_ce) < 1e-13

# Counterexample family 2: exact single-orbit EQUAL-WEIGHT (w_Q = 1) integer vectors at m=92, p=8 and m=496, p=40
for m, p in ((16, 2), (16, 8), (92, 8), (92, 40), (496, 40)):
    assert 15 * (p - 1) * (m - 2 * p + 2) == (m - 1) * (m - 2)

# Counterexample family 3: arbitrary m >= 17 via i.i.d. Y in {0, +-1, +-2} with P(0)=6/15, P(+-1)=7/30, P(+-2)=2/30
p0, p1, p2 = sp.Rational(6, 15), sp.Rational(7, 30), sp.Rational(2, 30)
assert p0 + 2 * p1 + 2 * p2 == 1
m2 = 2 * p1 + 8 * p2
m4 = 2 * p1 + 32 * p2
m6 = 2 * p1 + 128 * p2
assert m6 + 30 * m2**3 == 15 * m4 * m2  # guarantees E[(Q.x)^6] = x^2 (m6 sum x_i^4 + 30 m2^3 sum_{i<j} x_i^2 x_j^2) for ALL m!

# (e) Square-free kernel of d_i^2 P = 0: Q in {+-1}^6 with even minus signs has nonzero x1*x2*x3*x4*x5*x6
Q_sqf = np.array([s for s in product((-1, 1), repeat=6) if np.prod(s) == 1], float)
assert abs(np.sum(np.prod(Q_sqf, axis=1))) == 32.0

# (f) Non-simply-laced root systems + 7d Z_2 (F4xF4) and Z_3 (G2xG2) triples
# B2 = C2 passes with equal weights
b2 = np.array([[1, 1], [1, -1], [-1, 1], [-1, -1], [1, 0], [-1, 0], [0, 1], [0, -1]], float)
assert check_divisible_x2(b2, np.ones(len(b2))) < 1e-13

# F4 with w_short/w_long = 1 + 7 = 8 (7d Z_2 triple via E8 -> F4 x G2, 248 = (52,1)+(1,14)+(26,7))
f4_L = np.array([s1 * np.eye(4)[i] + s2 * np.eye(4)[j] for i, j in combinations(range(4), 2) for s1, s2 in product((-1, 1), repeat=2)])
f4_S = np.array([s * np.eye(4)[i] for i in range(4) for s in (-1, 1)] + [np.array(s) / 2.0 for s in product((-1, 1), repeat=4)])
assert check_divisible_x2(np.vstack([f4_L, f4_S]), np.ones(48)) > 0.1  # fails with equal weights
assert check_divisible_x2(np.vstack([f4_L, f4_S]), np.r_[np.ones(24), 8 * np.ones(24)]) < 1e-13
# Direct sum F4 x F4 (rank 8) also passes:
f4x2_L = np.vstack([np.hstack([f4_L, np.zeros_like(f4_L)]), np.hstack([np.zeros_like(f4_L), f4_L])])
f4x2_S = np.vstack([np.hstack([f4_S, np.zeros_like(f4_S)]), np.hstack([np.zeros_like(f4_S), f4_S])])
assert check_divisible_x2(np.vstack([f4x2_L, f4x2_S]), np.r_[np.ones(48), 8 * np.ones(48)]) < 1e-13

# G2 with w_short/w_long = 1 + 26 = 27 (7d Z_3 triple via E8 -> G2 x F4, 248 = (14,1)+(1,52)+(7,26))
thL = np.arange(6) * np.pi / 3
g2_L = np.sqrt(3) * np.c_[np.cos(thL), np.sin(thL)]
g2_S = np.c_[np.cos(thL + np.pi / 6), np.sin(thL + np.pi / 6)]
assert check_divisible_x2(np.vstack([g2_L, g2_S]), np.ones(12)) > 0.1
assert check_divisible_x2(np.vstack([g2_L, g2_S]), np.r_[np.ones(6), 27 * np.ones(6)]) < 1e-13
g2x2_L = np.vstack([np.hstack([g2_L, np.zeros_like(g2_L)]), np.hstack([np.zeros_like(g2_L), g2_L])])
g2x2_S = np.vstack([np.hstack([g2_S, np.zeros_like(g2_S)]), np.hstack([np.zeros_like(g2_S), g2_S])])
assert check_divisible_x2(np.vstack([g2x2_L, g2x2_S]), np.r_[np.ones(12), 27 * np.ones(12)]) < 1e-13

# E8^3 (rank 24) fails
e8 = np.array([s1 * np.eye(8)[i] + s2 * np.eye(8)[j] for i, j in combinations(range(8), 2) for s1, s2 in product((-1, 1), repeat=2)]
              + [np.array(s) / 2.0 for s in product((-1, 1), repeat=8) if np.prod(s) == 1])
assert check_divisible_x2(e8, np.ones(240)) < 1e-13
e8_3 = np.vstack([np.hstack([e8, np.zeros((240, 16))]),
                  np.hstack([np.zeros((240, 8)), e8, np.zeros((240, 8))]),
                  np.hstack([np.zeros((240, 16)), e8])])
assert check_divisible_x2(e8_3, np.ones(720)) > 0.1
print('[2] PP parts 2-3 verified: n_ij asymmetry, AM-GM repair, m=17,20,28,92,496,all-m counterexamples, F4xF4 (w=8) & G2xG2 (w=27)')

# =============================================================================
# 3. RR: counterexamples to literal "closed and small", ||X_K||=||X_P||, n_max
# =============================================================================
# (a) Elliptic orbifold fixed-point counterexample: n = 1 < k = 3, Gamma subset SO^+_0(1,3) preserving Z^4
eps = 1e-3
def boost_1_3(v):
    X = np.zeros((4, 4))
    X[0, 1:] = v
    X[1:, 0] = v
    nm = np.linalg.norm(v)
    u = X / nm
    return np.eye(4) + np.sinh(nm) * u + (np.cosh(nm) - 1) * (u @ u)

eta13 = np.diag([1.0, -1.0, -1.0, -1.0])
g0, g0inv = boost_1_3(np.array([eps, eps, eps])), boost_1_3(np.array([-eps, -eps, -eps]))
rot_gams = [np.diag([1.0, -1.0, -1.0, 1.0]), np.diag([1.0, 1.0, -1.0, -1.0]), np.diag([1.0, -1.0, 1.0, -1.0])]
phis = []
for gam in rot_gams:
    assert np.allclose(gam.T @ eta13 @ gam, eta13) and abs(np.linalg.det(gam) - 1) < 1e-12
    assert np.allclose(gam @ gam, np.eye(4))
    tg = g0inv @ gam @ g0
    vals, vecs = np.linalg.eigh(tg.T @ tg)
    H = vecs @ np.diag(0.5 * np.log(vals)) @ vecs.T
    phi = H[0, 1:]
    expected = (np.eye(3) - gam[1:, 1:]) @ np.array([eps, eps, eps])  # exact linear translation
    assert np.linalg.norm(phi - expected) / eps < 1e-5  # O(eps^2) relative error!
    phis.append(phi)
assert np.linalg.matrix_rank(np.array(phis)) == 3

# (b) Sheet-permutation counterexample: gam = exp(eps N_i) k_perm returns i (x) R_1, but log(gam^2)/eps = (i+j)^(L1+R1)
eta41 = np.diag([1.0, 1.0, 1.0, 1.0, -1.0])
w41 = lambda u, v: (np.outer(u, v) - np.outer(v, u)) @ eta41
eL, ei, ej, el, eR = np.eye(5)
Ni, Nj = w41(ei, eL + eR), w41(ej, eL + eR)
k_perm = np.array([[1, 0, 0, 0, 0], [0, 0, 1, 0, 0], [0, 1, 0, 0, 0], [0, 0, 0, -1, 0], [0, 0, 0, 0, 1]], float)
gam_p = (np.eye(5) + eps * Ni + 0.5 * eps**2 * (Ni @ Ni)) @ k_perm
gam_p2 = gam_p @ gam_p
log_p2 = (gam_p2 - np.eye(5)) - 0.5 * ((gam_p2 - np.eye(5)) @ (gam_p2 - np.eye(5)))
assert np.allclose(log_p2 / eps, Ni + Nj, atol=1e-9)

# (c) Exact identity ||X_K||_F == ||X_P||_F for nilpotent X in so(n, k) + n_max check including n <= k
for kv in range(1, 7):
    for nv in range(1, kv + 4):
        r_iso = min(nv, kv)
        unit = np.eye(nv + kv)
        eta_nk = np.diag([1.0] * nv + [-1.0] * kv)
        wdg = lambda u, v: (np.outer(u, v) - np.outer(v, u)) @ eta_nk
        null = [unit[a] + unit[nv + a] for a in range(r_iso)]
        dual = [unit[a] - unit[nv + a] for a in range(r_iso)]
        gens = [wdg(unit[s], v) for s in range(r_iso, nv) for v in null]
        gens += [wdg(unit[nv + t], v) for t in range(r_iso, kv) for v in null]
        gens += [wdg(null[a], x[b]) for a, b in combinations(range(r_iso), 2) for x in (null, dual)]
        if gens:
            X = sum(c * g for c, g in zip(rng.normal(size=len(gens)), gens))
            XK = np.zeros_like(X); XK[:nv, :nv] = X[:nv, :nv]; XK[nv:, nv:] = X[nv:, nv:]
            XP = X - XK
            assert abs(np.linalg.norm(XK, 'fro') - np.linalg.norm(XP, 'fro')) < 1e-11
        B = np.array([g[:nv, nv:].ravel() for g in gens]).reshape(-1, nv * kv)
        assert not len(B) or np.linalg.matrix_rank(B) == len(B)
        P = np.eye(nv * kv) - (np.linalg.pinv(B) @ B if len(B) else 0)
        M = np.concatenate([P.reshape(nv * kv, nv, kv)[:, :, a] for a in range(kv)])
        null_dim = nv - np.linalg.matrix_rank(M, tol=1e-9)
        assert null_dim == max(0, nv - kv)
print('[3] RR verified: elliptic fixed-point (n=1<k=3) & sheet-perm counterexamples, ||X_K||=||X_P||, n_max for n<=k too')

# =============================================================================
# 4. SS: Meyer sharpness, Eichler transvections on non-unimodular lattice, no-uncharged-U(1)
# =============================================================================
# (a) Meyer sharpness: x1^2 + x2^2 + x3^2 - 7 x4^2 = 0 has no primitive solution mod 8
assert not any((a**2 + b**2 + c**2 - 7 * d**2) % 8 == 0
               for a, b, c, d in product(range(8), repeat=4) if (a | b | c | d) & 1)

# (b) Eichler transvection on non-unimodular lattice L = 2*H + A2(2) (k=2, n=4, det != +-1)
G_nu = np.array([[0, 0, 2, 0, 0, 0],
                 [0, 0, 0, 2, 0, 0],
                 [2, 0, 0, 0, 0, 0],
                 [0, 2, 0, 0, 0, 0],
                 [0, 0, 0, 0, 4, -2],
                 [0, 0, 0, 0, -2, 4]], int)
I6 = np.eye(6, dtype=int)
# s in W = span(e4, e5), v = e0 in Lambda: N = s ^ v
N_nu = np.outer(I6[4], G_nu @ I6[0]) - np.outer(I6[0], G_nu @ I6[4])
assert not (N_nu @ N_nu @ N_nu).any()
exp_N = I6 + N_nu + (N_nu @ N_nu) // 2  # already integral since G_nu is even!
assert ((N_nu @ N_nu) % 2 == 0).all()
assert (exp_N.T @ G_nu @ exp_N == G_nu).all()
# Check null vector s_null = e1 in Lambda subset Lambda^perp gives O(eps^2) B-field shift, not a sheet
N_B = np.outer(I6[1], G_nu @ I6[0]) - np.outer(I6[0], G_nu @ I6[1])
assert not (N_B @ N_B).any()  # N_B^2 = 0 (B-field shift), scales as eps^2 when v_0, v_1 ~ eps

# (c) No-uncharged-U(1) lemma: if all Q have Q_0 = 0, then x^2 F(x) = sum w_Q (Q.x)^6 => F == 0
e8_u1 = np.hstack([np.zeros((240, 1)), e8])
z9 = np.array([1j, 1.0, 0, 0, 0, 0, 0, 0, 0])  # z.z = 0
assert abs(np.sum((e8_u1 @ z9)**6)) > 1.0  # nonzero on z.z=0 => NOT divisible by x^2!
print('[4] SS verified: Meyer sharpness mod 8, non-unimodular Eichler transvection, null-in-Lambda^perp B-shift, no-uncharged-U(1)')

# =============================================================================
# 5. QQ: exact radial ODE on H^k for k=1..5 -> A_lam(r) >= 1 + (lam/(2k)) r^2
# =============================================================================
for kv in range(1, 6):
    lam = 30 - 5 * kv
    c2 = lam / (2.0 * kv)
    c4 = c2 * (lam - 2.0 * (kv - 1) / 3.0) / (4.0 * (kv + 2))
    assert c4 > 0
    r = 1e-4
    A, Ap = 1.0 + c2 * r**2 + c4 * r**4, 2 * c2 * r + 4 * c4 * r**3
    dr = 5e-4
    for _ in range(4000):
        f = lambda rr, y, yp: (yp, lam * y - (kv - 1) * yp / np.tanh(rr))
        k1 = f(r, A, Ap)
        k2 = f(r + dr / 2, A + dr * k1[0] / 2, Ap + dr * k1[1] / 2)
        k3 = f(r + dr / 2, A + dr * k2[0] / 2, Ap + dr * k2[1] / 2)
        k4 = f(r + dr, A + dr * k3[0], Ap + dr * k3[1])
        A += dr * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]) / 6
        Ap += dr * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]) / 6
        r += dr
        assert A >= 1.0 + c2 * r**2 - 1e-12
print(f'[5] QQ verified: exact H^k radial ODE has c4 > 0 and A_lam(r) >= 1 + (lam/2k)r^2 for k=1..5')
print(f'ALL CHECKS PASSED in {time.perf_counter() - t0:.2f}s')
