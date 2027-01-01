"""Independent KLT + worldsheet CFT derivation of 4D heterotic gggg, gggh, gghh, hhhh amplitudes,
plus verification of exact signs, spinor magnitudes, and basis growth/poles in gravsdp.py."""
import numpy as np
from scipy.special import gamma
import json, sys
sys.path.insert(0, "D:/Work/science/veneziano-critical-dimension/multiparticle")
import gravsdp

def dot4(a, b):
    return a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3]

def make_4d_kinematics(s_val, cos_theta, phi=0.0):
    E = np.sqrt(s_val) / 2.0
    st = np.sqrt(1 - cos_theta**2)
    p1 = np.array([E, 0.0, 0.0, E], dtype=complex)
    p2 = np.array([E, 0.0, 0.0, -E], dtype=complex)
    p4p = np.array([E, E*st*np.cos(phi), E*st*np.sin(phi), E*cos_theta], dtype=complex)
    p3p = np.array([E, -E*st*np.cos(phi), -E*st*np.sin(phi), -E*cos_theta], dtype=complex)
    return [p1, p2, -p3p, -p4p]

def spinors(p):
    P = np.array([[p[0] + p[3], p[1] - 1j*p[2]],
                  [p[1] + 1j*p[2], p[0] - p[3]]], dtype=complex)
    if abs(P[0, 0]) >= abs(P[1, 1]):
        norm = np.sqrt(abs(P[0, 0]))
        lam = np.array([P[0, 0], P[1, 0]], dtype=complex) / norm
        tlam = np.array([P[0, 0], P[0, 1]], dtype=complex) / lam[0]
    else:
        norm = np.sqrt(abs(P[1, 1]))
        lam = np.array([P[0, 1], P[1, 1]], dtype=complex) / norm
        tlam = np.array([P[1, 0], P[1, 1]], dtype=complex) / lam[1]
    assert np.max(np.abs(np.outer(lam, tlam) - P)) < 1e-12
    return lam, tlam

def ang(l1, l2): return l1[0]*l2[1] - l1[1]*l2[0]
def sq(t1, t2): return t1[1]*t2[0] - t1[0]*t2[1]

def pol_vec(lam, tlam, hel, ref_lam, ref_tlam):
    if hel == +1:
        M = np.sqrt(2) * np.outer(ref_lam, tlam) / ang(ref_lam, lam)
    else:
        M = -np.sqrt(2) * np.outer(lam, ref_tlam) / sq(ref_tlam, tlam)
    e0 = (M[0,0] + M[1,1]) / 2
    e3 = (M[0,0] - M[1,1]) / 2
    e1 = (M[0,1] + M[1,0]) / 2
    e2 = (M[1,0] - M[0,1]) / (2j)
    return np.array([e0, e1, e2, e3], dtype=complex)

def I_ratio_num(a, b, sv, tv):
    uv = -sv - tv
    # int_0^1 x^(-s-a) (1-x)^(-u-b) dx / (Gamma(-s) Gamma(-u) / Gamma(1+t))
    def g_ratio(shift, val):
        if shift == 0: return 1.0
        if shift > 0:
            r = 1.0
            for k in range(shift): r *= (val + k)
            return r
        else:
            r = 1.0
            for k in range(1, -shift + 1): r /= (val - k)
            return r
    return g_ratio(1 - a, -sv) * g_ratio(1 - b, -uv) / g_ratio(1 - a - b, 1 + tv)

# Represent rational functions of x with denominators x^a (1-x)^b as dict {(a, b): coeff}
# representing coeff * x^(-a) * (1-x)^(-b)!
def mul_poly(d1, d2):
    out = {}
    for (a1, b1), c1 in d1.items():
        for (a2, b2), c2 in d2.items():
            k = (a1 + a2, b1 + b2)
            out[k] = out.get(k, 0j) + c1 * c2
    return {k: v for k, v in out.items() if abs(v) > 1e-15}

def add_poly(d1, d2):
    out = dict(d1)
    for k, v in d2.items():
        out[k] = out.get(k, 0j) + v
    return {k: v for k, v in out.items() if abs(v) > 1e-15}

# Exact z_i - z_j for z1=0, z2=x, z4=1:
# 1/(z1-z2) = -1/x -> {(1,0): -1}
# 1/(z1-z4) = -1   -> {(0,0): -1}
# 1/(z2-z4) = -1/(1-x) -> {(0,1): -1}
INV_Z = {
    (1, 2): {(1, 0): -1.0},
    (2, 1): {(1, 0): +1.0},
    (1, 4): {(0, 0): -1.0},
    (4, 1): {(0, 0): +1.0},
    (2, 4): {(0, 1): -1.0},
    (4, 2): {(0, 1): +1.0},
}

def wick_vectors_exact(vec_indices, ps, es):
    """Exact L^2 * <prod V_v> as dict {(a,b): coeff} for z1=0, z2=x, z4=1, z3=L->inf.
    If 3 in vec_indices, returns L^2 * correlator; otherwise returns O(1) correlator (no L^2)."""
    vlist = list(vec_indices)

    def rec(rem):
        if not rem:
            return {(0, 0): 1.0}
        first = rem[0]
        rest = rem[1:]
        res = {}
        # Option 1: first contracts with KN
        if first == 3:
            # L^2 * (-sqrt(2)) * [ (e3.p2) x / L^2 + (e3.p4) * 1 / L^2 ]
            kn = {}
            c2 = -np.sqrt(2) * dot4(es[3], ps[1])
            c4 = -np.sqrt(2) * dot4(es[3], ps[3])
            if abs(c2) > 1e-15: kn[(-1, 0)] = c2  # x = x^(-(-1))
            if abs(c4) > 1e-15: kn[(0, 0)] = c4
        else:
            kn = {}
            for k in (1, 2, 4):
                if k != first:
                    c = -np.sqrt(2) * dot4(es[first], ps[k - 1])
                    if abs(c) > 1e-15:
                        kn = add_poly(kn, {kk: vv * c for kk, vv in INV_Z[(first, k)].items()})
        if kn:
            res = add_poly(res, mul_poly(kn, rec(rest)))
        # Option 2: first contracts with partner in rest
        for idx, partner in enumerate(rest):
            c = -dot4(es[first], es[partner])
            if abs(c) > 1e-15:
                if first == 3 or partner == 3:
                    # L^2 * (-(e3.ej) / (L - zj)^2) -> -(e3.ej)
                    pair = {(0, 0): c}
                else:
                    iz = INV_Z[(first, partner)]
                    pair = mul_poly(iz, iz)
                    pair = {kk: vv * c for kk, vv in pair.items()}
                res = add_poly(res, mul_poly(pair, rec(rest[:idx] + rest[idx+1:])))
        return res

    return rec(vlist)

def eval_klt(poly_dict, sv, tv):
    uv = -sv - tv
    val = sum(c * I_ratio_num(a, b, sv, tv) for (a, b), c in poly_dict.items())
    return -val / (sv * tv * uv)

ref_p = np.array([1.0, 0.3, -0.7, np.sqrt(1 - 0.09 - 0.49)], dtype=complex)
rl, rtl = spinors(ref_p)

for label, (s0, ct0, phi0) in [("Point 1", (3.7, 0.42, 0.31)), ("Point 2", (5.3, -0.67, 1.13))]:
    ps = make_4d_kinematics(s0, ct0, phi0)
    lams, tlams = zip(*[spinors(p) for p in ps])
    sv = 2 * dot4(ps[0], ps[1]).real
    tv = 2 * dot4(ps[0], ps[3]).real
    uv = 2 * dot4(ps[0], ps[2]).real
    d_val = (1 + sv) * (1 + tv) * (1 + uv)
    A = lambda i, j: ang(lams[i-1], lams[j-1])
    S = lambda i, j: sq(tlams[i-1], tlams[j-1])
    ep = {i: pol_vec(lams[i-1], tlams[i-1], +1, rl, rtl) for i in (1,2,3,4)}
    em = {i: pol_vec(lams[i-1], tlams[i-1], -1, rl, rtl) for i in (1,2,3,4)}

    # Gauge invariance checks (only on Point 1)
    if label == "Point 1":
        # cur3 = L^2 / ((z1-z2)(z2-L)(z1-L)) = 1/(z1-z2) = -1/x
        cur3 = {(1, 0): -1.0}
        # cur2 (legs 1,2 = g; legs 3,4 = h): 1/(z1-z2)^2 = 1/x^2 (L^2 comes from leg 3 vector!)
        cur2 = {(2, 0): 1.0}
        print("=== Gauge invariance checks ===")
        print("  gggh (e4=p4):", abs(eval_klt(mul_poly(cur3, wick_vectors_exact([4], ps, {4: ps[3]})), sv, tv)))
        print("  gghh (e3=p3):", abs(eval_klt(mul_poly(cur2, wick_vectors_exact([3, 4], ps, {3: ps[2], 4: ep[4]})), sv, tv)))
        print("  gghh (e4=p4):", abs(eval_klt(mul_poly(cur2, wick_vectors_exact([3, 4], ps, {3: ep[3], 4: ps[3]})), sv, tv)))
        print("  hhhh (e1=p1):", abs(eval_klt(wick_vectors_exact([1, 2, 3, 4], ps, {1: ps[0], 2: ep[2], 3: em[3], 4: em[4]}), sv, tv)))

    cur3 = {(1, 0): -1.0}
    cur2 = {(2, 0): 1.0}
    print(f"\n=== {label}: s={sv:.4f}, t={tv:.4f}, u={uv:.4f} ===")

    # gggh(4+): <J1 J2 J3> = +i f^{123} / (z12 z23 z13) -> L^2 * 1/((-x)(-L)(-L)) = -1/x = cur3
    v_gggh = eval_klt(mul_poly(cur3, wick_vectors_exact([4], ps, {4: ep[4]})), sv, tv)
    sp_gggh = S(4,1)*S(4,2)/S(1,2) * sv  # mag sqrt(|stu|)
    print("  gggh(4+) / (sp * 1/(stu))              =", v_gggh / (sp_gggh / (sv*tv*uv)))

    # gghh(3+,4+) & (3-,4-) & (3+,4-) & (3-,4+)
    v_gghh_pp = eval_klt(mul_poly(cur2, wick_vectors_exact([3, 4], ps, {3: ep[3], 4: ep[4]})), sv, tv)
    print("  gghh(3+,4+) / ([34]^2 * 1/(s(1+s)))    =", v_gghh_pp / (S(3,4)**2 / (sv*(1+sv))))

    v_gghh_mm = eval_klt(mul_poly(cur2, wick_vectors_exact([3, 4], ps, {3: em[3], 4: em[4]})), sv, tv)
    print("  gghh(3-,4-) / (<34>^2 * 1/(s(1+s)))    =", v_gghh_mm / (A(3,4)**2 / (sv*(1+sv))))

    v_gghh_pm = eval_klt(mul_poly(cur2, wick_vectors_exact([3, 4], ps, {3: ep[3], 4: em[4]})), sv, tv)
    print("  gghh(3+,4-) / ((<41>[13])^2 * 1/(stu)) =", v_gghh_pm / ((A(4,1)*S(1,3))**2 / (sv*tv*uv)))

    v_gghh_mp = eval_klt(mul_poly(cur2, wick_vectors_exact([3, 4], ps, {3: em[3], 4: ep[4]})), sv, tv)
    print("  gghh(3-,4+) / ((<31>[14])^2 * 1/(stu)) =", v_gghh_mp / ((A(3,1)*S(1,4))**2 / (sv*tv*uv)))

    # hhhh(++--)
    v_hh_ppmm = eval_klt(wick_vectors_exact([1, 2, 3, 4], ps, {1: ep[1], 2: ep[2], 3: em[3], 4: em[4]}), sv, tv)
    rat_ppmm = (1 - sv**2 + 2*sv*tv*uv - (tv*uv)**2) / (sv*tv*uv*d_val)
    print("  hhhh(++--) / ([12]^2<34>^2 * rat)      =", v_hh_ppmm / (S(1,2)**2 * A(3,4)**2 * rat_ppmm))

    # hhhh(+++-)
    v_hh_pppm = eval_klt(wick_vectors_exact([1, 2, 3, 4], ps, {1: ep[1], 2: ep[2], 3: ep[3], 4: em[4]}), sv, tv)
    print("  hhhh(+++-) / (([12][13]<41>)^2 /(stu)) =", v_hh_pppm / ((S(1,2)*S(1,3)*A(4,1))**2 / (sv*tv*uv)))

    # hhhh(++++)
    v_hh_pppp = eval_klt(wick_vectors_exact([1, 2, 3, 4], ps, {1: ep[1], 2: ep[2], 3: ep[3], 4: ep[4]}), sv, tv)
    rat_pppp = (2 - sv*tv*uv) / d_val
    print("  hhhh(++++) / (([12]/<34>)^2 * rat)     =", v_hh_pppp / ((S(1,2)/A(3,4))**2 * rat_pppp))
    print("  CHECK hhhh(++++) / ([12]^2[34]^2/s^2 * rat) =", v_hh_pppp / ((S(1,2)*S(3,4)/sv)**2 * rat_pppp))
