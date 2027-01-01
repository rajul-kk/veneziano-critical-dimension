"""First-principles Jacob-Wick partial-wave decomposition of the exact KLT heterotic amplitudes
(gggg, gggh, gghh, hhhh) with NO sign fixing, compared entry-by-entry against gravsdp.py!"""
import numpy as np
from scipy.special import eval_jacobi, gammaln, roots_legendre
import sys
sys.path.insert(0, "D:/Work/science/veneziano-critical-dimension/multiparticle")
import gravsdp

def dot4(a, b):
    return a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3]

def rot_y(theta, v):
    c, s = np.cos(theta), np.sin(theta)
    return np.array([v[0], c*v[1] + s*v[3], v[2], -s*v[1] + c*v[3]], dtype=complex)

def jw_kinematics(m, cos_th):
    """Jacob-Wick s-channel CM frame at s = m, scattering angle theta (phi=0):
    1 (+z) + 2 (-z) -> 4' (theta) + 3' (theta + pi).
    Returns incoming momenta [p1,p2,p3,p4] and incoming polarization dicts ep_in, em_in
    where ep_in[i] corresponds to OUTGOING/INCOMING physical particle helicity +1:
      for i=1,2 (incoming): e_in = e_i^{h}
      for i=3,4 (outgoing 3',4'): e_in = (e_{i'}^{h})^* (so physical outgoing helicity is h!)
    """
    th = np.arccos(cos_th)
    E = np.sqrt(m) / 2.0
    p1 = np.array([E, 0, 0, E], dtype=complex)
    p2 = np.array([E, 0, 0, -E], dtype=complex)
    p4p = rot_y(th, p1)
    p3p = rot_y(th, p2)
    ps = [p1, p2, -p3p, -p4p]

    # Standard Jacob-Wick helicity vectors for particle 1 (along +z):
    # J_z e_+ = +e_+, J_z e_- = -e_-, with e_+ . e_- = -1 (in mostly-minus metric!)
    e1p = np.array([0, -1, -1j, 0], dtype=complex) / np.sqrt(2)
    e1m = np.array([0, +1, -1j, 0], dtype=complex) / np.sqrt(2)
    # Particle 2 (along -z) obtained by Jacob-Wick second-particle convention: R_y(pi) times (-1)^(s - lambda)?
    # Let's use pure R_y(pi) first (Jacob-Wick phase (-1)^(s-h) is a state phase on particle 2, tracked carefully!).
    # Wait: under R_y(pi), (-x, y, -z):
    #   R_y(pi) e1p = (0, +1, -1j, 0)/sqrt(2) = e1m!
    # Check helicity along -z: (-J_z) e1m = -(-1) e1m = +1 e1m! YES!
    # Wait: in Jacob-Wick, |p2, h2> = (-1)^(s - h2) exp(-i pi J_y) |p1, h2>!
    # For spin s = 1: (-1)^(1 - (+1)) = +1 for h2 = +1; (-1)^(1 - (-1)) = +1 for h2 = -1!
    # BOTH ARE +1 for integer spin s = 1 and h2 = +/-1!
    # Check spin-0 scalar (s=0, h=0): (-1)^0 = +1!
    e2p = rot_y(np.pi, e1p)   # = (0, +1, -1j, 0)/sqrt(2)
    e2m = rot_y(np.pi, e1m)   # = (0, -1, -1j, 0)/sqrt(2)

    # Outgoing particles 4' and 3' obtained by R_y(theta) applied to 1 and 2!
    e4p_out = rot_y(th, e1p)
    e4m_out = rot_y(th, e1m)
    e3p_out = rot_y(th, e2p)
    e3m_out = rot_y(th, e2m)

    # Verify orthogonality and normalization
    for p, ep, em in [(p1, e1p, e1m), (p2, e2p, e2m), (p4p, e4p_out, e4m_out), (p3p, e3p_out, e3m_out)]:
        assert abs(dot4(p, ep)) < 1e-13 and abs(dot4(p, em)) < 1e-13
        assert abs(dot4(ep, ep.conj()) + 1) < 1e-13 and abs(dot4(em, em.conj()) + 1) < 1e-13
        assert abs(dot4(ep, em.conj())) < 1e-13

    # For incoming amplitude legs 3, 4 (conjugate of outgoing 3', 4'):
    # Note: e_in(phys +) = (e_out(phys +))^*
    e_in = {
        (1, +1): e1p, (1, -1): e1m,
        (2, +1): e2p, (2, -1): e2m,
        (3, +1): e3p_out.conj(), (3, -1): e3m_out.conj(),
        (4, +1): e4p_out.conj(), (4, -1): e4m_out.conj(),
    }
    return ps, e_in

# Exact residue of KLT amplitude at s = m (coefficient of 1/(m - s)):
# Recall M = -(sin(pi s)/pi) * K_L * B(s,t) * A_bos(1243)
#         = -K_L * (G_VS / (s*t*u)) * (A_bos(1243) / B(s,u))
# At s = m, Res_{m-s} G_VS = g_m(t) = (t*u/m) * prod_{k=1}^{m-1} ((t+k)/k)^2
# So Res_{m-s} M / K_L = -(g_m(t) / (m * t * u)) * (A_bos(1243) / B(s, u))|_{s=m}
# Wait: check sign! For gggg double trace Tr(14)Tr(23) (t-channel), A_bos/B = I_ratio(0, 0) = t*u/(1+t) * ...
# Wait: earlier we got dt_14_23 = -1/(t(t+1)) * G_VS, so Res_{m-s} dt_14_23 = -g_m(t)/(t(t+1)) > 0!
# Let's check exact residue directly from I_ratio_num!

def I_ratio_num(a, b, sv, tv):
    uv = -sv - tv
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

INV_Z = {
    (1, 2): {(1, 0): -1.0}, (2, 1): {(1, 0): +1.0},
    (1, 4): {(0, 0): -1.0}, (4, 1): {(0, 0): +1.0},
    (2, 4): {(0, 1): -1.0}, (4, 2): {(0, 1): +1.0},
}

def wick_vectors_exact(vec_indices, ps, es):
    vlist = list(vec_indices)
    def rec(rem):
        if not rem: return {(0, 0): 1.0}
        first, rest = rem[0], rem[1:]
        res = {}
        if first == 3:
            kn = {}
            c2 = -np.sqrt(2) * dot4(es[3], ps[1])
            c4 = -np.sqrt(2) * dot4(es[3], ps[3])
            if abs(c2) > 1e-15: kn[(-1, 0)] = c2
            if abs(c4) > 1e-15: kn[(0, 0)] = c4
        else:
            kn = {}
            for k in (1, 2, 4):
                if k != first:
                    c = -np.sqrt(2) * dot4(es[first], ps[k - 1])
                    if abs(c) > 1e-15:
                        kn = add_poly(kn, {kk: vv * c for kk, vv in INV_Z[(first, k)].items()})
        if kn: res = add_poly(res, mul_poly(kn, rec(rest)))
        for idx, partner in enumerate(rest):
            c = -dot4(es[first], es[partner])
            if abs(c) > 1e-15:
                if first == 3 or partner == 3:
                    pair = {(0, 0): c}
                else:
                    iz = INV_Z[(first, partner)]
                    pair = {kk: vv * c for kk, vv in mul_poly(iz, iz).items()}
                res = add_poly(res, mul_poly(pair, rec(rest[:idx] + rest[idx+1:])))
        return res
    return rec(vlist)

def res_klt(poly_dict, m, tv):
    """Exact residue at s = m (coeff of 1/(m-s)) of M / K_L, using exact cancellation of Gamma(-s) poles if any."""
    uv = -m - tv
    # g_m = (t*u/m) * poch^2
    poch = np.prod([(tv + k) / k for k in range(1, m)]) if m > 1 else 1.0
    gm = (tv * uv / m) * poch**2
    val = sum(c * I_ratio_num(a, b, m, tv) for (a, b), c in poly_dict.items())
    return -gm * val / (m * tv * uv)

# Exact standard Wigner small-d matrix d^J_{m1, m2}(theta) = <J m1 | exp(-i theta J_y) | J m2>!
# Formula (Rose / Sakurai / PDG / Jacob-Wick):
# For m1 >= |m2| or general (m1, m2):
#   d^J_{m1, m2}(th) = sum_k (-1)^(k - m2 + m1) sqrt((J+m1)!(J-m1)!(J+m2)!(J-m2)!) / (k! (J+m2-k)! (J-m1-k)! (k+m1-m2)!)
#                       * cos(th/2)^(2J + m2 - m1 - 2k) * sin(th/2)^(2k + m1 - m2)
# Check d^1_{1, 1}(th) = (1+cos th)/2, d^1_{1, -1}(th) = (1-cos th)/2, d^1_{1, 0}(th) = -sin(th)/sqrt(2), d^1_{0, 1}(th) = +sin(th)/sqrt(2)!
from math import factorial

def wigner_d_exact(J, m1, m2, cos_th):
    if J < max(abs(m1), abs(m2)): return 0.0
    c2 = np.sqrt((1 + cos_th) / 2.0)
    s2 = np.sqrt((1 - cos_th) / 2.0)
    pref = np.sqrt(factorial(J+m1)*factorial(J-m1)*factorial(J+m2)*factorial(J-m2))
    total = 0.0
    for k in range(0, 2*J + 1):
        d1, d2, d3, d4 = k, J + m2 - k, J - m1 - k, k + m1 - m2
        if d1 >= 0 and d2 >= 0 and d3 >= 0 and d4 >= 0:
            sign = -1 if ((k + m1 - m2) % 2) else 1
            total += sign * (c2**(2*J + m2 - m1 - 2*k)) * (s2**(2*k + m1 - m2)) / (factorial(d1)*factorial(d2)*factorial(d3)*factorial(d4))
    return pref * total

# Quick sanity check on Wigner d!
th0 = 0.73; c0 = np.cos(th0)
assert abs(wigner_d_exact(1, 1, 1, c0) - (1+c0)/2) < 1e-14
assert abs(wigner_d_exact(1, 1, -1, c0) - (1-c0)/2) < 1e-14
assert abs(wigner_d_exact(1, 1, 0, c0) - (-np.sin(th0)/np.sqrt(2))) < 1e-14
assert abs(wigner_d_exact(1, 0, 1, c0) - (+np.sin(th0)/np.sqrt(2))) < 1e-14
assert abs(wigner_d_exact(2, 2, 0, c0) - (np.sqrt(3/8)*np.sin(th0)**2)) < 1e-14
assert abs(wigner_d_exact(2, 0, 2, c0) - (np.sqrt(3/8)*np.sin(th0)**2)) < 1e-14

# Notice in Jacob-Wick: <theta, 0; h4', h3' | T | 0, 0; h1, h2> = sum_J (2J+1) T^J_{lam_f, lam_i} d^J_{lam_i, lam_f}(theta)
# where lam_i = h1 - h2, lam_f = h4' - h3'!
# Let's check the EXACT residue matrices at level m = 1, 2, 3, 4 for SU(4) in:
#   (A) Adjoint channel (odd J): basis {|gg, adj_A>, |g h+>_+ = (|gh+> + |gh->)/sqrt(2)} and |g h->_- = (|gh+> - |gh->)/sqrt(2)!
#       Wait: check identical particle normalization for |gg, adj_A>!
#       In Fock space, a normalized 2-gluon state with colour vector c_{ab} (sum |c_{ab}|^2 = 1, c_{ba} = -c_{ab} for adj_A!) is:
#         |c; p1, p2> = (1/sqrt(2)) sum_{a,b} c_{ab} a^dag_a(p1) a^dag_b(p2) |0>  ?!
#       CHECK THIS!
#       <c; p1, p2 | c; p1, p2> = (1/2) sum_{a,b,d,e} c^*_{de} c_{ab} <0| a_e(p2) a_d(p1) a^dag_a(p1) a^dag_b(p2) |0>
#       For p1 != p2, only (d=a, e=b) contracts: = (1/2) sum |c_{ab}|^2 = 1/2!
#       WAIT: for fixed momenta p1 != p2, |p1,a; p2,b> = a^dag_a(p1) a^dag_b(p2) |0> ALREADY has norm 1!
#       The 1/sqrt(2) identical-particle factor ONLY appears when integrating over the FULL 4pi solid angle (since integrating over all Omega double-counts {p1, p2} = {p2, p1}!!)!
#       Let's verify that!
#       Take the unitarity cut (optical theorem / partial-wave completeness):
#         sum_{states} |psi><psi| = (1/2!) int dOmega / (4pi) sum_{a,b} |Omega; a, b><Omega; a, b|  (for identical gluons!)
#                                 = (1)   int dOmega / (4pi) sum_a     |Omega; g_a, h><Omega; g_a, h|  (for distinguishable g and h!)
#                                 = (1/2!) int dOmega / (4pi)          |Omega; h+, h+><Omega; h+, h+|  (for identical h+, h+!)
#                                 = (1)   int dOmega / (4pi)          |Omega; h+, h-><Omega; h+, h-|  (for distinguishable h+, h-!)
#       YES!! EVERY PAIR OF IDENTICAL SPECIES GETS A FACTOR OF 1/sqrt(2) PER EXTERNAL PAIR (i.e. 1/2 in diagonal, 1/sqrt(2) in off-diagonal)!!
#       CHECK COLOUR FACTORS TOO!
#       1. Adjoint A (antisymmetric in a,b): normalized colour state for fixed adjoint index e:
#          c^{(e)}_{ab} = (i f^{abe}) / sqrt(2 N)  (since sum_{a,b} |f^{abe}|^2 = 2 N when Tr(T^a T^b) = delta^{ab}!)
#          Check <gg, adj_e | T | g_e h>:
#            Identical-particle factor on |gg>: 1/sqrt(2)!
#            Colour contraction: sum_{a,b} (c^{(e)}_{ab})^* * (i f^{ab e}) = sum |f^{abe}|^2 / sqrt(2N) = sqrt(2 N)!
#            Combined factor on <gg, adj_e | T | g_e h>: (1/sqrt(2)) * sqrt(2 N) = sqrt(N)!!
#          WAIT A SECOND! In <gg, adj_e | T | (|g_e h+> + |g_e h->)/sqrt(2)>:
#            There is ANOTHER 1/sqrt(2) from normalizing (|gh+> + |gh->)/sqrt(2), AND two equal terms (<gg|T|gh+> + <gg|T|gh->) = 2 <gg|T|gh+> -> factor 2/sqrt(2) = sqrt(2)!
#            Wait: so sqrt(N) * sqrt(2) = sqrt(2 N)?!
#            HOLD EVERYTHING!! CHECK gravsdp.py LINE 94 RIGHT NOW!!
#            In gravsdp.py line 94:
#              M[0, 1] = M[1, 0] = np.sqrt(2 * N) / np.sqrt(2) * wave(gg_gh, 1, 0)  # = sqrt(N) * wave(gg_gh)
#              M[0, 0] = val  (= (1/2) * eig_gg!)
#              M[1, 1] = e + o  (= wave(gh+ -> gh+) + wave(gh+ -> gh-)!)
#            HOLD ON! Look at M[1, 1] = e + o (NOT (e+o)/2) vs M[0, 1] = sqrt(N) * wave!
#            Let's check the EXACT factors in our first-principles calculation right now!!

N = 4
DIM = N*N - 1

# First-principles current correlators for (1,2,4,3) -> z1=0, z2=x, z4=1, z3=L->inf:
# 1. gggg (six colour structures: s0=Tr1234+4321, s1=Tr1243+3421, s2=Tr1324+4231, d0=Tr12Tr34, d1=Tr14Tr23, d2=Tr13Tr24):
C_st0 = {(1, 0): -1.0}                # -1/x
C_st1 = {(1, 1): +1.0}                # -1/(x(x-1)) = +1/(x(1-x))
C_st2 = {(0, 1): -1.0}                # 1/(x-1) = -1/(1-x)
C_dt0 = {(2, 0): +1.0}                # 1/x^2
C_dt1 = {(0, 0): +1.0}                # 1
C_dt2 = {(0, 2): +1.0}                # 1/(1-x)^2

# 2. gggh: <J^1 J^2 J^3> = +i f^{123} / (z12 z23 z13) -> L^2 * 1/((-x)(-L)(-L)) = -1/x!
#    Wait: leg 3 is outgoing gluon 3' (index c = 3), leg 4 is outgoing graviton 4'!
#    Colour factor for (1_a, 2_b -> 4'_h, 3'_c) is +i f^{abc}!
#    Wait: with c^{(c)}_{ab} = (i f^{abc}) / sqrt(2N) (or real antisymmetric f^{abc}/sqrt(2N)):
#    WAIT: if |gg, adj_c> = sum_{a,b} (f^{abc}/sqrt(2N)) |a, b> (REAL!), then
#      <g_c h | T | gg, adj_c> has colour sum_{a,b} (f^{abc}/sqrt(2N)) * (i f^{abc}) = +i * sqrt(2N)!
#    Notice the factor of i! That means |gg, adj_c> with REAL f^{abc} vs IMAGINARY i f^{abc} just rotates the phase of |gg, adj_c> by i (which cancels in |M_01|^2, and in a Hermitian matrix M_01 = M_10^*!).
#    Even better: choose |gg, adj_c> = (1/sqrt(2)) sum_{a,b} (i f^{abc}/sqrt(2N)) |a, b> (normalized INCLUDING identical-particle 1/sqrt(2)!)
#    Wait: check Hermitian conjugate of <3'_c, 4'_h | T | 1_a, 2_b>!
#    Let's compute the FULL complex Hermitian matrix directly using normalized states!

# Normalized 2-particle states in s-channel (INCLUDING 1/sqrt(2) for identical particles!):
# Adjoint (fixed index c, fixed odd J):
#   |1> = |gg, adj_c> = (1/sqrt(2)) * sum_{a,b} (i f^{abc} / sqrt(2N)) |g_a, g_b>
#   |2> = |g_c, h+>   (distinguishable g and h+, NO 1/sqrt(2)!)
#   |3> = |g_c, h->
#   Wait: in |2> and |3>, particle 1 is g_c (along +z) and particle 2 is h^+/- (along -z)!
#   Check: for 1_g 2_g -> 4'_h 3'_g vs 1_g 2_g -> 4'_g 3'_h!
#   In our setup, 1+2 -> 4'+3', so particle 4' is along +theta (matches 1) and 3' is along theta+pi (matches 2)!
#   So for |2> = |1=g_c, 2=h+>, the outgoing mirror state is <4'=g_c, 3'=h+|!!
#   LET'S BE 100% CONSISTENT ABOUT WHICH LEG IS g AND WHICH LEG IS h IN ALL AMPLITUDES!
#   - In gg -> gh: 1=g_a, 2=g_b -> 4'=g_c, 3'=h^+/-! (So leg 3 is the vector, legs 1,2,4 are currents!)
#   - In gh -> gh: 1=g_c, 2=h^+/- -> 4'=g_c, 3'=h^+/-! (So legs 2,3 are vectors, legs 1,4 are currents!)
#   - In gg -> hh: 1=g_a, 2=g_b -> 4'=h^s4, 3'=h^s3! (So legs 3,4 are vectors, legs 1,2 are currents!)
#   - In hh -> hh: 1=h^s1, 2=h^s2 -> 4'=h^s4, 3'=h^s3! (All legs 1,2,3,4 are vectors!)

# Current correlators for EACH leg assignment (z1=0, z2=x, z4=1, z3=L->inf):
# - legs (1,2,4) currents (for gg -> g(4') h(3')):
#   <J^1 J^2 J^4> = +i f^{124} / ((z1-z2)(z2-z4)(z1-z4)) = +i f^{124} / ((-x)(x-1)(-1)) = -i f^{124} / (x(1-x))!
#   (Check: z12 = -x, z24 = -(1-x), z14 = -1 -> product = -x(1-x) -> 1/product = -1/(x(1-x))! And L^2 comes from vector at leg 3!)
cur_124 = {(1, 1): -1.0}  # times (+i f^{124})

# - legs (1,4) currents (for g(1) h(2) -> g(4') h(3')):
#   <J^1 J^4> = delta^{14} / (z1-z4)^2 = delta^{14} / (-1)^2 = +delta^{14}! (And L^2 comes from vector at leg 3!)
cur_14 = {(0, 0): +1.0}

# - legs (1,2) currents (for g(1) g(2) -> h(4') h(3')):
#   <J^1 J^2> = delta^{12} / (z1-z2)^2 = delta^{12} / x^2! (And L^2 comes from vector at leg 3!)
cur_12 = {(2, 0): +1.0}

# Check SU(4) eigenvalues on adj_A (eigs = [4, -4, 0, 0, 1, -1]) and singlet (eigs = [7.5, 7.5, -0.5, 15, 1, 1])!
adj_eigs = [4.0, -4.0, 0.0, 0.0, 1.0, -1.0]
sng_eigs = [7.5, 7.5, -0.5, 15.0, 1.0, 1.0]
C_gggg = [C_st0, C_st1, C_st2, C_dt0, C_dt1, C_dt2]

for m in (1, 2, 3):
    print(f"\n================ LEVEL m = {m} ================")
    c_nodes, w_nodes = roots_legendre(2*m + 10)
    # Precompute amplitudes on quadrature grid
    # 1. gggg in adj_A and singlet (with 1/2 for identical gg on BOTH sides!)
    T_gg_adj = np.zeros(len(c_nodes), complex)
    T_gg_sng = np.zeros(len(c_nodes), complex)
    # 2. gg -> g h^+ and gg -> g h^- (in adj_A, with 1/sqrt(2) for identical gg on left, colour factor sum (i f^{ab4}/sqrt(2N))^* (i f^{ab4}) = +sqrt(2N)!)
    #    Wait: check! |gg, adj_c> = (1/sqrt(2)) sum (i f^{abc}/sqrt(2N)) |a,b>.
    #    Matrix element <4'_c, 3'_h | T | gg, adj_c> = (1/sqrt(2)) sum_{a,b} (i f^{abc}/sqrt(2N)) * (i f^{abc} * amp_124)!
    #    Wait: (i)^2 = -1 if we don't conjugate the ket, OR if ket has (-i f^{abc}) then (-i)(+i) = +1!
    #    Wait: in <a, b | T | c, d>, ket |a,b> gets +c_{ab}, bra <d,c| gets c^*_{dc}!
    #    If |gg, adj_c> = sum_{a,b} (i f^{abc}/sqrt(2N)) |a,b> / sqrt(2), then <g_c h | T | gg, adj_c> has sum (i f^{abc}/sqrt(2N)) * (i f^{abc}) = -sqrt(2N)!
    #    Whereas with |gg, adj_c> = sum_{a,b} (-i f^{abc}/sqrt(2N)) |a,b> / sqrt(2), it has +sqrt(2N)! (Just an overall phase choice of |gg, adj_c>!)
    T_gg_ghp = np.zeros(len(c_nodes), complex)
    T_gg_ghm = np.zeros(len(c_nodes), complex)
    # 3. gh -> gh (diagonal in colour delta^{14} = 1, distinguishable g and h so NO 1/sqrt(2)!):
    T_ghp_ghp = np.zeros(len(c_nodes), complex)
    T_ghp_ghm = np.zeros(len(c_nodes), complex)
    T_ghm_ghp = np.zeros(len(c_nodes), complex)
    T_ghm_ghm = np.zeros(len(c_nodes), complex)
    # 4. gg(singlet) -> hh:
    #    Normalized singlet state |gg, sng> = (1/sqrt(2)) * sum_a (1/sqrt(DIM)) |a, a>
    #    Colour sum for <h,h | T | gg, sng> with delta^{12}: (1/sqrt(2)) * sum_a (1/sqrt(DIM)) * 1 = sqrt(DIM / 2)!
    #    Identical-particle factors on |hh>:
    #      |h+ h+> = (1/sqrt(2)) |4'=h+, 3'=h+> -> extra 1/sqrt(2) on <h+ h+|!
    #      |h- h-> = (1/sqrt(2)) |4'=h-, 3'=h-> -> extra 1/sqrt(2) on <h- h-|!
    #      |h+ h-> = |4'=h+, 3'=h->             -> NO 1/sqrt(2) (distinguishable)!
    T_gg_hhpp = np.zeros(len(c_nodes), complex)
    T_gg_hhmm = np.zeros(len(c_nodes), complex)
    T_gg_hhpm = np.zeros(len(c_nodes), complex)
    # 5. hh -> hh:
    T_pp_pp = np.zeros(len(c_nodes), complex)
    T_pp_mm = np.zeros(len(c_nodes), complex)
    T_pp_pm = np.zeros(len(c_nodes), complex)
    T_mm_pm = np.zeros(len(c_nodes), complex)
    T_pm_pm = np.zeros(len(c_nodes), complex)

    for idx, c in enumerate(c_nodes):
        tv = m * (c - 1) / 2.0
        ps, ein = jw_kinematics(m, c)
        gvals = [res_klt(C, m, tv) for C in C_gggg]
        # 1/2 identical-particle factor for gg -> gg:
        T_gg_adj[idx] = 0.5 * sum(e * v for e, v in zip(adj_eigs, gvals))
        T_gg_sng[idx] = 0.5 * sum(e * v for e, v in zip(sng_eigs, gvals))

        # gg -> g(4') h(3'): factor (1/sqrt(2)) * sqrt(2*N) = sqrt(N)
        T_gg_ghp[idx] = np.sqrt(N) * res_klt(mul_poly(cur_124, wick_vectors_exact([3], ps, {3: ein[(3, +1)]})), m, tv)
        T_gg_ghm[idx] = np.sqrt(N) * res_klt(mul_poly(cur_124, wick_vectors_exact([3], ps, {3: ein[(3, -1)]})), m, tv)

        # g(1) h(2) -> g(4') h(3'): factor 1
        T_ghp_ghp[idx] = res_klt(mul_poly(cur_14, wick_vectors_exact([2, 3], ps, {2: ein[(2, +1)], 3: ein[(3, +1)]})), m, tv)
        T_ghp_ghm[idx] = res_klt(mul_poly(cur_14, wick_vectors_exact([2, 3], ps, {2: ein[(2, +1)], 3: ein[(3, -1)]})), m, tv)
        T_ghm_ghp[idx] = res_klt(mul_poly(cur_14, wick_vectors_exact([2, 3], ps, {2: ein[(2, -1)], 3: ein[(3, +1)]})), m, tv)
        T_ghm_ghm[idx] = res_klt(mul_poly(cur_14, wick_vectors_exact([2, 3], ps, {2: ein[(2, -1)], 3: ein[(3, -1)]})), m, tv)

        # gg(sng) -> h(4') h(3'):
        #   gg(sng) gives sqrt(DIM/2); h+h+ gives 1/sqrt(2) -> combined sqrt(DIM)/2!
        #   gg(sng) -> h+h- gives sqrt(DIM/2) * 1!
        T_gg_hhpp[idx] = (np.sqrt(DIM)/2.0) * res_klt(mul_poly(cur_12, wick_vectors_exact([3, 4], ps, {3: ein[(3, +1)], 4: ein[(4, +1)]})), m, tv)
        T_gg_hhmm[idx] = (np.sqrt(DIM)/2.0) * res_klt(mul_poly(cur_12, wick_vectors_exact([3, 4], ps, {3: ein[(3, -1)], 4: ein[(4, -1)]})), m, tv)
        T_gg_hhpm[idx] = np.sqrt(DIM/2.0)   * res_klt(mul_poly(cur_12, wick_vectors_exact([3, 4], ps, {3: ein[(3, -1)], 4: ein[(4, +1)]})), m, tv)

        # hh -> hh:
        #   (h+h+ -> h+h+): (1/sqrt(2))*(1/sqrt(2)) = 1/2
        #   (h+h+ -> h-h-): 1/2
        #   (h+h+ -> h+h-): 1/sqrt(2)
        #   (h+h- -> h+h-): 1
        T_pp_pp[idx] = 0.5 * res_klt(wick_vectors_exact([1,2,3,4], ps, {1:ein[(1,+1)], 2:ein[(2,+1)], 3:ein[(3,+1)], 4:ein[(4,+1)]}), m, tv)
        T_pp_mm[idx] = 0.5 * res_klt(wick_vectors_exact([1,2,3,4], ps, {1:ein[(1,+1)], 2:ein[(2,+1)], 3:ein[(3,-1)], 4:ein[(4,-1)]}), m, tv)
        T_pp_pm[idx] = (1/np.sqrt(2)) * res_klt(wick_vectors_exact([1,2,3,4], ps, {1:ein[(1,+1)], 2:ein[(2,+1)], 3:ein[(3,-1)], 4:ein[(4,+1)]}), m, tv)
        T_mm_pm[idx] = (1/np.sqrt(2)) * res_klt(wick_vectors_exact([1,2,3,4], ps, {1:ein[(1,-1)], 2:ein[(2,-1)], 3:ein[(3,-1)], 4:ein[(4,+1)]}), m, tv)
        T_pm_pm[idx] = 1.0 * res_klt(wick_vectors_exact([1,2,3,4], ps, {1:ein[(1,+1)], 2:ein[(2,-1)], 3:ein[(3,-1)], 4:ein[(4,+1)]}), m, tv)

    def proj(T, J, lam_i, lam_f):
        if J < max(abs(lam_i), abs(lam_f)): return np.complex128(0.0j)
        d = np.array([wigner_d_exact(J, lam_i, lam_f, c) for c in c_nodes])
        return np.complex128((2*J + 1) / 2.0 * np.sum(w_nodes * T * d))

    # Now assemble the FULL 3x3 adjoint matrix (|gg>, |gh+>, |gh->) and 4x4 singlet matrix (|gg>, |h+h+>, |h-h->, |h+h->)
    # and rotate to parity basis (|gh+> +/- |gh->)/sqrt(2) and (|h+h+> +/- |h-h->)/sqrt(2)!
    for J in range(0, 2*m + 2):
        # Adjoint (odd J)
        if J % 2 == 1:
            # lam(gg) = 0, lam(g h+) = 0 - 1 = -1, lam(g h-) = 0 - (-1) = +1
            M_raw = np.array([
                [proj(T_gg_adj, J, 0, 0),   proj(T_gg_ghp, J, 0, -1),   proj(T_gg_ghm, J, 0, +1)],
                [proj(T_gg_ghp, J, 0, -1).conj(), proj(T_ghp_ghp, J, -1, -1), proj(T_ghp_ghm, J, -1, +1)],
                [proj(T_gg_ghm, J, 0, +1).conj(), proj(T_ghm_ghp, J, +1, -1), proj(T_ghm_ghm, J, +1, +1)],
            ])
            # Parity transform U on (|gg>, |gh+>, |gh->) -> (|gg>, |gh>_+, |gh>_-)
            U = np.array([[1, 0, 0], [0, 1/np.sqrt(2), 1/np.sqrt(2)], [0, 1/np.sqrt(2), -1/np.sqrt(2)]])
            M_par = U @ M_raw @ U.T
            assert np.max(np.abs(M_par.imag)) < 1e-11, f"Imaginary part in adj M: {M_par}"
            M_par = M_par.real
            eigs = np.linalg.eigvalsh(M_par)
            print(f"  ADJ J={J}: diag={np.round(np.diag(M_par), 6)}, offdiag(0,1)={M_par[0,1]:.6f}, (0,2)={M_par[0,2]:.6f}, (1,2)={M_par[1,2]:.6f} | eigs={np.round(eigs, 6)}")

        # Singlet (even J)
        if J % 2 == 0:
            # lam(gg) = 0, lam(h+h+) = 0, lam(h-h-) = 0, lam(h+h-) = +1 - (-1) = +2
            M_raw = np.array([
                [proj(T_gg_sng, J, 0, 0),  proj(T_gg_hhpp, J, 0, 0),  proj(T_gg_hhmm, J, 0, 0),  proj(T_gg_hhpm, J, 0, 2)],
                [proj(T_gg_hhpp, J, 0, 0).conj(), proj(T_pp_pp, J, 0, 0), proj(T_pp_mm, J, 0, 0), proj(T_pp_pm, J, 0, 2)],
                [proj(T_gg_hhmm, J, 0, 0).conj(), proj(T_pp_mm, J, 0, 0).conj(), proj(T_pp_pp, J, 0, 0), proj(T_mm_pm, J, 0, 2)],
                [proj(T_gg_hhpm, J, 0, 2).conj(), proj(T_pp_pm, J, 0, 2).conj(), proj(T_mm_pm, J, 0, 2).conj(), proj(T_pm_pm, J, 2, 2)],
            ])
            U = np.array([
                [1, 0, 0, 0],
                [0, 1/np.sqrt(2), 1/np.sqrt(2), 0],
                [0, 0, 0, 1],
                [0, 1/np.sqrt(2), -1/np.sqrt(2), 0],
            ])
            M_par = U @ M_raw @ U.T
            assert np.max(np.abs(M_par.imag)) < 1e-11, f"Imaginary part in sng M: {M_par}"
            M_par = M_par.real
            # Check decoupling of the 4th state (|h+h+> - |h-h->)/sqrt(2)
            dec = np.max(np.abs(M_par[:3, 3]))
            M3 = M_par[:3, :3] if J >= 2 else M_par[:2, :2]
            eigs = np.linalg.eigvalsh(M3)
            print(f"  SNG J={J}: dec={dec:.1e}, odd={M_par[3,3]:.6f}, M3=\n{np.round(M3, 6)}\n    eigs(M3)={np.round(eigs, 6)}")

# Now print gravsdp.py's heterotic blocks at m = 1, 2, 3 for direct comparison!
print("\n================ gravsdp.py HETEROTIC BLOCKS (m=1,2) ================")
B1 = gravsdp.basis(1)
xh = gravsdp.heterotic(B1)
for m in (1, 2):
    print(f"--- gravsdp m = {m} ---")
    for idx, M in enumerate(gravsdp.blocks(B1, [m], "all")):
        mat = M @ xh
        if mat.shape[0] >= 2:
            print(f"  block {idx} ({mat.shape}):\n{np.round(mat, 6)}  eigs={np.round(np.linalg.eigvalsh(mat), 6)}")
