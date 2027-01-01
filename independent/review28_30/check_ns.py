"""Independent derivation & verification of Theorem 30 (6-point NS amplitude, pairing, and level-2 spin-0 norm).

Written completely from scratch using SymPy symbolic algebra (exact in m^2 and D!).
"""
import random
from itertools import product
import sympy as sp


def c_matrix_from_Z(Z):
    """Compute c_{ij} for 1 <= i < j <= 6 in terms of the 9 planar Z variables.
    Even chords (j-i even): Z = X + m^2 - 1/2.
    Odd chords (j-i = 3): Z = X + m^2.
    """
    c = {}
    # Adjacent (i, i+1): c_{i,i+1} = -Z_{i,i+2} (cyclic mod 6)
    def getZ(a, b):
        a, b = sorted((a, b))
        return Z[(a, b)]

    c[(1, 2)] = -getZ(1, 3)
    c[(2, 3)] = -getZ(2, 4)
    c[(3, 4)] = -getZ(3, 5)
    c[(4, 5)] = -getZ(4, 6)
    c[(5, 6)] = -getZ(1, 5)
    c[(1, 6)] = -getZ(2, 6)

    # Distance 2: c_{i,i+2} = Z_{i,i+2} + Z_{i+1,i+3} - Z_{i,i+3} + 1
    c[(1, 3)] = getZ(1, 3) + getZ(2, 4) - getZ(1, 4) + 1
    c[(2, 4)] = getZ(2, 4) + getZ(3, 5) - getZ(2, 5) + 1
    c[(3, 5)] = getZ(3, 5) + getZ(4, 6) - getZ(3, 6) + 1
    c[(4, 6)] = getZ(4, 6) + getZ(1, 5) - getZ(1, 4) + 1
    c[(1, 5)] = getZ(1, 5) + getZ(2, 6) - getZ(2, 5) + 1
    c[(2, 6)] = getZ(2, 6) + getZ(1, 3) - getZ(3, 6) + 1

    # Distance 3 (opposite): c_{i,i+3} = Z_{i,i+3} + Z_{i+1,i+4} - Z_{i,i+4} - Z_{i+1,i+3} - 1
    c[(1, 4)] = getZ(1, 4) + getZ(2, 5) - getZ(1, 5) - getZ(2, 4) - 1
    c[(2, 5)] = getZ(2, 5) + getZ(3, 6) - getZ(2, 6) - getZ(3, 5) - 1
    c[(3, 6)] = getZ(3, 6) + getZ(1, 4) - getZ(1, 3) - getZ(4, 6) - 1

    return c


def series_mul(A, B, max_deg):
    out = {}
    for ea, va in A.items():
        if va == 0:
            continue
        for eb, vb in B.items():
            if vb == 0:
                continue
            eg = (ea[0] + eb[0], ea[1] + eb[1], ea[2] + eb[2])
            if eg[0] <= max_deg[0] and eg[1] <= max_deg[1] and eg[2] <= max_deg[2]:
                out[eg] = out.get(eg, 0) + va * vb
    return out


def series_pow_1_minus(f, alpha, max_deg):
    """Expand (1 - f)^alpha up to max_deg = (dx, dy, dw), where f has zero constant term."""
    res = {(0, 0, 0): sp.Integer(1)}
    term = {(0, 0, 0): sp.Integer(1)}
    coeff = sp.Integer(1)
    max_k = sum(max_deg)
    for k in range(1, max_k + 1):
        term = series_mul(term, f, max_deg)
        if not term:
            break
        coeff = coeff * (k - 1 - alpha) / k
        for e, v in term.items():
            res[e] = res.get(e, 0) + coeff * v
    return res


def ns_residue_13_14_15(Z, a, h, b):
    """Compute Res_{Z13=-a, Z14=-h, Z15=-b} I_6 directly from the worldsheet integral.
    Coordinates: z1=0, z2=x*y*w, z3=y*w, z4=w, z5=1, z6=oo.
    Pole at x=0 (Z13=-a, power x^{Z13} -> coeff of x^{a-1}),
            y=0 (Z14=-h, power y^{Z14-1} -> coeff of y^h),
            w=0 (Z15=-b, power w^{Z15} -> coeff of w^{b-1}).
    """
    c = c_matrix_from_Z(Z)
    top = (a - 1, h, b - 1)
    x = {(1, 0, 0): sp.Integer(1)}
    y = {(0, 1, 0): sp.Integer(1)}
    w = {(0, 0, 1): sp.Integer(1)}
    xy = {(1, 1, 0): sp.Integer(1)}
    yw = {(0, 1, 1): sp.Integer(1)}
    xyw = {(1, 1, 1): sp.Integer(1)}

    # Non-singular factors in KN:
    # (1-x)^{-c23} (1-y)^{-c34} (1-w)^{-c45} (1-xy)^{-c24} (1-yw)^{-c35} (1-xyw)^{-c25}
    kn = {(0, 0, 0): sp.Integer(1)}
    for f, exp in ((x, -c[(2, 3)]), (y, -c[(3, 4)]), (w, -c[(4, 5)]),
                   (xy, -c[(2, 4)]), (yw, -c[(3, 5)]), (xyw, -c[(2, 5)])):
        kn = series_mul(kn, series_pow_1_minus(f, exp, top), top)

    # Pfaffian times Jacobian y*w^2 divided by y*w (the singular part already extracted):
    # Wait: KN has x^{Z13} y^{Z14-1} w^{Z15-1}, Jacobian has y w^2, product = x^{Z13} y^{Z14} w^{Z15+1}.
    # Term 1: c23*c45 / ((y w (1-x)) * (1-w)) -> factor x^{Z13} y^{Z14-1} w^{Z15} / ((1-x)(1-w))
    # Term 2: -c24*c35 / ((w(1-xy)) * (1-yw)) -> factor x^{Z13} y^{Z14} w^{Z15} / ((1-xy)(1-yw))
    # Term 3: +c25*c34 / ((1-xyw) * (w(1-y))) -> factor x^{Z13} y^{Z14} w^{Z15} / ((1-xyw)(1-y))
    # Relative to x^{Z13} y^{Z14-1} w^{Z15}:
    # Term 1 has factor 1/((1-x)(1-w))
    # Term 2 has factor y/((1-xy)(1-yw))
    # Term 3 has factor y/((1-xyw)(1-y))
    t1 = series_mul(series_pow_1_minus(x, -1, top), series_pow_1_minus(w, -1, top), top)
    t2 = series_mul(y, series_mul(series_pow_1_minus(xy, -1, top), series_pow_1_minus(yw, -1, top), top), top)
    t3 = series_mul(y, series_mul(series_pow_1_minus(xyw, -1, top), series_pow_1_minus(y, -1, top), top), top)

    r1 = series_mul(kn, t1, top).get(top, sp.Integer(0))
    r2 = series_mul(kn, t2, top).get(top, sp.Integer(0))
    r3 = series_mul(kn, t3, top).get(top, sp.Integer(0))

    return sp.simplify(c[(2, 3)] * c[(4, 5)] * r1 - c[(2, 4)] * c[(3, 5)] * r2 + c[(2, 5)] * c[(3, 4)] * r3)


def ns_residue_24_14_15(Z, d, h, b):
    """Compute Res_{Z24=-d, Z14=-h, Z15=-b} I_6 directly via a SEPARATE coordinate chart!
    To expose Z24 (legs 2,3 colliding) and Z14 (legs 1,2,3 colliding) and Z15 (legs 5,6 colliding):
    Set z1=0, z2=(1-u)*y*w, z3=y*w, z4=w, z5=1, z6=oo (so z3-z2 = u*y*w, u in (0,1)!).
    """
    c = c_matrix_from_Z(Z)
    # Check powers of u, y, w:
    # z2 - z1 = y*w*(1-u)
    # z3 - z1 = y*w
    # z4 - z1 = w
    # z3 - z2 = u*y*w
    # z4 - z2 = w*(1 - y + u*y)
    # z4 - z3 = w*(1 - y)
    # z5 - z2 = 1 - y*w + u*y*w
    # z5 - z3 = 1 - y*w
    # z5 - z4 = 1 - w
    # Jacobian dz2 dz3 dz4 = y*w^2 du dy dw (sign +1 since z2 decreases as u increases, oriented integral reverses)
    # Power of u in KN: -c23 = Z24.
    # Power of y in KN: -c12 - c13 - c23 = Z14 - 1.
    # Power of w in KN: Z15 - 1.
    # Multiply by Jacobian y*w^2 -> u^{Z24} y^{Z14} w^{Z15+1}.
    # Pfaffian terms:
    # Term 1: c23*c45 / ((u*y*w) * (1-w)) -> u^{Z24-1} y^{Z14-1} w^{Z15} / (1-w)  <-- pole at Z24=-d is coeff of u^d!
    # Term 2: -c24*c35 / ((w*(1-y+uy)) * (1-yw)) -> u^{Z24} y^{Z14} w^{Z15} / ... <-- coeff of u^{d-1} -> multiply by u*y!
    # Term 3: +c25*c34 / ((1-yw+uyw) * (w*(1-y))) -> u^{Z24} y^{Z14} w^{Z15} / ... <-- multiply by u*y!
    # So relative to u^{Z24-1} y^{Z14-1} w^{Z15}: top = (d, h, b - 1)!
    top = (d, h, b - 1)
    u = {(1, 0, 0): sp.Integer(1)}
    y = {(0, 1, 0): sp.Integer(1)}
    w = {(0, 0, 1): sp.Integer(1)}
    uy = {(1, 1, 0): sp.Integer(1)}
    yw = {(0, 1, 1): sp.Integer(1)}
    uyw = {(1, 1, 1): sp.Integer(1)}
    # f24 = y - u*y (so 1 - f24 = 1 - y + u*y)
    f24 = {(0, 1, 0): sp.Integer(1), (1, 1, 0): sp.Integer(-1)}
    # f25 = y*w - u*y*w (so 1 - f25 = 1 - y*w + u*y*w)
    f25 = {(0, 1, 1): sp.Integer(1), (1, 1, 1): sp.Integer(-1)}

    kn = {(0, 0, 0): sp.Integer(1)}
    for f, exp in ((u, -c[(1, 2)]), (y, -c[(3, 4)]), (w, -c[(4, 5)]),
                   (f24, -c[(2, 4)]), (yw, -c[(3, 5)]), (f25, -c[(2, 5)])):
        kn = series_mul(kn, series_pow_1_minus(f, exp, top), top)

    t1 = series_pow_1_minus(w, -1, top)
    t2 = series_mul(uy, series_mul(series_pow_1_minus(f24, -1, top), series_pow_1_minus(yw, -1, top), top), top)
    t3 = series_mul(uy, series_mul(series_pow_1_minus(f25, -1, top), series_pow_1_minus(y, -1, top), top), top)

    r1 = series_mul(kn, t1, top).get(top, sp.Integer(0))
    r2 = series_mul(kn, t2, top).get(top, sp.Integer(0))
    r3 = series_mul(kn, t3, top).get(top, sp.Integer(0))

    return sp.simplify(c[(2, 3)] * c[(4, 5)] * r1 - c[(2, 4)] * c[(3, 5)] * r2 + c[(2, 5)] * c[(3, 4)] * r3)


def check_pairing():
    print("=== Checking 6-point NS pairing ===")
    rng = random.Random(123)
    chords = [(1, 3), (1, 4), (1, 5), (2, 4), (2, 5), (2, 6), (3, 5), (3, 6), (4, 6)]
    mismatches = []
    # Test all (a, d, h, b) for a, d in 1..3, h in 0..2, b in 1..2
    for h in range(3):
        for a in range(1, 4):
            for d in range(1, 4):
                for b in (1, 2):
                    Z = {k: sp.Rational(rng.randint(-40, 40), 11) for k in chords}
                    Z[(1, 3)] = sp.Integer(-a)
                    Z[(2, 4)] = sp.Integer(-d)
                    Z[(1, 4)] = sp.Integer(-h)
                    Z[(1, 5)] = sp.Integer(-b)
                    r_left = ns_residue_13_14_15(Z, a, h, b)
                    r_right = ns_residue_24_14_15(Z, d, h, b)
                    c13 = h + 1 - a - d  # Z13 + Z24 - Z14 + 1 = -a - d + h + 1
                    eq = (r_left == r_right)
                    if eq != (c13 <= 0):
                        mismatches.append((a, d, h, b, c13, r_left, r_right))
    print(f"Tested 3*3*3*2 = 54 cases; mismatches with (c_13 <= 0): {len(mismatches)}")
    if mismatches:
        print("MISMATCHES:", mismatches[:3])


def check_level2_spin0_norm_symbolic():
    """COMPLETELY SYMBOLIC in BOTH m^2 (m) and dimension D!
    Derive the exact Gram matrix of |A> = |(12)3> and |B> = |3(21)> at level h=2 (and control h=0, h=1).
    """
    print("\n=== Symbolic derivation of spin-0 Gram matrix at h = 0, 1, 2 (exact in m^2 and D) ===")
    m, D = sp.symbols("m D")
    # Kinematical invariants in rest frame of K = p1+p2+p3 = (M, 0):
    # Metric: (-, +, +, ..., +), p_i^2 = -m, K^2 = -M^2 = -(m + h), P^2 = (p1+p2)^2 = -(m + 1/2).
    # Let p3 = (E3, \vec{a}), P = p1+p2 = (E_P, -\vec{a}), r = p1-p2 = (r0, \vec{b}).
    # Constraints:
    # 1) E_P + E3 = M
    # 2) -E3^2 + a^2 = -m  =>  a^2 = E3^2 - m
    # 3) -E_P^2 + a^2 = -(m + 1/2) => E_P^2 - E3^2 = 1/2 => (E_P - E3) M = 1/2
    #    => E_P = (M^2 + 1/2)/(2M), E3 = (M^2 - 1/2)/(2M)
    # 4) p1^2 = p2^2 = -m => P.r = 0 => -E_P r0 - \vec{a}.\vec{b} = 0 => r0 = -u / E_P  where u = \vec{a}.\vec{b}
    # 5) r^2 = (p1-p2)^2 = 2p1^2 + 2p2^2 - (p1+p2)^2 = -4m + (m + 1/2) = 1/2 - 3m
    #    => -r0^2 + b^2 = 1/2 - 3m => b^2 = 1/2 - 3m + u^2 / E_P^2.

    # On the right side (prime), mirror state has K' = (M, 0), p3' = (E3, \vec{a}'), P' = (E_P, -\vec{a}'), r' = (r0', \vec{b}')
    # with u' = \vec{a}'.\vec{b}', and SO(D-1) rotation invariants between left and right:
    # Let \hat{a} = \vec{a}/|a|, \hat{a}' = \vec{a}'/|a|, and decompose:
    # \vec{b} = (u / a^2) \vec{a} + \vec{b}_\perp,  \vec{b}' = (u' / a^2) \vec{a}' + \vec{b}'_\perp
    # where \vec{b}_\perp \perp \vec{a}, \vec{b}'_\perp \perp \vec{a}', and:
    # b_\perp^2 = b^2 - u^2 / a^2.
    # For the SPIN-0 projection, we average over R in SO(D-1) acting on (\vec{a}', \vec{b}')!
    # Wait: even simpler! Under SO(D-1) averaging of a polynomial in (\vec{a}, \vec{b}) and (\vec{a}', \vec{b}'):
    # Write c1 = \vec{a}.\vec{a}', c2 = \vec{a}.\vec{b}', c3 = \vec{b}.\vec{a}', c4 = \vec{b}.\vec{b}'.
    # Let's check exact SO(D-1) averages of ALL monomials in (c1, c2, c3, c4) up to degree 2 (since at h=2, residue has degree <= 2 in cross dot products? Let's check up to degree 4!).
    # Better yet: decompose \vec{b} = (u/a^2)\vec{a} + \vec{b}_\perp and \vec{b}' = (u'/a^2)\vec{a}' + \vec{b}'_\perp!
    # Then for a random orthogonal matrix R in SO(d) (d = D - 1):
    # Let \hat{e}_1 = \hat{a}, \hat{e}_2 = \hat{b}_\perp / |b_\perp| (orthonormal in R^d).
    # Let R \hat{a}' = v1, R \hat{b}'_\perp = v2 (random orthonormal pair in R^d!).
    # Then:
    # c1 = a^2 * v1_1
    # c2 = (u'/a^2) * c1 + |a||b'_\perp| * v2_1
    # c3 = (u/a^2) * c1 + |a||b_\perp| * v1_2
    # c4 = (u u'/a^4) * c1 + (u/a^2)|a||b'_\perp| * v2_1 + (u'/a^2)|a||b_\perp| * v1_2 + |b_\perp||b'_\perp| * v2_2!
    # Look how EASY SO(d) averages of polynomials in (v1_1, v1_2, v2_1, v2_2) are!
    # By sign flips on each coordinate axis and permutation of axes, any odd power of any index vanishes!
    # Non-zero moments up to total degree 4 for orthonormal (v1, v2) in R^d:
    # Degree 0: E[1] = 1
    # Degree 2:
    #   E[v1_1^2] = E[v1_2^2] = E[v2_1^2] = E[v2_2^2] = 1/d
    #   E[v1_1 v2_2] = 0? WAIT: v1 and v2 are orthonormal, NOT signed — wait: flip sign of v2 (v2 -> -v2) is in O(d) (and for d>=3 in SO(d) via flipping v2 and v3)!
    #   Wait: in SO(d), can you flip v2 -> -v2 while fixing v1? YES for d >= 3 (D >= 4), and for d = 2 (D = 3) NO, wait: for d=2 (D=3), v2 = \pm (-v1_2, v1_1), so v1_1 v2_2 - v1_2 v2_1 = +1 (pseudoscalar / epsilon tensor)!
    #   In O(d) (parity-invariant / no epsilon tensor), flipping v2 -> -v2 fixes v1, so E[v1_1 v2_2] = 0!
    #   HOLD ON! What about D = 3 (d = 2)? In D = 3, SO(2) has a pseudoscalar v1_1 v2_2 - v1_2 v2_1, wait: our residue is built ONLY from dot products (no epsilon tensor), so it's parity-even anyway, and the parity-even spin-0 projector IS the O(d) average!
    #   Let's check ALL degree-4 O(d) moments of orthonormal (v1, v2) in R^d (valid for all d >= 2!):
    #   1) E[v1_1^4] = 3 / (d*(d+2))
    #   2) E[v1_1^2 v1_2^2] = 1 / (d*(d+2))
    #   3) E[v1_1^2 v2_1^2] = 1 / (d*(d+2))  (by symmetry between rows and columns of orthogonal matrix!)
    #   4) E[v1_1^2 v2_2^2]:
    #      Use sum_{j=1}^d v2_j^2 = 1 => E[v1_1^2 v2_1^2] + (d-1) E[v1_1^2 v2_2^2] = E[v1_1^2] = 1/d
    #      => (d-1) E[v1_1^2 v2_2^2] = 1/d - 1/(d(d+2)) = (d+1)/(d(d+2))
    #      => E[v1_1^2 v2_2^2] = (d+1) / (d*(d-1)*(d+2))!
    #   5) E[v1_1 v1_2 v2_1 v2_2]:
    #      Use (v1 . v2)^2 = 0 => sum_i v1_i^2 v2_i^2 + sum_{i!=j} v1_i v2_i v1_j v2_j = 0
    #      => d * E[v1_1^2 v2_1^2] + d*(d-1) * E[v1_1 v1_2 v2_1 v2_2] = 0
    #      => E[v1_1 v1_2 v2_1 v2_2] = -1 / (d*(d-1)*(d+2))!
    #   Check d = 2 on (4) and (5):
    #   For d = 2, v1 = (cos t, sin t), v2 = (-sin t, cos t):
    #   E[v1_1^2 v2_2^2] = E[cos^4 t] = 3/8. Formula: (2+1)/(2*1*4) = 3/8! EXACT!
    #   E[v1_1 v1_2 v2_1 v2_2] = E[-cos^2 t sin^2 t] = -1/8. Formula: -1/(2*1*4) = -1/8! EXACT!

    d = D - 1
    u, up = sp.symbols("u up")
    v11, v12, v21, v22 = sp.symbols("v11 v12 v21 v22")
    a_abs, bp_abs, bpp_abs = sp.symbols("a_abs bp_abs bpp_abs")

    def O_d_average(expr, a2_val, bp2_val, bpp2_val):
        """Average a polynomial in (v11, v12, v21, v22) over O(d), then substitute a_abs^2=a2, bp_abs^2=bp2, bpp_abs^2=bpp2."""
        poly = sp.Poly(sp.expand(expr), v11, v12, v21, v22)
        total = sp.Integer(0)
        for (e11, e12, e21, e22), coeff in poly.terms():
            deg = e11 + e12 + e21 + e22
            # Row and column parity in O(d):
            # Row 1: e11+e12 must be even; Row 2: e21+e22 even
            # Col 1: e11+e21 must be even; Col 2: e12+e22 even
            if (e11 + e12) % 2 or (e21 + e22) % 2 or (e11 + e21) % 2 or (e12 + e22) % 2:
                continue
            if deg == 0:
                w = sp.Integer(1)
            elif deg == 2:
                if e11 == 2 or e12 == 2 or e21 == 2 or e22 == 2:
                    w = sp.Integer(1) / d
                else:
                    w = sp.Integer(0)
            elif deg == 4:
                if max(e11, e12, e21, e22) == 4:
                    w = sp.Integer(3) / (d * (d + 2))
                elif (e11, e12, e21, e22) in ((2, 2, 0, 0), (0, 0, 2, 2), (2, 0, 2, 0), (0, 2, 0, 2)):
                    w = sp.Integer(1) / (d * (d + 2))
                elif (e11, e12, e21, e22) in ((2, 0, 0, 2), (0, 2, 2, 0)):
                    w = (d + 1) / (d * (d - 1) * (d + 2))
                elif (e11, e12, e21, e22) == (1, 1, 1, 1):
                    w = -sp.Integer(1) / (d * (d - 1) * (d + 2))
                else:
                    raise ValueError(f"Unexpected deg-4 monomial {(e11,e12,e21,e22)}")
            else:
                raise ValueError(f"Unexpected degree {deg} for {(e11,e12,e21,e22)}")
            total += coeff * w
        # Now substitute a_abs^2 -> a2_val, bp_abs^2 -> bp2_val, bpp_abs^2 -> bpp2_val
        total = sp.expand(total)
        # Check only even powers of a_abs, bp_abs, bpp_abs remain!
        p_abs = sp.Poly(total, a_abs, bp_abs, bpp_abs)
        out = sp.Integer(0)
        for (ea, eb, ebp), coeff in p_abs.terms():
            assert ea % 2 == 0 and eb % 2 == 0 and ebp % 2 == 0, f"Odd power {(ea,eb,ebp)}"
            out += coeff * (a2_val**(ea // 2)) * (bp2_val**(eb // 2)) * (bpp2_val**(ebp // 2))
        return sp.cancel(out)

    for h in (0, 1, 2):
        M2 = m + h
        # E_P = (M2 + 1/2)/(2M), E3 = (M2 - 1/2)/(2M)
        # To avoid sqrt(M2), store everything in terms of E_P*M, E3*M, etc.:
        # E_P^2 = (M2 + 1/2)^2 / (4 M2), E3^2 = (M2 - 1/2)^2 / (4 M2), E_P*E3 = (M2^2 - 1/4)/(4 M2)
        EP2 = (M2 + sp.Rational(1, 2))**2 / (4 * M2)
        E32 = (M2 - sp.Rational(1, 2))**2 / (4 * M2)
        EPE3 = (M2**2 - sp.Rational(1, 4)) / (4 * M2)
        a2_val = sp.cancel(E32 - m)
        b2_val = sp.Rational(1, 2) - 3 * m + u**2 / EP2
        bp2_val = sp.cancel(b2_val - u**2 / a2_val)
        bpp2_val = sp.cancel(sp.Rational(1, 2) - 3 * m + up**2 / EP2 - up**2 / a2_val)

        # Dot products of (P, r, p3) on left (side 0) and (P', r', p3') on right (side 1)
        # Spatial dot products:
        c1 = a_abs**2 * v11
        c2 = (up / a_abs**2) * c1 + a_abs * bpp_abs * v21
        c3 = (u / a_abs**2) * c1 + a_abs * bp_abs * v12
        c4 = ((u * up) / a_abs**4) * c1 + (u / a_abs**2) * a_abs * bpp_abs * v21 + (up / a_abs**2) * a_abs * bp_abs * v12 + bp_abs * bpp_abs * v22

        # Minkowski dot products (mostly plus: -t1*t2 + \vec{x1}.\vec{x2})
        # Left: P = (E_P, -\vec{a}), r = (-u/E_P, \vec{b}), p3 = (E3, \vec{a})
        # Note: p1 = (P+r)/2, p2 = (P-r)/2, p3 = p3
        # Same-side dots:
        def dot_same(x, y, s):
            if (x, y) in (("P", "P"),):
                return -(m + sp.Rational(1, 2))
            if (x, y) in (("p", "p"),):
                return -m
            if (x, y) in (("r", "r"),):
                return sp.Rational(1, 2) - 3 * m
            if {x, y} == {"P", "r"}:
                return sp.Integer(0)
            if {x, y} == {"P", "p"}:
                return -EPE3 - a2_val
            if {x, y} == {"r", "p"}:
                # -(-s/E_P)*E3 + s = s * (1 + E3/E_P) = s * (M2)/(M2 + 1/2) * 2? Wait:
                # E3/E_P = (M2 - 1/2)/(M2 + 1/2), so 1 + E3/E_P = 2*M2 / (M2 + 1/2)
                return s * (1 + (M2 - sp.Rational(1, 2)) / (M2 + sp.Rational(1, 2)))
            raise ValueError((x, y))

        def dot_cross(x, y):
            # Left is x (uses u), Right is y (uses up)
            # Temporal part: -t_x * t_y
            # t_P = E_P, t_p = E3, t_r = -u/E_P (left), -up/E_P (right)
            # Spatial part: P -> -\vec{a}, p -> +\vec{a}, r -> +\vec{b}
            t_prod = {
                ("P", "P"): EP2,
                ("p", "p"): E32,
                ("P", "p"): EPE3,
                ("p", "P"): EPE3,
                ("P", "r"): -up,
                ("r", "P"): -u,
                ("p", "r"): -up * (M2 - sp.Rational(1, 2)) / (M2 + sp.Rational(1, 2)),
                ("r", "p"): -u * (M2 - sp.Rational(1, 2)) / (M2 + sp.Rational(1, 2)),
                ("r", "r"): u * up / EP2,
            }[(x, y)]
            sp_prod = {
                ("P", "P"): c1,
                ("p", "p"): c1,
                ("P", "p"): -c1,
                ("p", "P"): -c1,
                ("P", "r"): -c2,
                ("r", "P"): -c3,
                ("p", "r"): c2,
                ("r", "p"): c3,
                ("r", "r"): c4,
            }[(x, y)]
            return -t_prod + sp_prod

        # Express each external leg momentum in terms of (P, r, p) on side 0 or 1 with overall sign (+1 left, -1 right)
        leg_def = {
            1: [("P", sp.Rational(1, 2)), ("r", sp.Rational(1, 2))],
            2: [("P", sp.Rational(1, 2)), ("r", sp.Rational(-1, 2))],
            3: [("p", sp.Integer(1))],
        }

        def build_Z(right_order):
            # Legs 1,2,3 are (1,2,3) on side 0 with sign +1
            # Legs 4,5,6 are right_order on side 1 with sign -1
            moms = [(leg_def[k], 0, 1) for k in (1, 2, 3)] + [(leg_def[k], 1, -1) for k in right_order]
            Z = {}
            chords = [(1, 3), (1, 4), (1, 5), (2, 4), (2, 5), (2, 6), (3, 5), (3, 6), (4, 6)]
            for i, j in chords:
                sub = moms[i - 1:j - 1]
                X = sp.Integer(0)
                for terms_a, side_a, sgn_a in sub:
                    for terms_b, side_b, sgn_b in sub:
                        for ka, ca in terms_a:
                            for kb, cb in terms_b:
                                if side_a == side_b:
                                    dval = dot_same(ka, kb, u if side_a == 0 else up)
                                elif side_a == 0 and side_b == 1:
                                    dval = dot_cross(ka, kb)
                                else:
                                    dval = dot_cross(kb, ka)
                                X += sgn_a * sgn_b * ca * cb * dval
                Z[(i, j)] = sp.expand(X + m - (sp.Rational(1, 2) if (j - i) % 2 == 0 else 0))
            return Z

        # <A|A'>: right legs 4,5,6 = (-p3', -p2', -p1'), poles Z13=-1, Z14=-h, Z15=-1
        Z_AA = build_Z((3, 2, 1))
        assert sp.simplify(Z_AA[(1, 3)] + 1) == 0
        assert sp.simplify(Z_AA[(1, 4)] + h) == 0
        assert sp.simplify(Z_AA[(1, 5)] + 1) == 0
        res_AA = ns_residue_13_14_15(Z_AA, 1, h, 1)
        avg_AA = O_d_average(res_AA, a2_val, bp2_val, bpp2_val)

        # <A|B'>: right legs 4,5,6 = (-p1', -p2', -p3'), poles Z13=-1, Z14=-h, Z46=-1!
        # Wait: how to compute Res_{Z13=-1, Z14=-h, Z46=-1} I_6?
        # By reflection (1,2,3,4,5,6) -> (4,3,2,1,6,5) (i.e. i -> (4-i)%6 + 1):
        # 1->4, 2->3, 3->2, 4->1, 5->6, 6->5:
        # chord 13 -> 42 = 24
        # chord 14 -> 41 = 14
        # chord 46 -> 15!
        # CHECK! Under (14)(23)(56), Res_{Z13=-1, Z14=-h, Z46=-1} A_6(1,2,3,4,5,6)
        # = Res_{Z24=-1, Z14=-h, Z15=-1} A_6(4,3,2,1,6,5)!
        # Let's ALSO verify reflection invariance of I_6 directly on a random point!
        Z_AB = build_Z((1, 2, 3))
        assert sp.simplify(Z_AB[(1, 3)] + 1) == 0
        assert sp.simplify(Z_AB[(1, 4)] + h) == 0
        assert sp.simplify(Z_AB[(4, 6)] + 1) == 0
        mirror = lambda i: (4 - i) % 6 + 1
        Z_AB_mir = {tuple(sorted((mirror(i), mirror(j)))): val for (i, j), val in Z_AB.items()}
        assert sp.simplify(Z_AB_mir[(2, 4)] + 1) == 0
        assert sp.simplify(Z_AB_mir[(1, 4)] + h) == 0
        assert sp.simplify(Z_AB_mir[(1, 5)] + 1) == 0
        res_AB = ns_residue_24_14_15(Z_AB_mir, 1, h, 1)
        avg_AB = O_d_average(res_AB, a2_val, bp2_val, bpp2_val)

        pAA = sp.Poly(sp.expand(avg_AA), u, up)
        pAB = sp.Poly(sp.expand(avg_AB), u, up)
        print(f"\nLevel h = {h}:")
        print("  avg <A|A'> =", sp.factor(avg_AA) if h == 0 else f"degree in (u,up) = {pAA.total_degree()}")
        print("  avg <A|B'> =", sp.factor(avg_AB) if h == 0 else f"degree in (u,up) = {pAB.total_degree()}")

        # Extract 2x2 matrices in basis {1, u} x {1, up}
        G_AA = sp.Matrix([[sp.factor(pAA.coeff_monomial((i, j))) for j in (0, 1)] for i in (0, 1)])
        G_AB = sp.Matrix([[sp.factor(pAB.coeff_monomial((i, j))) for j in (0, 1)] for i in (0, 1)])
        if h == 0:
            print("  h=0 check <A|A'> - <A|B'> =", sp.simplify(G_AA - G_AB))
        if h == 1:
            print("  h=1 check <A|A'> + <A|B'> =", sp.simplify(G_AA + G_AB))
            print("  h=1 G_AA =", G_AA)
        if h == 2:
            print("  h=2 G_AA - G_AB (the antisymmetric |A>-|B> block, /2):")
            G_minus = sp.Matrix([[sp.factor(G_AA[i, j] - G_AB[i, j]) for j in (0, 1)] for i in (0, 1)])
            for i in (0, 1):
                for j in (0, 1):
                    print(f"    (G_AA - G_AB)[{i},{j}] = {G_minus[i, j]}")
            # Vector y = (|A,1> - a^2 |A,u>) - (|B,1> - a^2 |B,u>)
            # <y|y> = 2 * [1, -a2] (G_AA - G_AB) [1, -a2]^T
            vec = sp.Matrix([1, -a2_val])
            norm_y = sp.factor((2 * vec.T * (G_AA - G_AB) * vec)[0])
            print(f"\n  EXACT SYMBOLIC <y|y> (in m=m^2 and D) = {norm_y}")
            claimed = -(1 + 2 * m)**3 * (3 + 2 * m) / (4 * (5 + 2 * m)**2)
            print(f"  Matches claimed formula? {sp.simplify(norm_y - claimed) == 0}")
            print(f"  a^2 at h=2 = {sp.factor(a2_val)}")
            # Also check full determinant of G_AA - G_AB to see if there are any other negative eigenvalues or if D enters!
            det_minus = sp.factor((G_AA - G_AB).det())
            print(f"  det(G_AA - G_AB) = {det_minus}")


if __name__ == "__main__":
    check_pairing()
    check_level2_spin0_norm_symbolic()
