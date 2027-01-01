"""Independent derivation of the level-2 spin-1 mirror vs twisted residues (Remark 5)."""
import sympy as sp


def check_spin1_mirror_vs_twisted():
    m2, D = sp.symbols("m2 D")
    c = 1 + m2
    e = 2 + m2
    z2, z3, z4 = sp.symbols("z2 z3 z4")
    p23, p24, p25, p34, p35, p45 = sp.symbols("p23 p24 p25 p34 p35 p45")

    # 1. MIRROR ORDERING: (1,2) at X13=level 0 or 1, (3), | X14=level 2 | (4), (5,6) at X15=level 0 or 1
    F = (
        (1 - z2) ** (2 * p23 - c)
        * (1 - z3) ** (2 * p34 - c)
        * (1 - z4) ** (2 * p45 - c)
        * (1 - z2 * z3) ** (2 * p24)
        * (1 - z3 * z4) ** (2 * p35)
        * (1 - z2 * z3 * z4) ** (2 * p25)
    )
    F_z3_2 = sp.simplify(sp.series(F, z3, 0, 3).removeO().coeff(z3, 2))

    # Extract level-1 SCALAR (kappa^0 part) on left and right, and level-0 on left and right.
    # For a level-1 scalar on X13, we only need the kappa=0 part (since k-independent = scalar)!
    #Wait: let's check! In the rest frame of p = p1+p2+p3 = (sqrt(e), 0):
    # At level n2 in {0,1} with kappa=0:
    #   p3 = (E3, v3), q = (Eq, -v3), k = (0, vk) with vk . v3 = 0, vk^2 = (n2 - 3*m2)/4.
    #   Wait: does averaging over the orientation of vk (in the plane orthogonal to v3) kill vk?
    #   Even simpler: at level n2=1, the residue is LINEAR in k, so setting k=0 ALREADY projects onto the scalar (1,0)!
    #   Wait: let's check if k^2 appears at n2=1! No, F_z3_2 at z2^1 is linear in p2, hence linear in k!
    #   Wait: check p2^2? p2^2 = -m2 is already substituted! Only p2.p3, p2.p4, p2.p5 appear, ALL linear in p2!
    #   Wait: what about (p2.p4)^2? In F_z3_2, (1-z2 z3)^{2 p24} expanded to z3^2 gives z2^2 (p24)^2,
    #   which is order z2^2, NOT z2^1!
    #   So at z2^1, EVERY term is AT MOST LINEAR in p2, hence setting k=0 (p2 = q/2) EXACTLY extracts the level-1 scalar (1,0)!!
    #   (Let's verify that k=0 gives the exact scalar state!)

    def res_mirror(n2, n4):
        t = sp.series(F_z3_2, z2, 0, n2 + 1).removeO().coeff(z2, n2)
        t = sp.series(t, z4, 0, n4 + 1).removeO().coeff(z4, n4)
        return sp.expand(t)

    # Kinematics with k=0, k'=0:
    # Left: p3 = (E3, v3), p2 = q/2 = (Eq/2, -v3/2)
    # Right (mirror): p4 = (-E3', -v3'), p5 = q'/2 = (-Eq'/2, +v3'/2)
    # Wait: what is the SPIN-1 projection of a polynomial in cos(theta) = (v3 . v3') / (|v3| |v3'|)?
    # In D-1 spatial dimensions, the residue for (scalar, scalar) -> level 2 -> (scalar, scalar)
    # is a polynomial of degree <= 2 in d33 = v3 . v3':
    #   R(d33) = A_0 + A_1 * d33 + A_2 * d33^2
    # Spin-2 is proportional to (d33^2 - |v3|^2 |v3'|^2 / (D-1)), spin-0 is constant,
    # and SPIN-1 IS PURELY THE COEFFICIENT A_1 OF d33 = (v3 . v3')!!
    # Wait: check the sign! For a massive spin-1 vector V(p), coupling A_L = g_L (eps . p3) = g_L (vec(eps) . v3),
    # mirrored A_R = g_R (vec(eps) . v3') (since p4 = -p3',Wait: check sign of p4 = -p3'!).
    # Wait: let's check the sign carefully!
    # Left: A(q, p3, V(-p)) = g_L eps . p3 (since q + p3 = p and eps.p = 0, eps.(q - p3) = -2 eps.p3).
    # Right (mirror): A(V(p), p4, q') with p4 = -p3', q' = -q':
    #   For a massive vector, sum_pol (eps.p3)(eps.p4) = (v3 . (-v3')) = - (v3 . v3')!
    #   Wait: check the sign of A(V, 4, q') vs A(q, 3, V) at level 0 (4-point amplitude A(1,2,3,4))!
    #   At level 0 (n2=0, n4=0), A_6 reduces to A_4(q, p3, p4, q') where q=p1+p2, q'=p5+p6:
    #   For A_4 at level 2: residue is (c - 2 p3.p4)(c - 2 p3.p4 + 1)/2.
    #   Since p3.p4 = E3*E3' - v3.v3', -2 p3.p4 = -2 E3 E3' + 2 (v3.v3').
    #   So the coefficient of +(v3 . v3') in A_4's level-2 residue is POSITIVE (+2*(c - 2 E3 E3' + 1/2) = c + 1 - e/2 ... wait let's compute!).
    d33 = sp.Symbol("d33")

    def get_mirror_spin1(n2, n4):
        E3_L = (e - n2) / 2
        Eq_L = (e + n2) / 2
        E3_R = (e - n4) / 2
        Eq_R = (e + n4) / 2
        # p2.p3 at k=0: q.p3/2 = ((p-p3).p3)/2 = (-E3_L - m2)/2 ... wait:
        # q.p3 = (p^2 - q^2 - p3^2)/2 = (-e + (m2+n2) + m2)/2 = (n2 - 2 + m2)/2 = (n2 + c - 3)/2
        p23_val = (n2 + c - 3) / 4
        p45_val = (n4 + c - 3) / 4
        # p3 = (E3_L, v3), p2 = (Eq_L/2, -v3/2)
        # p4 = (-E3_R, -v3'), p5 = (-Eq_R/2, +v3'/2)
        subs = {
            p23: p23_val,
            p45: p45_val,
            p34: E3_L * E3_R / e - d33,
            p35: E3_L * (Eq_R / 2) / e + d33 / 2,
            p24: (Eq_L / 2) * E3_R / e + d33 / 2,
            p25: (Eq_L / 2) * (Eq_R / 2) / e - d33 / 4,
        }
        expr = sp.expand(res_mirror(n2, n4).subs(subs))
        # Coefficient of d33 = v3 . v3'
        return sp.factor(sp.Poly(expr, d33).coeff_monomial(d33))

    vv = get_mirror_spin1(0, 0)
    vu = get_mirror_spin1(0, 1)
    uv = get_mirror_spin1(1, 0)
    uu = get_mirror_spin1(1, 1)
    print("MIRROR spin-1 (coeff of v3.v3'):")
    print("  vv =", vv)
    print("  vu =", vu)
    print("  uv =", uv)
    print("  uu =", uu)
    print("  det(mirror) =", sp.factor(vv * uu - vu * uv))

    # 2. TWISTED ORDERING:
    # Left side: (1, 2) at X13 = level 1, (3) external scalar. Cut at X14 = level 2.
    # Right side: (4, 5) at X46 = level 1 (instead of (5,6) at X15 = level 1!), (6) external scalar!
    # Wait: how do we get the residue at X13 = -c, X14 = -e, X46 = -c from the 6-point KN integrand?
    # Just use the u-variables directly!
    # Wait: in our coordinates x1=0, x2, x3, x4, x5=1, x6=oo:
    #   u13 = z2, u14 = z3, u46 = (1 - z4)/(1 - z3 z4)!
    # Let w4 = 1 - z4! Then z4 = 1 - w4, and as w4 -> 0, u46 = w4 / (1 - z3 + z3 w4) -> 0!
    # Even simpler: use dihedral reflection of the right side!
    # In the 6-point amplitude A_6(1, 2, 3, 4, 5, 6), the cyclic ordering on the right of cut X14 is (4, 5, 6).
    # Swapping the right side (4, 5, 6) -> (6, 5, 4) simply replaces the right-side ordering!
    # Wait: in our integrand for (1, 2, 3, 4, 5, 6), let's just change variable z4 -> 1 - w4!
    # Let's check: the integrand is
    #   z2^{X13+m2-1} z3^{X14+m2-1} z4^{X15+m2-1} (1-z2)^{2p23-c} (1-z3)^{2p34-c} (1-z4)^{2p45-c}
    #   (1-z2 z3)^{2p24} (1-z3 z4)^{2p35} (1-z2 z3 z4)^{2p25}
    # Substitute z4 = 1 - w4! Then (1 - z4) = w4 has exponent 2*p45 - c = X46 + m2 - 1!!
    # YES! Because X46 = (p4+p5)^2 = -2m2 + 2p45 => X46 + m2 - 1 = 2p45 - c!
    # So the residue at X46 = -(m2 + n4) is literally [w4^{n4}] of:
    #   (1 - w4)^{X15+m2-1} (1 - z2)^{2p23-c} (1 - z3)^{2p34-c}
    #   (1 - z2 z3)^{2p24} (1 - z3(1-w4))^{2p35} (1 - z2 z3(1-w4))^{2p25}
    # Let's verify X15 + m2 - 1 = 2 p56 - c!
    # Wait: (p5+p6)^2 = X15 = -2m2 + 2p56 => X15 + m2 - 1 = 2p56 - c!
    w4 = sp.Symbol("w4")
    p56 = sp.Symbol("p56")
    F_tw = (
        (1 - z2) ** (2 * p23 - c)
        * (1 - z3) ** (2 * p34 - c)
        * (1 - w4) ** (2 * p56 - c)
        * (1 - z2 * z3) ** (2 * p24)
        * (1 - z3 * (1 - w4)) ** (2 * p35)
        * (1 - z2 * z3 * (1 - w4)) ** (2 * p25)
    )
    # Extract [z3^2 z2^1 w4^1] (level 1 on X13, level 2 on X14, level 1 on X46):
    # Wait: note that at z3=0, 1 - z3*(1-w4) = 1, so we can expand in z3 first, then z2, then w4!
    F_tw_z3_2 = sp.simplify(sp.series(F_tw, z3, 0, 3).removeO().coeff(z3, 2))
    res_tw_11 = sp.series(F_tw_z3_2, z2, 0, 2).removeO().coeff(z2, 1)
    res_tw_11 = sp.expand(sp.series(res_tw_11, w4, 0, 2).removeO().coeff(w4, 1))

    # Now plug in TWISTED kinematics (k=0 on left, k'=0 on right):
    # Left: q = p1+p2 (level 1), p3 (scalar phi):
    #   p3 = (E3, v3), p2 = q/2 = (Eq/2, -v3/2), where E3 = c/(2*sqrt(e)), Eq = (c+2)/(2*sqrt(e))
    # Right: q' = p4+p5 (level 1, X46 = -c), p6 (scalar phi)!
    #   Compare with mirror! On right, p4+p5+p6 = -p, so q' = (-Eq, +v3'), p6 = (-E3, -v3')!
    #   (Here v3' is the momentum of the RIGHT external scalar phi, i.e. p6 = -p3'!)
    #   And with k'=0: p4 = p5 = q'/2 = (-Eq/2, +v3'/2)!
    E3_1 = (e - 1) / 2
    Eq_1 = (e + 1) / 2
    p23_1 = (1 + c - 3) / 4
    # On right: p5.p6 = (q'/2).p6 = (1 + c - 3)/4 = p23_1
    subs_tw = {
        p23: p23_1,
        p56: p23_1,
        # p3 = (E3_1, v3), p2 = (Eq_1/2, -v3/2)
        # p4 = (-Eq_1/2, +v3'/2), p5 = (-Eq_1/2, +v3'/2)
        p34: E3_1 * (Eq_1 / 2) / e + d33 / 2,
        p35: E3_1 * (Eq_1 / 2) / e + d33 / 2,
        p24: (Eq_1 / 2) * (Eq_1 / 2) / e - d33 / 4,
        p25: (Eq_1 / 2) * (Eq_1 / 2) / e - d33 / 4,
    }
    expr_tw = sp.expand(res_tw_11.subs(subs_tw))
    uu_tw = sp.factor(sp.Poly(expr_tw, d33).coeff_monomial(d33))
    print("\nTWISTED spin-1 (X13=1, X14=2, X46=1, coeff of v3.v3' where v3' = -vec(p6)):")
    print("  uu_tw =", uu_tw)
    print("  -uu_tw =", sp.factor(-uu_tw))
    print("  det(twisted with -uu_tw) =", sp.factor(vv * (-uu_tw) - vu * uv))
    print("  det(twisted with +uu_tw) =", sp.factor(vv * (+uu_tw) - vu * uv))


if __name__ == "__main__":
    check_spin1_mirror_vs_twisted()
