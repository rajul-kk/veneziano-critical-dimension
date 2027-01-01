"""Check: (1) Does superstring.py's G_AA and G_AB individually match exact O(D-1) averaging, or did b_perp only cancel in G_AA - G_AB?
(2) At m^2 = -1/2, h = 2, what is the FULL residue res_AA and res_AB (all spins, not just spin 0)? Does D <= 10 appear at Z13=Z15=-1, Z14=-2?
"""
import sys
sys.path.insert(0, "D:/Work/science/veneziano-critical-dimension/multiparticle")
import superstring
import sympy as sp
from check_ns import ns_residue_13_14_15, ns_residue_24_14_15

m, D = sp.symbols("m D")
d = D - 1
u, up = sp.symbols("u up")
v11, v12, v21, v22 = sp.symbols("v11 v12 v21 v22")
a_abs, bp_abs, bpp_abs = sp.symbols("a_abs bp_abs bpp_abs")

# Check at m = 0, D = 4: exact G_AA and G_AB separately vs superstring.py!
h = 2
M2 = m + h
EP2 = (M2 + sp.Rational(1, 2))**2 / (4 * M2)
E32 = (M2 - sp.Rational(1, 2))**2 / (4 * M2)
EPE3 = (M2**2 - sp.Rational(1, 4)) / (4 * M2)
a2_val = sp.cancel(E32 - m)
b2_val = sp.Rational(1, 2) - 3 * m + u**2 / EP2
bp2_val = sp.cancel(b2_val - u**2 / a2_val)
bpp2_val = sp.cancel(sp.Rational(1, 2) - 3 * m + up**2 / EP2 - up**2 / a2_val)

# Keep symbolic cross dot products aa, ab, ba, bb to inspect what monomials ACTUALLY appear in res_AA and res_AB!
aa, ab, ba, bb = sp.symbols("aa ab ba bb")

def dot_same(x, y, s):
    if (x, y) == ("P", "P"): return -(m + sp.Rational(1, 2))
    if (x, y) == ("p", "p"): return -m
    if (x, y) == ("r", "r"): return sp.Rational(1, 2) - 3 * m
    if {x, y} == {"P", "r"}: return sp.Integer(0)
    if {x, y} == {"P", "p"}: return -EPE3 - a2_val
    if {x, y} == {"r", "p"}: return s * (1 + (M2 - sp.Rational(1, 2)) / (M2 + sp.Rational(1, 2)))

def dot_cross(x, y):
    t_prod = {
        ("P", "P"): EP2, ("p", "p"): E32, ("P", "p"): EPE3, ("p", "P"): EPE3,
        ("P", "r"): -up, ("r", "P"): -u,
        ("p", "r"): -up * (M2 - sp.Rational(1, 2)) / (M2 + sp.Rational(1, 2)),
        ("r", "p"): -u * (M2 - sp.Rational(1, 2)) / (M2 + sp.Rational(1, 2)),
        ("r", "r"): u * up / EP2,
    }[(x, y)]
    sp_prod = {
        ("P", "P"): aa, ("p", "p"): aa, ("P", "p"): -aa, ("p", "P"): -aa,
        ("P", "r"): -ab, ("r", "P"): -ba, ("p", "r"): ab, ("r", "p"): ba, ("r", "r"): bb,
    }[(x, y)]
    return -t_prod + sp_prod

leg_def = {
    1: [("P", sp.Rational(1, 2)), ("r", sp.Rational(1, 2))],
    2: [("P", sp.Rational(1, 2)), ("r", sp.Rational(-1, 2))],
    3: [("p", sp.Integer(1))],
}

def build_Z(right_order, m_sub):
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
        Z[(i, j)] = sp.expand((X + m - (sp.Rational(1, 2) if (j - i) % 2 == 0 else 0)).subs(m, m_sub))
    return Z

# Check monomials in (aa, ab, ba, bb) at m = 0
Z_AA_0 = build_Z((3, 2, 1), sp.Integer(0))
res_AA_0 = sp.expand(ns_residue_13_14_15(Z_AA_0, 1, 2, 1))
poly_AA_0 = sp.Poly(res_AA_0, aa, ab, ba, bb)
print("At m=0, h=2, monomials in (aa, ab, ba, bb) of res_AA:")
for mon, coeff in poly_AA_0.terms():
    print(f"  {mon}: {sp.factor(coeff)}")

Z_AB_0 = build_Z((1, 2, 3), sp.Integer(0))
mirror = lambda i: (4 - i) % 6 + 1
Z_AB_0_mir = {tuple(sorted((mirror(i), mirror(j)))): val for (i, j), val in Z_AB_0.items()}
res_AB_0 = sp.expand(ns_residue_24_14_15(Z_AB_0_mir, 1, 2, 1))
poly_AB_0 = sp.Poly(res_AB_0, aa, ab, ba, bb)
print("\nAt m=0, h=2, monomials in (aa, ab, ba, bb) of res_AB:")
for mon, coeff in poly_AB_0.terms():
    print(f"  {mon}: {sp.factor(coeff)}")

# NOW CHECK TRUE O(d) AVERAGE OF res_AA_0 AND res_AB_0 vs superstring.py AT m=0, D=4!
# True O(d) average of (aa, ab, ba, bb) at degree <= 2:
# Notice if bb^2 appears!
a2_0 = a2_val.subs(m, 0)
EP2_0 = EP2.subs(m, 0)
b2_0 = sp.Rational(1, 2) + u**2 / EP2_0
bp2_0 = sp.Rational(1, 2) + up**2 / EP2_0
# True O(d) averages for degree 0, 2, 4 in (aa, ab, ba, bb) when degree in (ab,ba,bb) <= 2:
def true_avg_at_m0(res_expr, D_val):
    dd = sp.Integer(D_val - 1)
    # Substitute c1, c2, c3, c4 with orthonormal v11, v12, v21, v22
    c1 = a_abs**2 * v11
    c2 = (up / a_abs**2) * c1 + a_abs * bpp_abs * v21
    c3 = (u / a_abs**2) * c1 + a_abs * bp_abs * v12
    c4 = ((u * up) / a_abs**4) * c1 + (u / a_abs**2) * a_abs * bpp_abs * v21 + (up / a_abs**2) * a_abs * bp_abs * v12 + bp_abs * bpp_abs * v22
    expr = sp.expand(res_expr.subs({aa: c1, ab: c2, ba: c3, bb: c4}))
    p = sp.Poly(expr, v11, v12, v21, v22)
    tot = sp.Integer(0)
    for (e11, e12, e21, e22), co in p.terms():
        if (e11 + e12) % 2 or (e21 + e22) % 2 or (e11 + e21) % 2 or (e12 + e22) % 2:
            continue
        deg = e11 + e12 + e21 + e22
        if deg == 0: w = sp.Integer(1)
        elif deg == 2: w = sp.Integer(1) / dd
        elif deg == 4:
            if max(e11, e12, e21, e22) == 4: w = sp.Integer(3) / (dd * (dd + 2))
            elif (e11, e12, e21, e22) in ((2,2,0,0),(0,0,2,2),(2,0,2,0),(0,2,0,2)): w = sp.Integer(1) / (dd * (dd + 2))
            elif (e11, e12, e21, e22) in ((2,0,0,2),(0,2,2,0)): w = (dd + 1) / (dd * (dd - 1) * (dd + 2))
            elif (e11, e12, e21, e22) == (1,1,1,1): w = -sp.Integer(1) / (dd * (dd - 1) * (dd + 2))
            else: raise ValueError((e11,e12,e21,e22))
        else: raise ValueError(deg)
        tot += co * w
    tot = sp.expand(tot)
    p2 = sp.Poly(tot, a_abs, bp_abs, bpp_abs)
    out = sp.Integer(0)
    for (ea, eb, ebp), co in p2.terms():
        out += co * (a2_0**(ea // 2)) * ((b2_0 - u**2 / a2_0)**(eb // 2)) * ((bp2_0 - up**2 / a2_0)**(ebp // 2))
    out = sp.Poly(sp.expand(out), u, up)
    return [[out.coeff_monomial((i, j)) for j in (0, 1)] for i in (0, 1)]

s_fn, o_fn, _ = superstring.gram(sp.QQ(0, 1), 2)
print("\nCompare G_AA and G_AB INDIVIDUALLY at m=0, D=4:")
print("  superstring.py G_AA =", s_fn(4))
print("  true O(3) avg  G_AA =", true_avg_at_m0(res_AA_0, 4))
print("  superstring.py G_AB =", o_fn(4))
print("  true O(3) avg  G_AB =", true_avg_at_m0(res_AB_0, 4))

# Now inspect FULL res_AA and res_AB at m = -1/2, h = 2!
Z_AA_m = build_Z((3, 2, 1), sp.Rational(-1, 2))
res_AA_m = sp.expand(ns_residue_13_14_15(Z_AA_m, 1, 2, 1))
print("\nAt m=-1/2, h=2, FULL res_AA =", sp.factor(res_AA_m))
Z_AB_m = build_Z((1, 2, 3), sp.Rational(-1, 2))
Z_AB_m_mir = {tuple(sorted((mirror(i), mirror(j)))): val for (i, j), val in Z_AB_m.items()}
res_AB_m = sp.expand(ns_residue_24_14_15(Z_AB_m_mir, 1, 2, 1))
print("At m=-1/2, h=2, FULL res_AB =", sp.factor(res_AB_m))
