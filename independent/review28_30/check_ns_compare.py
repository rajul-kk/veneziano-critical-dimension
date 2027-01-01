"""Compare superstring.py's rotation average against exact O(D-1) average, and inspect m^2 = -1/2 at level h = 2."""
import sys
sys.path.insert(0, "D:/Work/science/veneziano-critical-dimension/multiparticle")
import superstring
import sympy as sp

from check_ns import ns_residue_13_14_15, ns_residue_24_14_15

m, D = sp.symbols("m D")
d = D - 1

# 1. Compare superstring.py's gram(m, 2) against our exact formula at m = 0, D = 4 and m = 1/3, D = 10
for m_val in (sp.Rational(0), sp.Rational(1, 3), sp.Rational(-1, 2)):
    for D_val in (4, 10):
        # superstring.py uses sympy.QQ
        s_fn, o_fn, a2_ss = superstring.gram(sp.QQ(m_val.p, m_val.q), 2)
        s_ss = s_fn(D_val)
        o_ss = o_fn(D_val)
        diff_ss = [[sp.Rational(int(s_ss[i][j].numerator), int(s_ss[i][j].denominator))
                    - sp.Rational(int(o_ss[i][j].numerator), int(o_ss[i][j].denominator))
                    for j in (0, 1)] for i in (0, 1)]
        sum_ss = [[sp.Rational(int(s_ss[i][j].numerator), int(s_ss[i][j].denominator))
                   + sp.Rational(int(o_ss[i][j].numerator), int(o_ss[i][j].denominator))
                   for j in (0, 1)] for i in (0, 1)]

        # Our exact symbolic (G_AA - G_AB) from check_ns.py:
        g00 = ((2*m + 1)*(-8*D*m**3 - 52*D*m**2 - 110*D*m - 75*D + 144*m**4 + 488*m**3 + 236*m**2 - 250*m + 156)/(512*(D - 1)*(m + 2)**2)).subs({m: m_val, D: D_val})
        g01 = (-(2*m + 1)*(2*D*m + 3*D + 12*m**2 + 18*m - 12)/(32*(D - 1)*(m + 2))).subs({m: m_val, D: D_val})
        g11 = ((2*m + 1)*(-2*D*m - 3*D + 4*m**2 + 22*m + 28)/(2*(D - 1)*(2*m + 5)**2)).subs({m: m_val, D: D_val})
        exact_diff = [[g00, g01], [g01, g11]]

        print(f"m={m_val}, D={D_val}:")
        print(f"  superstring.py G_AA - G_AB = {diff_ss}")
        print(f"  our exact      G_AA - G_AB = {exact_diff}")
        print(f"  MATCHES? {diff_ss == exact_diff}")
        if m_val == sp.Rational(-1, 2):
            print(f"  superstring.py G_AA + G_AB at m=-1/2 = {sum_ss}")
            M_sum = sp.Matrix(sum_ss)
            print(f"  eigenvalues of G_AA + G_AB at m=-1/2, D={D_val}: {M_sum.eigenvals()}")
