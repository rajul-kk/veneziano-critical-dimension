"""Decompose FULL res_AA at m^2 = -1/2, h = 2 into ALL O(d) irreps (d = D - 1) to check what D bound (if any) it gives!"""
import sympy as sp

d = sp.symbols("d")  # d = D - 1
# At m^2 = -1/2, h = 2: a^2 = 2/3, b_perp is orthogonal to a, b'_perp is orthogonal to a'.
# Note u = a.b drops out COMPLETELY! Because res_AA = (1/9) (6 aa - 1) (3 (aa * bpbp - abp * bpa) + bpbp)!
# Let's check that identity first:
aa, bb, ab, ba, u, up = sp.symbols("aa bb ab ba u up")
orig = (6*aa - 1)*(12*aa*bb + 9*aa*u*up - 12*ab*ba - 6*ab*u - 6*ba*up + 4*bb)/36
# Substitute bb = bpbp + (3/2)*u*abp + (3/2)*up*bpa + (9/4)*u*up*aa, ab = abp + (3/2)*up*aa, ba = bpa + (3/2)*u*aa
bpbp, abp, bpa = sp.symbols("bpbp abp bpa")
subbed = sp.expand(orig.subs({
    bb: bpbp + sp.Rational(3, 2)*u*abp + sp.Rational(3, 2)*up*bpa + sp.Rational(9, 4)*u*up*aa,
    ab: abp + sp.Rational(3, 2)*up*aa,
    ba: bpa + sp.Rational(3, 2)*u*aa,
}))
print("res_AA in terms of (aa, bpbp, abp, bpa):", sp.factor(subbed))

# Now let \hat{a} = e (unit vector, a = sqrt(2/3) e), and \hat{b}_\perp = f (unit vector perp to e),
# so aa = (2/3) e.e', bpbp = |bp||bp'| f.f', abp = sqrt(2/3) |bp'| e.f', bpa = sqrt(2/3) |bp| f.e'.
# Factor out |bp||bp'| (positive since bp^2 = 1/2 - 3(-1/2) + u^2/EP^2 - u^2/a^2 = 2 + u^2*(3/2 - 3/2) = 2 > 0!):
# WAIT: check bp^2 at m=-1/2, h=2!
# EP2 = (3/2 + 1/2)^2 / (4 * 3/2) = 4 / 6 = 2/3 = a2!
# SO b_perp^2 = 1/2 - 3*(-1/2) + u^2/EP2 - u^2/a2 = 2 (CONSTANT, INDEPENDENT OF u!)
# Thus res_AA = |bp||bp'| * P(e, f; e', f') where e.f = 0, e'.f' = 0, e^2=f^2=e'^2=f'^2=1!
ee, ff, ef, fe = sp.symbols("ee ff ef fe")
P = sp.expand(subbed.subs({
    aa: sp.Rational(2, 3)*ee,
    bpbp: ff,
    abp: sp.sqrt(sp.Rational(2, 3))*ef,
    bpa: sp.sqrt(sp.Rational(2, 3))*fe,
}))
print("P(ee, ff, ef, fe) =", P)

# Notice P has degree <= 2 in e (and e') and degree 1 in f (and f')!
# Let's decompose P into O(d) irreps on the space of tensors T_{ijk} = e_i e_j f_k (plus degree 0,1 in e):
# Wait: P has terms of degree (0,1,2) in e and degree 1 in f:
# Degree 0 in e, 1 in f: coeff of ff is -1/9  <-- WAIT A SECOND!! NEGATIVE?!
# NO! ee^2 * ff has a trace part proportional to ff!!
# Let's compute the EXACT O(d) irrep projections for ALL irreps that couple to (e^0 f, e^1 f, e^2 f)!
# 1) Odd parity under e -> -e (Wait: total degree in (e, f) is:
#    - deg 1 (vector): f_i  [only from ff]
#    - deg 2 (rank 2): e_i f_j = sym traceless S_{ij} = (e_i f_j + e_j f_i)/2  +  antisym A_{ij} = (e_i f_j - e_j f_i)/2
#      Notice: S.S' = (ee*ff + ef*fe)/2,  A.A' = (ee*ff - ef*fe)/2!
#      Wait: S is ALREADY traceless because e.f = 0!
#    - deg 3 (rank 3): e_i e_j f_k!
#      Decompose e_i e_j f_k (with e^2=1, e.f=0) into O(d) irreps:
#      (a) Vector (spin 1) trace part!
#          Contracting i=j gives e^2 f_k = f_k!
#          Contracting i=k gives (e.f) e_j = 0!
#          So there is ONLY ONE vector trace: V_k = f_k!
#          Wait: in total, the vector (spin-1) sector has ONLY ONE state f_k!
#          Wait: what is the projector onto traceless rank-3 tensors in e_i e_j f_k?
#          Let's write the exact inner products of the 3 irreps in e_i e_j f_k:
#          (i) Symmetric traceless spin-3: Y_{ijk} = Sym(e_i e_j f_k) - trace
#              Sym(e_i e_j f_k) = (e_i e_j f_k + e_i f_j e_k + f_i e_j e_k)/3
#              Its trace on (i,j) is (1/3) f_k!
#              So Y_{ijk} = Sym(e_i e_j f_k) - (1/(3*(d+2))) (delta_{ij} f_k + delta_{ik} f_j + delta_{jk} f_i)!
#              Check trace of Y on (i,j): (1/3) f_k - (1/(3*(d+2))) (d f_k + f_k + f_k) = 0! EXACT!
#              Compute Y . Y' = Y_{ijk} Y'_{ijk}:
#              Sym . Sym' = (ee^2 * ff + 2 * ee * ef * fe) / 3
#              And trace subtraction gives: Y . Y' = (ee^2 * ff + 2 * ee * ef * fe)/3 - (1/(3*(d+2))) * ff!
#          (ii) Mixed-symmetry hook (2,1) traceless: H_{ijk} = (e_i e_j f_k - (e_i f_j e_k + f_i e_j e_k)/2) - trace!
#              Note H is symmetric in (i,j) and satisfies H_{ijk} + H_{jki} + H_{kij} = 0!
#              Actually easier: define H_{ijk} = (2 e_i e_j f_k - e_i f_j e_k - f_i e_j e_k)/3 - trace!
#              Check trace on (i,j): (2/3) f_k! Check trace on (i,k): (-1/3) f_k!
#              To make it traceless AND satisfy cyclic sum = 0:
#              Use c*(2 delta_{ij} f_k - delta_{ik} f_j - delta_{jk} f_i):
#              Trace on (i,j) is c*(2d - 1 - 1) f_k = 2c(d-1) f_k. Set = (2/3) f_k => c = 1/(3*(d-1))!
#              Check trace on (i,k): c*(2 - d - 1) f_k = -c(d-1) f_k = -(1/3) f_k! MATCHES!
#              Compute H . H':
#              Let U = (2 e_i e_j f_k - e_i f_j e_k - f_i e_j e_k)/3.
#              U . U' = (4 ee^2 ff + 2 ee^2 ff - 4 ee ef fe - 2 ee ef fe) / 9 ... let's compute with SymPy explicitly!

# Let's compute Y.Y', H.H', S.S', A.A', V.V' directly by symbolic index contraction!
# Basis of (e, f) tensors:
# T1 = e_i e_j f_k, T2 = e_i f_j e_k, T3 = f_i e_j e_k
# D1 = d_ij f_k, D2 = d_ik f_j, D3 = d_jk f_i
# Inner product matrix between [T1, T2, T3, D1, D2, D3] and primed:
# Using e^2=1, f^2=1, e.f=0:
# T1.T1' = ee^2 ff, T1.T2' = ee ef fe, T1.T3' = ee ef fe
# T1.D1' = ff, T1.D2' = 0, T1.D3' = 0
# D1.D1' = d*ff, D1.D2' = ff, D1.D3' = ff
M_ip = sp.Matrix([
    [ee**2*ff, ee*ef*fe, ee*ef*fe, ff,   0,    0   ],
    [ee*ef*fe, ee**2*ff, ee*ef*fe, 0,    ff,   0   ],
    [ee*ef*fe, ee*ef*fe, ee**2*ff, 0,    0,    ff  ],
    [ff,       0,        0,        d*ff, ff,   ff  ],
    [0,        ff,       0,        ff,   d*ff, ff  ],
    [0,        0,        ff,       ff,   ff,   d*ff],
])

vY = sp.Matrix([sp.Rational(1, 3), sp.Rational(1, 3), sp.Rational(1, 3),
                -sp.Integer(1)/(3*(d+2)), -sp.Integer(1)/(3*(d+2)), -sp.Integer(1)/(3*(d+2))])
vH = sp.Matrix([sp.Rational(2, 3), sp.Rational(-1, 3), sp.Rational(-1, 3),
                -sp.Integer(2)/(3*(d-1)), sp.Integer(1)/(3*(d-1)), sp.Integer(1)/(3*(d-1))])

# Verify orthogonality Y . H' == 0!
assert sp.simplify((vY.T * M_ip * vH)[0]) == 0
YY = sp.expand((vY.T * M_ip * vY)[0])
HH = sp.expand((vH.T * M_ip * vH)[0])
SS = sp.expand((ee*ff + ef*fe)/2)
AA = sp.expand((ee*ff - ef*fe)/2)
VV = ff

print("\nIrrep kernels:")
print("  Spin-3 (Y.Y') =", sp.factor(YY))
print("  Hook(2,1) (H.H') =", sp.factor(HH))
print("  Spin-2 (S.S') =", SS)
print("  Antisym2 (A.A') =", AA)
print("  Spin-1 (V.V') =", VV)

# Solve P = c3*YY + cH*HH + c2*SS + cA*AA + c1*VV!
c3, cH, c2, cA, c1 = sp.symbols("c3 cH c2 cA c1")
diff = sp.Poly(sp.expand(P - (c3*YY + cH*HH + c2*SS + cA*AA + c1*VV)), ee, ff, ef, fe)
sol = sp.solve(diff.coeffs(), [c3, cH, c2, cA, c1])
print("\nExact O(D-1) irrep decomposition of res_AA at m^2=-1/2, h=2 (D = d + 1):")
for k, v in sol.items():
    print(f"  {k} = {sp.factor(v.subs(d, sp.Symbol('D') - 1))}")
