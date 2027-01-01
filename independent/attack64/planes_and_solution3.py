"""Exact biaxial family (M = 0 on the planes), potential form of order 5, and an independent run of the strong-field solution. Usage: python -X utf8 planes_and_solution3.py"""
import sympy as sp
from mpmath import mp, mpf, log, nstr
import expand_check as ec

r, n, m, a, b = sp.symbols('r n m a b', real=True)
S, V = r**2 + n**2, r**4 + a * r**2 + 2 * m * r + b
eta = [-1, 1, 1, 1]
N = sp.sqrt(V / S); lam = [1 / (2 * sp.sqrt(S))] * 2 + [sp.sqrt(S / V) / (4 * n)]       # e_i = lam_i X_i
C = sp.MutableDenseNDimArray.zeros(4, 4, 4)
for i in range(3):
    L = N * sp.diff(lam[i], r) / lam[i]; C[0, i+1, i+1], C[i+1, 0, i+1] = L, -L
    j, k = (i + 1) % 3, (i + 2) % 3; s = -2 * lam[i] * lam[j] / lam[k]
    C[i+1, j+1, k+1], C[j+1, i+1, k+1] = s, -s
low = lambda x, y, z: C[x, y, z] * eta[z]
G = [[[(low(x, y, z) - low(y, z, x) + low(z, x, y)) * eta[z] / 2 for z in range(4)] for y in range(4)] for x in range(4)]
d = lambda x, f: N * sp.diff(f, r) if x == 0 else 0
R = lambda x, y, z, e: d(x, G[y][z][e]) - d(y, G[x][z][e]) + sum(G[y][z][k] * G[x][k][e] - G[x][z][k] * G[y][k][e] - C[x, y, k] * G[k][z][e] for k in range(4))
ab = {a: 6 * n**2 - 1, b: n**2 - 3 * n**4}
at = lambda e, v: sp.N(e.subs(ab).subs(v), 40)
for v in ({n: sp.Rational(3, 5), m: sp.Rational(1, 7), r: sp.Rational(k, 3)} for k in (-7, -2, 1, 5)):
    for x in range(4):
        assert abs(at(sum(R(k, x, x, k) for k in range(4)), v) - 3 * eta[x]) < 1e-30
W = 1 - R(0, 3, 3, 0)
for mm in (sp.Rational(1, 7), sp.Rational(-2, 7)):
    lim = [at(W * r**3, {n: sp.Rational(3, 5), m: mm, r: e * 10**9}) for e in (1, -1)]
    print('biaxial family (n = 3/5): Ric = 3g at sampled points; m', mm, 'r^3 W(axis) at +-10^9:', *[sp.N(z, 8) for z in lim])
print('fibre/base ratio^2 -> 4 n^2 at both ends since V/S^2 -> 1; divided by |r|^-3 the electric part changes sign')

p, q = sp.symbols('p r'); f = (p - q) * (p + 2*q) * (2*p + q); F = f**2 / 6
raised = [(2 * sp.diff(F, p) - sp.diff(F, q)) / 3, (2 * sp.diff(F, q) - sp.diff(F, p)) / 3]
assert sp.expand(raised[0] - p * (p + 2*q) * f) == 0 and sp.expand(raised[1] + q * (2*p + q) * f) == 0
print('the two order 5 combinations are the gradient of pi g(c,s) f^2/6')

mp.dps = 25; ec.K, ec.H = 40, mpf(1) / 20
x, y = log(mpf('1.229752336283072')) / 2, mpf('0.9195555760361837')          # throat data of statement 3
be = [x, x, -2 * x]; A = [mp.exp(2 * v) for v in be]
rc = [2 * (A[i]**2 - (A[(i+1) % 3] - A[(i+2) % 3])**2) for i in range(3)]; Rm = sum(rc)
u = mp.sqrt(6 / (Rm - 2 * y * y)); qv = [y / u, -y / u, mpf(0)]
st = (be, A, qv, [-(v - Rm / 3) / u for v in rc], u, mpf(0)); t = mpf(0)
while True:
    s = ec.series(*st); du = [k * c for k, c in enumerate(s[4])][1:]
    if ec.ev(s[4], ec.H) <= 0: break
    st = tuple([ec.ev(c, ec.H) for c in v] for v in s[:4]) + (ec.ev(s[4], ec.H), ec.ev(du, ec.H)); t += ec.H
h = ec.H / 2
for _ in range(12): h -= ec.ev(s[4], h) / ec.ev(du, h)
B, w = [ec.ev(c, h) for c in s[0]], [ec.ev(c, h) for c in s[3]]
print('statement 3: half time', nstr(t + h, 16), 'beta1-beta2', nstr(B[0] - B[1], 3), 'w', [nstr(v, 8) for v in w], 'e^2beta', [nstr(mp.exp(2 * v), 7) for v in B], "u'+1", nstr(ec.ev(du, h) + 1, 3))
