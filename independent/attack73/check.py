"""Independent check of Proposition AA: constant, normalisation, inequality, role of the condition. Usage: python -B check.py"""
import sys
from math import pi, factorial
from pathlib import Path
import numpy as np
from scipy.special import betaln, eval_gegenbauer

Z = pi ** 2 / 6
# Im A = 1/2 g^4 S^4 int dPhi_2(D=10) M^2, dPhi_2 = (k^7 / (4 sqrt(S) (2 pi)^8)) dOmega_8, k = sqrt(S)/2; c(0) = (2/pi) int dS Im A / S^3
phase = .5 / (512 * (2 * pi) ** 8) * pi ** 4 / 3
unit = 1 / (2 ** 11 * pi ** 7)
N = 2 / pi * phase / unit * 128                # dS dx S^4 (4ac/S^2)^3 -> 128 (ac)^3 / (a+c)^3 da dc
print('prefactor %.6f, expected 2 pi^2/3 = %.6f' % (N, 2 * pi ** 2 / 3))

h = .01
q, u = np.arange(-34, 34, h) + h / 2, np.arange(0, 14, h) + h / 2       # ac = e^q, a/c = e^{2u}; da dc = p dq du
Q, U = np.meshgrid(q, u, indexing='ij')
P, a, c = np.exp(Q), np.exp(Q / 2 + U), np.exp(Q / 2 - U)
D = N * 2 * h * h * P ** 4 / (a + c) ** 3
integral = lambda f: (D * f ** 2).sum()
beta = lambda s, a=a, c=c: s * np.exp(betaln(s * a, s * c)) / (a + c)
FL = np.maximum(1 / P - 1, 0)
print('floor constant %.5f, closed form 2 pi^3/45 = %.5f, at string gamma %.4f' % (integral(FL), 2 * pi ** 3 / 45, 2 * pi ** 3 / 45 / Z ** .5))
print('string trees %.4f' % integral(beta(1)))
sys.path.insert(0, str(Path(__file__).parents[2] / 'tendim'))
import robust
print('robust.floor: floor %.5f, string %.5f' % (robust.floor(lambda a, c: np.maximum(1 / (a * c) - 1, 0)), robust.floor(lambda a, c: np.exp(betaln(a, c)) / (a + c))))

print('\nwithout the condition: F(x) sqrt-gamma-scaled floor using only min(a,c) <= lambda_1, x = lambda_1 sqrt(gamma)')
for x in (1, .9, .78, .5, .25, .1, .01):
    print('  x %.2f  F %.5f  F/x (= floor at lambda_1 = 1) %.4f' % (x, integral(np.where(c <= x, FL, 0)), integral(np.where(c <= x, FL, 0)) / x))

print('\ninequality M >= 1/(ac) - gamma, smallest slack / gamma and true c(0) against the floor')
for mix in ({1: 1}, {1: .5, 2: .5}, {1: .9, 2: .1}, {1: .98, 5: .02}):
    M, g, l1 = sum(w * beta(s) for s, w in mix.items()), sum(w * s * s for s, w in mix.items()) * Z, 1 / max(mix)
    ok = (P > 1e-6)
    print('  slopes', mix, 'lambda_1 sqrt(gamma) %.3f  slack %.2e  M<0: %s  c(0) %.4f  floor %.4f' % (
        l1 * g ** .5, ((M - 1 / P + g) / g)[ok].min(), (M < 0).any(), integral(M), 2 * pi ** 3 / 45 / g ** .5))

print('\nresidues of the string function at a = -m: |rho_m(c)| <= rho_m(0) = 1/m on 0 <= c <= m, lowest SO(9) coefficient')
gx, gw = np.polynomial.legendre.leggauss(60)
def rho(m, c):
    r = np.ones_like(c) * (-1) ** (m + 1) / factorial(m)
    for k in range(1, m):
        r = r * (c - k)
    return r
for m in (1, 2, 3, 5, 10, 20):
    cc = np.linspace(0, m, 2001)
    co = [(gw * (1 - gx ** 2) ** 3 * rho(m, m * (1 - gx) / 2) * eval_gegenbauer(l, 3.5, gx)).sum() / eval_gegenbauer(l, 3.5, 1.) for l in range(m)]
    print('  m %2d  max|rho| m = %.6f   min coefficient %.1e   outside the range, |rho(1.5 m)| m = %.2e' % (m, abs(rho(m, cc)).max() * m, min(co), abs(rho(m, np.array([1.5 * m])))[0] * m))
print('\nrange beyond lambda_1 for the string: max |M - 1/(ac)|/gamma over all a, c > 0: %.4f' % (abs(beta(1) - 1 / P)[P > 1e-6].max() / Z))
