"""Checks for report.md. Usage: python -B check.py (under a minute)"""
import numpy as np
from math import pi, gamma
from scipy.integrate import quad
from scipy.optimize import brentq, linprog
from scipy.special import eval_genlaguerre, kv

# 1. K0 from the box of one massive multiplet, g^4 int dT T^3 (4 pi T)^(-d/2) exp(-m^2 T), at alpha' = 1.
#    With T = pi^2/s this is K0 int ds (4 pi s)^(-k/2) exp(-l^2/4s), K0 = pi^(8-d) (4 pi)^(5-d).
for d in (9, 8, 4):
    k = 10 - d
    print('d=%d K0: box %.6e, STRETCH %.6e' % (d, pi**(8 - d) * (4 * pi)**(5 - d), (4 * pi**2)**k / (2**10 * pi**7)))
m, l = .7, 1.4 * pi
box = quad(lambda T: T**3 * (4 * pi * T)**-2 * np.exp(-m * m * T), 0, np.inf)[0]
print('d=4, P=0: box %.6e, K0 G_6 %.6e' % (box, 4 * pi**5 / (4 * pi**3 * l**4)))

# 2. d=4 finitely many towers: G_6 minus its polynomial part is ~ P^4 ln P, so the force is a power, not finite range
G = lambda P: P**2 * kv(2, P) / (2 * pi)**3
h = [G(P) - (2 - P * P / 2) / (2 * pi)**3 for P in (.02, .04)]
print('G_6 remainder/P^4 at P=.02,.04: %.5f %.5f; difference/ln 2 = %.6f, expected -1/8/(2pi)^3 = %.6f'
      % (h[0] / .02**4, h[1] / .04**4, (h[1] / .04**4 - h[0] / .02**4) / np.log(2), -1 / 8 / (2 * pi)**3))


# 3. sharper gap in d=9: mu1 (L - l1)/2 <= -tan(mu1 l1/2), pi/2 < mu1 l1/2 < pi; intervals of length 1 have L = 1
for y in (.1, .2, .3, .4, .5):
    l1 = 2 * y
    u = pi if l1 == 1 else brentq(lambda u: u * (1 / l1 - 1) + np.tan(u), pi / 2 + 1e-9, pi - 1e-9)
    mu1 = pi if y < .5 else 2 * pi
    print('interval y=%.1f: mu1 = %.3f, new bound %.3f, STRETCH bound %.3f' % (y, mu1, 2 * u / l1, pi * (1 + 1 / l1)))


# 4. Cohn-Elkies: density of offsets nu' <= A_k / l1^k; f = sum a_j L_j(2 pi x^2) exp(-pi x^2), hat f has (-1)^j a_j
def lp(k, n, r):
    x = np.linspace(0, 6, 3001)
    lag = np.array([eval_genlaguerre(j, k / 2 - 1, 2 * pi * x * x) / eval_genlaguerre(j, k / 2 - 1, 0) for j in range(n)]).T
    lag /= abs(lag).max(1, keepdims=True)
    sg = (-1.)**np.arange(n)
    s = linprog(np.ones(n), A_ub=np.vstack([lag[x >= r - 1e-9], -lag * sg]), b_ub=np.zeros((x >= r - 1e-9).sum() + len(x)),
                A_eq=[sg], b_eq=[1], bounds=[(None, None)] * n, method='highs', options={'primal_feasibility_tolerance': 1e-10, 'dual_feasibility_tolerance': 1e-10})
    return s.fun * r**k if s.status == 0 else np.inf


for k in (1, 2, 6):
    A = min(lp(k, 12, r) for r in np.linspace(.9, 1.6, 15))
    d = 10 - k
    print('k=%d: A = %.4f, density %.4f; kappa^2 <= %.3g g^4 alpha\'^%d / (alpha\'^%d m1^%d)' % (
        k, A, A * pi**(k / 2) / gamma(k / 2 + 1) / 2**k,
        A * (4 * pi**2)**k / (2**10 * pi**7) / (2 * pi)**k, k - 2, k, k))
