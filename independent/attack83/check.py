"""Checks for report.md: meromorphic counterexample, weight positivity, step 5, trajectory algebra. Usage: python -B -X utf8 check.py (seconds)"""
import numpy as np
from scipy.integrate import quad
from scipy.special import dawsn, eval_legendre, ive, j0

leg = np.polynomial.legendre.leggauss
x, w = leg(4000)
trap = np.trapezoid

# 1. Weight of step 3 at large t'/lambda^2 and large l: b = 2l/sqrt(t'), in units of 1/lambda
p, wp = (x + 1) / 2, w / 2
W = p * (1 - p) ** 7 * (1 + 7 * p)
for R in (30., 1e3, 1e4):
    ls = np.unique(np.geomspace(1, 60 * np.sqrt(R), 150).astype(int))
    v = np.array([(wp * W * (1 - p * p / (2 * R)) / (1 - p * p / R) ** 2 * eval_legendre(l, 1 - 2 * p * p / R)).sum() for l in ls])
    print("weight, t'/lam^2=%g: min over l %.2e, min of b^5 x average for b > 5: %.3f" % (R, v.min(), (v * (2 * ls / np.sqrt(R)) ** 5)[2 * ls / np.sqrt(R) > 5].min()))

# 2. Counterexample O_u(P) = [sin(uP)/P - 2a] exp(-a u P^2), u = ln t' >= u0 (k = 1)
a = 1.
z = .5 * np.sqrt(np.arange(3.42, 400, .01) / a)
print('2 z Dawson(z) >= 1 from u/a = 3.42 on: min = %.6f' % (2 * z * dawsn(z)).min())
th, wt = (x + 1) * np.pi / 4, w * np.pi / 4
def ring(u, b):
    r = u * np.sin(th)
    s = (wt * r / (2 * a * u) * np.exp(-(r - b) ** 2 / (4 * a * u)) * ive(0, r * b / (2 * a * u))).sum() / (2 * np.pi)
    return s, np.exp(-b * b / (4 * a * u)) / (2 * np.pi * u)
print('density O_u(b)*u: min %.2e' % min(u * np.subtract(*ring(u, b)) for u in (3.42, 5, 20, 100) for b in np.linspace(0, 3 * u, 80)))
u, tp = 12., np.exp(12.)                                   # real partial waves at finite t'
l = np.arange(0, 9000)
b = (2 * l + 1) / np.sqrt(tp)
rho = np.array([np.subtract(*ring(u, q)) for q in b[::20]])
rho = np.interp(b, b[::20], rho)
for P in (.1, .5):
    S = (2 * np.pi * b * 2 / np.sqrt(tp) * rho * eval_legendre(l, 1 - 2 * P * P / tp)).sum()
    print("Legendre sum at t'=e^12, P=%.1f: %.5f, formula %.5f" % (P, S, (np.sin(u * P) / P - 2 * a) * np.exp(-a * u * P * P)))
u0 = 4.
for P in (.1, .03, .01):
    us = np.linspace(u0, 40 / (a * P * P), 2000001)
    O = trap((np.sin(us * P) / P - 2 * a) * np.exp(-a * us * P * P), us)
    T = a * np.exp(-a * u0 * P * P) / (a * P * P)
    print('P=%.2f: P^2 O = %.5f, images + O = %.4f' % (P, P * P * O, T + O))
for X in (1e-2, 1e-3, 1e-4):                               # averages at x > 0: all positive, as required
    f = lambda q: 1 / ((X + a * q * q) ** 2 + q * q) - 2 * a / (X + a * q * q)
    lp = np.linspace(-20, 0, 400001); q = np.exp(lp)
    A = trap(q * q * (1 - q) ** 7 * (1 + 7 * q) * f(q), lp)
    print('x=%g: average of other states / ln(1/x) = %.4f' % (X, A / np.log(1 / X)))

# 3. Step 5: r(0) = 0 with 2 - alpha = P^4 has an UNbounded average, slope 1/4 in ln(1/x)
lp = np.linspace(-20, 0, 400001); q = np.exp(lp); m = q * q * (1 - q) ** 7 * (1 + 7 * q)
g = [trap(m * q * q / (X + q ** 4), lp) for X in (1e-10, 1e-12)]
print('average of P^2/(x+P^4): slope in ln(1/x) = %.5f' % ((g[1] - g[0]) / np.log(100)))

# 4. Images: heat-kernel sum over a six-torus tends exponentially fast to 1/V, so F_T - k/(P^2 + 2x/alpha') is analytic
n, y = np.arange(-60, 61), .3
for s in (.05, .1, .2, .4):
    print('s=%.2f: V x density - 1 = %.2e' % (s, (np.exp(-(n + y) ** 2 / (4 * s)).sum() / np.sqrt(4 * np.pi * s)) ** 6 - 1))
