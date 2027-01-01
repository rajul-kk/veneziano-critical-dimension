"""Colour factors for GROUP.md. Usage: python -X utf8 group.py"""
import numpy as np
from mpmath import mpf, exp, pi, jtheta, nprod, inf, nstr
from tendim import coefficient


def swap(n):
    """The operator that exchanges the two indices of an n x n matrix."""
    return np.eye(n * n).reshape(n, n, n, n).transpose(1, 0, 2, 3).reshape(n * n, n * n)


def ends(T, n, kind):
    """Generator T on two-index strings: kind 'adj' = N x Nbar, else both ends in the N."""
    one = np.eye(n)
    return np.kron(T, one) + np.kron(one, -T.T if kind == 'adj' else T)


def trace(Ts, n, kind, sign=0):
    """Colour trace of commuting generators over all, symmetric (+1) or antisymmetric (-1) strings."""
    M = np.eye(n * n) if not sign else (np.eye(n * n) + sign * swap(n)) / 2
    for T in Ts:
        M = M @ ends(T, n, kind)
    return np.trace(M).real


def unit(n, i, j):
    m = np.zeros((n, n), complex)
    m[i, j] = 1
    return m


n = 8
a = (unit(n, 0, 1) + unit(n, 1, 0)) / 2
b = (unit(n, 2, 3) + unit(n, 3, 2)) / 2
u = [a, a, b, b]
print('U(N), tr = 1/2:  gluon strings %.3f, antisymmetric + conjugate %.3f, symmetric + conjugate %.3f' % (
    trace(u, n, 'adj'), 2 * trace(u, n, 'two', -1), 2 * trace(u, n, 'two', 1)))
a = 1j * (unit(n, 0, 1) - unit(n, 1, 0)) / 2 ** .5
b = 1j * (unit(n, 2, 3) - unit(n, 3, 2)) / 2 ** .5
o = [a, a, b, b]
print('SO(N), tr = 1:   antisymmetric %.3f, symmetric %.3f' % (trace(o, n, 'two', -1), trace(o, n, 'two', 1)))
unit_bound = trace(u, n, 'adj')
for name, total in (('U(32)', 2 * unit_bound), ('SO(32), USp(32)', 2 * trace(o, n, 'two', -1))):
    print('%s: kappa^2 alpha\'^2 / g^4 = %.1f / (2^11 pi^7); type I textbook 1/(4 (2 pi)^7) = %.1f / (2^11 pi^7)' % (
        name, total / unit_bound, 2 ** 11 / (4 * 2 ** 7)))
print('tr F^6 coefficient at N = 32:', {(g, r): round(coefficient(r, g, 32), 6) for g, r in (
    ('U', 'adj'), ('U', 'anti'), ('U', 'sym'), ('SO', 'anti'), ('SO', 'sym'), ('USp', 'anti'), ('USp', 'sym'))})

t = mpf('.2')
q = exp(-pi * t)
norm = t ** -4 * exp(-pi / t) / (2 * (exp(-pi * t / 12) * nprod(lambda k: 1 - q ** (2 * k), [1, inf])) ** 12)
th = {k: jtheta(k, 0, q) ** 4 for k in (2, 3, 4)}
print("count of states / (t^4 exp(pi/t)) at t = 0.2: v %s, s or c %s, o %s" % tuple(
    nstr(norm * x, 7) for x in (th[3] - th[4], th[2], th[3] + th[4])))

t = mpf('.05')
z = mpf(1) / 2 + 1j * t
q = exp(1j * pi * z)
eta = exp(1j * pi * z / 12) * nprod(lambda k: 1 - exp(2j * pi * k * z), [1, inf])
for name, top in (('v', jtheta(3, 0, q) ** 4 - jtheta(4, 0, q) ** 4), ('s or c', jtheta(2, 0, q) ** 4)):
    print('alternating count / t^4 at t = 0.05:', name, nstr(abs(top / (2 * eta ** 12)) / t ** 4, 7))
