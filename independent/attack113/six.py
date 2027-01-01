"""Lemma L at n=6 (three w integrals) as finite Beta sums, continued exponents, near arg z = pi; slot next to the pair; slot between i and i+1. Usage: python -X utf8 six.py"""
import mpmath as mp
from itertools import product
mp.mp.dps = 80
m = mp.mpf
B = lambda x, y: mp.gammaprod([x, y], [x + y])
bi = mp.binomial


def I(S, a, k12, k23, k13):
    """int prod x_r^(S_r-1)(1-x_r)^a_r (1-x1x2)^k12 (1-x2x3)^k23 (1-x1x2x3)^k13, k integer >= 0"""
    t = [[B(S[r] + j, a[r] + 1) for j in range(k12 + k23 + k13 + 1)] for r in range(3)]
    return mp.fsum((-1) ** (i + j + l) * bi(k12, i) * bi(k23, j) * bi(k13, l) * t[0][i + l] * t[1][i + j + l] * t[2][j + l]
                   for i, j, l in product(range(k12 + 1), range(k23 + 1), range(k13 + 1)))


def z(r, deg): return r * mp.expjpi(m(deg) / 180)


def slope(f, deg, r1=1000, r2=8000):
    return -mp.log(abs(f(z(r2, deg)) / f(z(r1, deg)))) / mp.log(m(r2) / r1)


C, K, D = [m('.7'), m('1.9'), m('.4')], [m('.31'), m('-.42'), m('1.13')], [m('.5'), m('.2'), m('.9')]
S = lambda x: [C[r] * x + K[r] + D[r] / x for r in range(3)]
print('A. R, six points: fitted power against Lambda, z -> infinity and z -> 0')
for a, k in (([m('.3'), m('.6'), m('.45')], (1, 1, 3)), ([m('-2.4'), m('.6'), m('-1.7')], (3, 1, 5)), ([m('.3'), m('-5.35'), m('.8')], (1, 3, 3))):
    L = 3 + sum(a) + sum(k)
    f = lambda x: I(S(x), a, *k)
    g = lambda x: I(S(1 / x), a, *k)
    print(mp.nstr(L, 5), [mp.nstr(slope(f, d), 6) for d in (0, 90, 150, 170, 177)], [mp.nstr(slope(g, d), 6) for d in (0, 170)])
print('B. leg 1 next to the pair, six points (S1 fixed, also negative): power against Lambda, Lambda1')
for s1 in (m('.37'), m('-2.63')):
    for a, k in (([m('.3'), m('.6'), m('.45')], (1, 1, 2)), ([m('-6.4'), m('.6'), m('1.45')], (1, 3, 2)), ([m('-4.4'), m('.6'), m('.45')], (0, 3, 0))):
        L = 3 + sum(a) + sum(k); L1 = 2 + a[1] + a[2] + k[1]
        f = lambda x: I([s1] + S(x)[1:], a, *k)
        print(mp.nstr(s1, 4), 'L', mp.nstr(L, 5), 'L1', mp.nstr(L1, 5), [mp.nstr(slope(f, d), 6) for d in (0, 90, 150, 175)])
print('C. order between the poles near the negative axis, log|I|/|z|')
for r in (50, 200, 800):
    x = z(r, 180) + mp.mpc(0, '.3')
    print(r, mp.nstr(mp.log(abs(I(S(x), [m('-2.4'), m('.6'), m('-1.7')], 3, 1, 5))) / r, 5))
print('D. five points, leg 1 between i and i+1: direct integral against the string relation')
s1, be, s = m('.37') - 1, m('-7.21'), m('2.6')          # s_1,i+1 ; s_1,b2 ; s_b1b2 ; s_1b1 = k integer
k = 3
def J(Sy):      # leg 1 at -v
    return mp.fsum(bi(k, j) * B(s1 + j + 1, -be - s1 - j - 1) * B(Sy + k - j, s + 1) for j in range(k + 1))
# total over u in (0,1) with (y-u)^k, slots 2 and 3 together (k integer: relative phase (-1)^k absorbed in the sign of (y-u)^k)
def A23(Sy): return mp.fsum(bi(k, j) * (-1) ** j * B(s1 + j + 1, be + 1) * B(Sy + k - j, s + 1) for j in range(k + 1))
def A4(Sy):     # u > 1
    return mp.fsum(bi(k, j) * (-1) ** j * B(-be - s1 - j - 1, be + 1) * B(Sy + k - j, s + 1) for j in range(k + 1))
e = mp.expjpi
for d in (0, 90, 170):
    y = lambda x: m('1.3') * x + m('.2') + m('.4') / x
    q = y(z(500, d))
    w = e(s1) * J(q) + A23(q) + e(-be) * A4(q)
    print(d, 'relation', mp.nstr(abs(w) / abs(J(q)), 3), 'power', mp.nstr(slope(lambda x: J(y(x)), d), 6), 'Lambda1', mp.nstr(1 + s, 4))
