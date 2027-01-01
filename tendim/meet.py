"""Checks for MEET.md, exact: python -B -X utf8 meet.py"""
from fractions import Fraction as Fr
from itertools import combinations, product
from math import comb, factorial

M = 12  # series in q^(1/2), up to q^(M/2)


def mul(a, b):
    c = [Fr(0)] * (M + 1)
    for i, x in enumerate(a):
        if x:
            for j in range(M + 1 - i):
                c[i + j] += x * b[j]
    return c


def power(a, n):
    r = [Fr(1)] + [Fr(0)] * M
    for _ in range(n):
        r = mul(r, a)
    return r


def add(*terms):
    return [sum((c * s[i] for c, s in terms), Fr(0)) for i in range(M + 1)]


def eisenstein(k, c):
    s = [Fr(1)] + [Fr(0)] * M
    for n in range(1, M // 2 + 1):
        s[2 * n] = Fr(c * sum(d ** (k - 1) for d in range(1, n + 1) if n % d == 0))
    return s


def log_theta(a, r):
    """r-th derivative at y = 0 of log theta_a, with a charge Q weighted by exp(Q y)."""
    s = [Fr(0)] * (M + 1)
    if a == 2:
        s[0] = {2: Fr(1, 4), 4: Fr(-1, 8)}[r]
    for m in range(1, M + 1):
        for h in range(2 if a == 2 else 1, M // m + 1, 2):
            s[h * m] += 2 * m ** (r - 1) * (-1 if a == 4 else (-1) ** (m - 1))
    return s


# 1. Loop of a charged multiplet: 2 sum cosh 2x_j - 8 prod cosh x_j begins with sum x^4 - 2 sum x_i^2 x_j^2.
for x in product(range(3), repeat=4):
    two = Fr(4 * sum(v * v for v in x)) - 8 * Fr(sum(v * v for v in x), 2)
    four = Fr(4, 3) * sum(v ** 4 for v in x) - 8 * (Fr(sum(v ** 4 for v in x), 24) + Fr(sum(v * v * w * w for v, w in combinations(x, 2)), 4))
    assert two == 0 and four == sum(v ** 4 for v in x) - 2 * sum(v * v * w * w for v, w in combinations(x, 2))
print('a charged multiplet gives tau(F) = F^4 - (F^2)^2/4, the Born-Infeld combination')

# 2. The averaged equation: D16 gives a single trace, E8 + E8 only products of traces.
for y in ([Fr(1), 2, 3, -1] + [0] * 12, [Fr(i % 5) for i in range(16)]):
    six = sum((a + b) ** 6 + (a - b) ** 6 for a, b in combinations(y, 2))
    assert 2 * six == 60 * sum(v ** 4 for v in y) * sum(v * v for v in y)
print('D16: sum over all roots (q.y)^6 = 60 p2 p4, so F ~ p4, a single trace; E8 + E8: t1^3 + t2^3 = (t1 + t2)(t1^2 - t1 t2 + t2^2), no single trace')

# 3. The solution for L = II, D16 cusp: coefficients of p4 and p2^2 integrated over the fundamental domain.
E2 = eisenstein(2, -24)
t2 = [Fr(0)] * (M + 1)  # theta_2 / q^(1/8)
t3, t4 = [Fr(1)] + [Fr(0)] * M, [Fr(1)] + [Fr(0)] * M
for n in range(M + 1):
    if n * (n + 1) <= M:
        t2[n * (n + 1)] += 2
    if 0 < n * n <= M:
        t3[n * n] += 2
        t4[n * n] += 2 * (-1) ** n
theta16 = {2: [Fr(0)] * 4 + power(t2, 16)[:M - 3], 3: power(t3, 16), 4: power(t4, 16)}
inv24 = [Fr(1)] + [Fr(0)] * M  # Delta^-1 = q^-1 prod (1 - q^n)^-24
for n in range(1, M // 2 + 1):
    inv24 = mul(inv24, [Fr(comb(23 + i // (2 * n), 23)) if i % (2 * n) == 0 else Fr(0) for i in range(M + 1)])


def constant(s):
    return mul(s, inv24)[2]


half = [(Fr(1, 2), a) for a in (2, 3, 4)]
single = add(*[(c, mul(theta16[a], log_theta(a, 4))) for c, a in half])
assert single[0] == 0
p4 = constant(single)
h = {a: add((Fr(1), log_theta(a, 2)), (Fr(-1, 12), E2)) for a in (2, 3, 4)}
# (Q.y)^4 has 3 p2^2 v^2 with v = E2hat/12 + h; the integral of E2hat^r Phi is (pi/3) const(E2^(r+1) Phi)/(r + 1).
parts = [add(*[(c * 3 * comb(2, r) * Fr(1, 12) ** r, mul(theta16[a], power(h[a], 2 - r))) for c, a in half]) for r in range(3)]
double = sum(constant(mul(power(E2, r + 1), parts[r])) / (r + 1) for r in range(3))
print('integral in units of pi/3: p4 coefficient', p4, ', p2^2 coefficient', double)
assert p4 == 48 and double == 0

# 4. The meeting number, in units of g^6/(pi^5 kappa^2). y = g f / sqrt 2 for tr T^2 = 1.
# Gravity side: 1/(2 pi a (4 pi)^5) * (pi/3) * 48 * (g^4/4), with the BPS unit 1/a = g^2/(4 kappa^2).
gravity = Fr(1, 2 * 4 ** 5) * Fr(p4, 3) * Fr(1, 4) * Fr(1, 4)
# Gluon side: (1/g^2) (2 pi alpha')^2/8 * 2 (g/sqrt 2)^4 = g^2 pi^2 alpha'^2/4, with kappa^2 alpha'^2/g^4 = 1/(2^9 pi^7).
gluon = Fr(1, 4) * Fr(1, 2 ** 9)
print('F^4 coefficient, gravity side %s, gluon side %s' % (gravity, gluon))
assert gravity == gluon == Fr(1, 2 ** 11)
print('conversely the trees and the gravity side give kappa^2 alpha\'^2/g^4 = %s / pi^7' % (gravity / Fr(1, 4)))
