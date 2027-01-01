"""Independent checks behind report.md. Usage: python -B attack_check.py"""
import mpmath as mp

mp.mp.dps = 25


def semigroup(gens, top=80):
    """Elements up to top of the additive semigroup made from gens."""
    T = set()
    for n in range(1, top + 1):
        if n in gens or any(n - g in T for g in gens):
            T.add(n)
    return T


def coefs(f, jmax, al=mp.mpf(1) / 2):
    """Unnormalised Gegenbauer coefficients of f (D = 4 for al = 1/2)."""
    return [mp.quad(lambda x: (1 - x * x) ** (al - .5) * mp.gegenbauer(j, al, x) * f(x), [-1, 0, 1]) for j in range(jmax + 1)]


# c_k = sum over T of m^-k
g, a, b = mp.mpf('.7'), mp.mpf('.21'), mp.mpf('-.13')
S = set(range(1, 81)) - semigroup([4, 6, 9])
G = lambda x: mp.gamma(1 + x / g) * mp.fprod(1 + x / (g * n) for n in S)
c = lambda k: g ** -k * (mp.zeta(k) - sum(mp.mpf(n) ** -k for n in S))
op = sum((-1) ** k * c(k) / k * (a ** k + b ** k - (a + b) ** k) for k in range(2, 140))
cl = -sum(2 * c(k) / k * (a ** k + b ** k - (a + b) ** k) for k in range(3, 140, 2))
assert abs(mp.log(G(a) * G(b) / G(a + b)) - op) < 1e-20
assert abs(mp.log(G(a) * G(b) * G(-a - b) / (G(-a) * G(-b) * G(a + b))) - cl) < 1e-20

# positivity fails at the three lowest levels of these semigroups (D = 4)
for gens in ([2, 3], [3, 4, 5], [2, 5]):
    T = semigroup(gens)
    for M in sorted(T)[:3]:
        A = [q for q in T if q != M and q - M not in T]
        for closed in (0, 1):
            h = mp.mpf(M) / 2
            f = lambda x: mp.fprod((q - h) ** 2 - (h * x) ** 2 if closed else q - h - h * x for q in A)
            assert min(coefs(f, (1 + closed) * (M - 1))) < -1e-12

# T = {a0, a0+1, ...}: F is the q -> 1 amplitude of 2210.12163 with delta = alpha = a0
for a0 in (2, 3, 5):
    H = lambda x: mp.gamma(1 + x) * mp.fprod(1 + x / n for n in range(1, a0))
    known = mp.gamma(a0 + a) * mp.gamma(a0 + b) / (mp.gamma(a0) * mp.gamma(a0 + a + b))
    assert abs(H(a) * H(b) / H(a + b) - known) < 1e-20

# mean of two strings with level spacings 1 and sqrt 2: all D = 4 coefficients >= 0 at the first levels
V = lambda s, t, sp: mp.gamma(1 + s / sp) * mp.gamma(1 + t / sp) / mp.gamma(1 + (s + t) / sp)
e, r2 = mp.mpf(10) ** -14, mp.sqrt(2)
for m, spin in ((1, 0), (r2, 0), (2, 1), (2 * r2, 1), (3, 2), (3 * r2, 2), (4, 3)):
    res = lambda x: -e * (V(-m + e, m * (1 - x) / 2, 1) + V(-m + e, m * (1 - x) / 2, r2)) / 2 / (-m * m * (1 - x) / 2)
    cs = coefs(res, spin + 2)
    assert min(cs) > -1e-10 and max(map(abs, cs[spin + 1:])) < 1e-10, (m, cs)
print('all checks passed')
