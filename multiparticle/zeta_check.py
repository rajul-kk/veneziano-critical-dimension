"""Checks the claims of ZETA.md at four points. Usage: python zeta_check.py"""
import sympy as sp
import mpmath as mp

x, s = sp.symbols('x s')
mp.mp.dps = 40


def semigroup(gens, top=60):
    """Elements up to top of the additive semigroup made from gens."""
    T = set()
    for n in range(1, top + 1):
        if n in gens or any(n - g in T for g in gens):
            T.add(n)
    return T


def F(T, a, b, closed, top=60):
    """String F with the levels outside T removed, by the finite product."""
    S = [n for n in range(1, top + 1) if n not in T]
    c = -a - b
    if closed:
        r = mp.gammaprod([1 + a, 1 + b, 1 + c], [1 - a, 1 - b, 1 - c])
        for n in S:
            r *= (n + a) * (n + b) * (n + c) / ((n - a) * (n - b) * (n - c))
    else:
        r = mp.gammaprod([1 + a, 1 + b], [1 + a + b])
        for n in S:
            r *= mp.mpf((n + a) * (n + b)) / (n * (n + a + b))
    return r


def predicted(T, M, closed):
    """Stripped residue at level M from the Apery set, as a polynomial in x = cos(angle)."""
    t = sp.Rational(M, 2) * (1 - x)
    r = sp.Integer(1)
    for a in sorted(T):
        if a != M and a - M not in T:
            r *= (a - t) * (a - M + t) if closed else (a - M + t)
    return sp.expand(r)


eps = mp.mpf(10) ** -18
for gens in ([1], [2, 3], [2, 5], [3, 4, 5], [3, 5], [4, 6, 9]):
    T = semigroup(gens)
    for closed in (True, False):
        for M in sorted(T)[:4]:
            P = predicted(T, M, closed)
            ratios = []
            for xx in (0.13, -0.41, 0.77):
                t = mp.mpf(M) / 2 * (1 - mp.mpf(xx))
                strip = t * (M - t) if closed else t
                res = eps * F(T, -M + eps, t, closed) / strip
                ratios.append(res / mp.mpf(sp.N(P.subs(x, sp.Float(xx, 40)), 40)))
            assert max(abs(r / ratios[0] - 1) for r in ratios) < 1e-12, (gens, closed, M)
            deg = sp.degree(P, x) if P.has(x) else 0
            assert deg == (2 if closed else 1) * (M - 1)
        M = min(T)
        P = sp.Poly(predicted(T, M, closed), x)
        bad = abs(P.eval(0 if closed else -1)) > abs(P.eval(1))
        assert bad == (M > 1)
print('semigroups: residues are the Apery polynomials, degrees as in the string, positivity fails unless T = N')

# a set that is not closed under addition has a pole left in its residue: remove level 2 only
T = set(range(1, 61)) - {2}
v = [abs(eps * F(T, -1 + eps, -1 + d, True)) for d in (mp.mpf('1e-3'), mp.mpf('1e-6'))]
assert v[1] / v[0] > 100
print('T = N without 2: the residue at level 1 has a pole at t = -1')

# periodic change of the odd zeta values
c = mp.mpf('0.01')
delta = lambda k: -(-1) ** ((k - 1) // 2) * c * (2 * mp.pi) ** k / mp.factorial(k - 1)
a, b = mp.mpf('0.31'), mp.mpf('0.17')
L = -sum(delta(k) / k * (a ** k + b ** k - (a + b) ** k) for k in range(3, 90, 2))
assert abs(L + 4 * c * mp.sinpi(a) * mp.sinpi(b) * mp.sinpi(-a - b)) < 1e-30
logF = sum((-1) ** k * mp.zeta(k) / k * (a ** k + b ** k - (a + b) ** k) for k in range(2, 400))
assert abs(logF - mp.log(mp.gammaprod([1 + a, 1 + b], [1 + a + b]))) < 1e-30
print('periodic family: zeta(k) + delta_k gives the factor exp(-4c sin sin sin)')

# change of zeta(3) alone: residue at level n is multiplied by exp(delta n^3 (1-x^2)/4)
d, n = sp.symbols('d n')
t = n * (1 - x) / 2
assert sp.simplify(-d * (-n) * t * (n - t) - d * n ** 3 * (1 - x ** 2) / 4) == 0
print('zeta(3) alone: exponential residues, so infinite spin')
