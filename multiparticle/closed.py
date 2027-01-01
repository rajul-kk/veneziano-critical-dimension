"""Check of Theorems 31 and 32: pairing for permutation-symmetric (closed-string type) amplitudes. Usage: python closed.py"""
import random
from fractions import Fraction as F
from itertools import product

import numpy as np
import sympy as sp

P = 2147483629  # prime; products of two residues fit in int64
k, b, H, D, E, W, x, N, al = sp.symbols("k b H D E W x N alpha")


def others(k, y12, y23, y34, y45, y51):
    """Y13, Y24, Y35, Y14, Y25 from the cyclic five; k = -m^2."""
    return k + y45 - y12 - y23, k + y51 - y23 - y34, k + y12 - y34 - y45, k + y23 - y45 - y51, k + y34 - y51 - y12


def variables(k, *y):
    """(p1-p2).p3, (p4-p5).p3 and (p1-p2).(p4-p5), each times 2, for the tree (12)(45)3."""
    y13, y24, y35, y14, y25 = others(k, *y)
    return y13 - y[1], y[2] - y35, y14 - y[4] - y24 + y25


def solutions(masses, kappa, by_index):
    """Dimension mod P of the five-point residues that pair, are permutation symmetric and have rank <= 2 * level."""
    top = len(masses)
    mod = lambda f: f.numerator * pow(f.denominator, -1, P) % P
    mu, kap, column = [mod(m) for m in masses], mod(kappa), {}

    def terms(a, h):
        for q in range(2 * h + 1):
            yield from ((i, j, q) for i in range(q % 2, 2 * a - q + 1, 2) for j in range(q % 2, 2 * h - q + 1, 2))

    def row(a, h, point):
        if a < h:
            a, h, point = h, a, (point[1], point[0], point[2])
        powers = [[pow(int(v % P), n, P) for n in range(2 * a + 1)] for v in point]
        out = [0] * len(column)
        for i, j, q in terms(a, h):
            c = column[a, h, min((i, j, q), (j, i, q)) if a == h else (i, j, q)]
            out[c] = (out[c] + powers[0][i] * powers[1][j] % P * powers[2][q]) % P
        return np.array(out, dtype=np.int64)

    for a in range(top):
        for h in range(a + 1):
            for i, j, q in terms(a, h):
                column.setdefault((a, h, min((i, j, q), (j, i, q)) if a == h else (i, j, q)), len(column))
    rows = []
    for a, d, h in product(range(top), repeat=3):
        if a <= d and (a + d >= h if by_index else masses[a] + masses[d] >= masses[h]):
            for _ in range((h + 1) * (2 * h + 3) + 4):
                y12, y23, y45, y34, y51 = -mu[a], -mu[d], -mu[h], random.randrange(P), random.randrange(P)
                y13, y24, y35, y14, y25 = others(kap, y12, y23, y34, y45, y51)
                after = y12 - y13, y14 - y51, y24 - y25 - y34 + y35  # tree (23)(45)1
                rows.append((row(a, h, variables(kap, y12, y23, y34, y45, y51)) - row(d, h, after)) % P)
    m, rank = np.array(rows), 0
    for j in range(m.shape[1]):
        hit = np.nonzero(m[rank:, j])[0]
        if len(hit):
            m[[rank, rank + hit[0]]] = m[[rank + hit[0], rank]]
            m[rank] = m[rank] * pow(int(m[rank, j]), -1, P) % P
            below = rank + 1 + np.nonzero(m[rank + 1:, j])[0]
            m[below] = (m[below] - m[below, j][:, None] * m[rank] % P) % P
            rank += 1
    return m.shape[1] - rank


def g(n, y):
    """Four-point residue at level n of the integral over R^(2k), at A(phi phi phi) = 1."""
    return sp.rf(1 - y, n) * sp.rf(k - y, n) / (sp.factorial(n) * sp.rf(k, n))


def value(d, w, h, e):
    """Five-point residue of the same integral on the tree (12)(34)5 at levels 1 and w, with Y23 = -d, Y45 = -h, Y51 = -e."""
    y13, y24, _, y14, _ = others(k, -1, -d, -w, -h, -e)
    a13, a14, power = y13 - k, y14 - k, y14 + y24 - 2 * k
    mean = lambda n, s: sp.rf(-s, n) * sp.rf(1 - k - s, n) / (sp.factorial(n) * sp.rf(k, n)) if n >= 0 else 0
    p, q, r = mean(w, power), mean(w, power - 1), mean(w - 1, power - 1)
    return (1 - 1 / k) * (a13 * p + a14 * q) + (a13**2 * p + a14**2 * q + a13 * a14 * (p + q - r)) / k


def level_two():
    """With R_12 unknown and mu_2 = H free, the equations contain b (H - 1)(H - 2) = 0."""
    c = sp.symbols("c0:10")
    g1 = lambda y: 1 + b * y * (y - k - 1)
    r11 = lambda d, h, e: 1 + b * ((value(d, 1, h, e) - 1) * k)

    def r12(*y):
        u, v, z = variables(k, *y)
        even = lambda s: s[0] + s[1] * v**2 + s[2] * v**4
        return even(c[:3]) + even(c[3:6]) * u**2 + u * z * v * (c[6] + c[7] * v**2) + z**2 * (c[8] + c[9] * v**2)

    at = lambda d, w, e: r12(-1, -d, -w, -H, -e)
    system = sp.Poly(sp.expand(at(D, 0, E) - g1(-E)), D, E).coeffs()  # Y34 = 0
    system += sp.Poly(sp.together(sp.expand(at(D, 1, E) - r11(D, H, E))), D, E).coeffs()  # Y34 = -1
    known = sp.solve(system, c, dict=True)[0]
    y = -1, -1, W, -H, E
    _, _, y35, y14, _ = others(k, *y)
    swap = sp.together((r12(*y) - r12(-1, -1, y14, -H, y35)).subs(known))  # (12) -> (23), both at level 1
    return [sp.factor(t) for t in sp.Poly(sp.numer(swap), W, E).coeffs()]


def main():
    random.seed(1)
    coon = lambda q: [sum((q**i for i in range(n)), F(0)) for n in range(4)]
    whole = [F(i) for i in range(5)]
    bad = [coon(F(1, 2)), coon(F(3, 4)), coon(F(2)), [F(0), F(1), F(5, 2), F(4)], [F(0), F(1), F(4), F(9)], whole[:3] + [F(5, 2)],
           whole[:3] + [F(7, 2)], whole[:4] + [F(7, 2)], whole[:4] + [F(9, 2)]]
    for kappa in (F(1), F(1, 2), F(2, 7)):
        for rule in (True, False):
            assert solutions(whole, kappa, rule) == 2
            assert all(solutions(m, kappa, rule) == 1 for m in bad)
        print("kappa", kappa, ": integer levels 2 solutions,", len(bad), "other lists only the constant, both rules", flush=True)

    conditions = level_two()
    assert any(sp.simplify(t / (b * (H - 1) * (H - 2))).is_number for t in conditions)
    print("level 2: b (mu_2 - 1)(mu_2 - 2) = 0")

    zero = lambda t: sp.simplify(t) == 0
    third = sp.factor(value(2, 1, 2 + x, -(x + k)) - g(2, -x))
    assert zero(third - x * (x - 1) * (k + 2) * (k + x + 2) * (k + x + 3) / (2 * k**2 * (k + 1))), third
    q = []
    for w in (2, 3):
        t = sp.factor(value(D, w, D + x, 0) - g(w, -D))
        q.append(sp.numer(sp.cancel(t / (x * (x - 1)))))
    common = sp.factor(sp.resultant(*q, k))
    print("levels >= 4: resultant", common)
    assert zero(common.subs(x, sp.Rational(1, 2))) and all(f.subs(x, 1) != 0 for f, _ in sp.factor_list(common)[1])
    half = sp.gcd(*(sp.Poly(t.subs(x, sp.Rational(1, 2)), k) for t in q))
    print("at gap 1/2 the common factor in kappa is", half.as_expr())
    assert half.eval(sp.Rational(1, 2)) == 0
    gap = value(D, 1, D + x, -(x + k)).subs({x: sp.Rational(1, 2), k: sp.Rational(1, 2)})
    print("kappa = gap = 1/2: residue", sp.expand(gap), "but it must equal 2 d + 1")
    assert zero(gap + 2 * D + 1)

    mean = lambda s: s + 2 * s * (s - 1) / N  # theorem 32: the state ((12)_1 3) at level 1, alpha = 2 p1.p3, M^2 = 1 - N/2
    c1, c12, c2, mass = mean(al + 1), mean(al) + 2 * al / N, mean(al), 1 - N / 2
    p12, p13 = -(mass + N) / 2, al / 2
    p23 = -(mass + 3 * N / 2) / 2 - p12 - p13
    l1, l2 = N / 2 + p12 + p13, p12 + N / 2 + p23
    t00 = (l1**2 * c1 + 2 * l1 * l2 * c12 + l2**2 * c2) / mass
    trace = N / 2 * (c1 + c2) + 2 * p12 * c12 + t00
    assert zero(l1 * c1 + l2 * c12 + mass / 2 * c1) and zero(l1 * c12 + l2 * c2 + mass / 2 * c2)  # P^mu T_mu nu = -(M^2/2) V_nu
    assert zero(t00.subs(al, -1)) and zero(trace.subs(al, -1) - 2 * (N - 1) / N) and zero((trace - 5 * t00).subs(N, 1))
    print("six points, level 1: T_00 =", sp.factor(t00), ", trace =", sp.factor(trace))
    print("pass")


if __name__ == "__main__":
    main()
