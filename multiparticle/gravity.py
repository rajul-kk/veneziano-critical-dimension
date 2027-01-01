"""Checks of Remark 38: four gravitons and the six-point condition. Usage: python gravity.py"""
import random

import sympy as sp
from mpmath import gamma, mpc, mpf

s, t, x, eps = sp.symbols("s t x epsilon")
u = -s - t


def deformation():
    """1 + eps stu/((1-s)(1-t)(1-u)) inverts under (s,t,u) -> -(s,t,u) only at eps = 0, 2; at 2 it removes level 1."""
    b = 1 + eps * s * t * u / ((1 - s) * (1 - t) * (1 - u))
    odd = sp.numer(sp.together(b * b.subs({s: -s, t: -t}, simultaneous=True) - 1))
    assert sp.expand(odd + eps * (eps - 2) * (s * t * u) ** 2) == 0 or sp.expand(odd - eps * (eps - 2) * (s * t * u) ** 2) == 0
    drop = sp.prod([(1 + v) / (1 - v) for v in (s, t, u)])
    assert sp.simplify(b.subs(eps, 2) - drop) == 0
    n = sp.symbols("n")
    ratio = sp.cancel(b.subs(s, -n))  # against the residue in arXiv:2012.15849, whose leading factor is 1 - eps n/(n+1)
    assert sp.limit(ratio, t, sp.oo) == sp.cancel(1 - eps * n / (n + 1))


def master(E):
    """Residual of the six-point condition, arXiv:2610.02124 eq. (sugra-master), at a random point, relative size."""
    a, b, c = (mpc(random.uniform(-0.4, 0.4), random.uniform(-0.4, 0.4)) for _ in range(3))
    terms = (a - b) * E(a, b) * E(a + b, c), (b + c) * E(b, c) * E(a, b + c), -(a + c) * E(a, c) * E(b, a + c)
    return abs(sum(terms)) / max(map(abs, terms))


def string(p, q):
    out = mpf(1)
    for v in (p, q, -p - q):
        out *= gamma(1 + v) / gamma(1 - v)
    return out


def deformed(e):
    return lambda p, q: string(p, q) * (1 + e * p * q * (-p - q) / ((1 - p) * (1 - q) * (1 + p + q)))


def orders(levels, m, top):
    """Orders of zero at integers t of the residue E(t)E(m-t)/(t(m-t)) at s = -m."""
    e = lambda v: (v in levels) - (-v in levels)
    return {v: e(v) + e(m - v) - (v == 0) - (v == m) for v in range(-top, top + 1)}


def semigroups():
    """Residues are polynomial at every level exactly for additive semigroups, of degree 2m-2 in units of the gcd."""
    top = 60
    for mask in range(2 ** 7):
        levels = {i + 1 for i in range(7) if mask >> i & 1} | set(range(8, 4 * top))
        closed = all(a + b in levels for a in levels for b in levels if a + b < 4 * top)
        found = [orders(levels, m, top) for m in sorted(levels) if m <= 16]
        assert closed == all(min(o.values()) >= 0 for o in found)
        if closed:
            assert all(sum(o.values()) == 2 * m - 2 for m, o in zip(sorted(levels), found))
            first = min(levels)
            zeros = [v for v, k in found[0].items() if k and v > first]
            assert bool(zeros) == (first > 1)  # a zero at t > m_1 is impossible for a positive sum


if __name__ == "__main__":
    random.seed(1)
    deformation()
    semigroups()
    for name, f, holds in (("string", string, True), ("eps=2", deformed(2), True), ("eps=1", deformed(1), False), ("eps=1/2", deformed(0.5), False)):
        r = [float(master(f)) for _ in range(20)]
        print(f"{name:8s} six-point condition, relative residual: {min(r):.1e} .. {max(r):.1e}")
        assert max(r) < 1e-12 if holds else max(r) > 1e-3
    print("all checks pass")
