"""Check of Theorems 24 and 25: residue pairing (arXiv:2610.01101) and the crossed channel. Usage: python pairing.py"""
from fractions import Fraction
from itertools import product

import sympy as sp


def rho(a, x, r):
    """Four-point residue (1-x+r)_a/(1+r)_a."""
    out = Fraction(1)
    for k in range(a):
        out *= (1 - x + r + k) / (1 + r + k)
    return out


def equations(L, r, gap=None):
    """Pairing at levels <= L; row i holds channels (13,14), (14,24), (24,25), (25,35), (35,13) in turn.

    With gap set, only the loci of one constant c = -K with K >= gap are used.
    """
    index = {}
    for i, a, b in product(range(5), range(1, L + 1), range(1, L + 1)):
        for e in product(range(a + 1), range(b + 1), range(min(a, b) + 1)):
            if e[0] + e[2] <= a and e[1] + e[2] <= b:
                index[i, a, b, e] = len(index)

    def residue(i, a, b, p, q, c):
        """The residue as (coefficients of the unknowns, known part); a zero level is fixed by factorisation."""
        if a == 0 or b == 0:
            return {}, rho(b, q, r) if a == 0 else rho(a, p, r)
        return {n: p ** e[0] * q ** e[1] * c ** e[2] for (j, s, t, e), n in index.items() if (j, s, t) == (i, a, b)}, 0

    rows = []
    for i, a, h, d in product(range(5), range(L + 1), range(L + 1), range(L + 1)):
        # Names for i = 0: channel 13 at level a flips to 24 at level d, with 14 at level h; u = X25, v = X35.
        # Both sides have degree <= h in (u, v), so L + 1 points per variable decide a polynomial identity.
        grid = list(product(range(L + 1), repeat=2)) if a + d >= h + (gap or 0) else []
        if gap is None:
            grid += [(u, u + d - k) for u in range(L + 1) for k in range(a + d + 1)]
        for u, v in grid:
            x, kx = residue(i, a, h, Fraction(-d), v, -d + v - u)
            y, ky = residue((i + 1) % 5, h, d, u, Fraction(-a), u - a - v)
            row = dict(x)
            for n, c in y.items():
                row[n] = row.get(n, 0) - c
            rows.append((row, ky - kx))
    return len(index), rows


def solve(L, r, gap=None):
    """Return the number of free parameters, or None if the equations contradict each other."""
    n, rows = equations(L, r, gap)
    pivots = {}
    for row, rhs in rows:
        row = {j: Fraction(c) for j, c in row.items() if c}
        while row:
            j = min(row)
            if j not in pivots:
                pivots[j] = {k: c / row[j] for k, c in row.items()}, rhs / row[j]
                break
            c, (prow, prhs) = row[j], pivots[j]
            rhs -= c * prhs
            for k, v in prow.items():
                row[k] = row.get(k, 0) - c * v
                if not row[k]:
                    del row[k]
        else:
            if rhs:
                return None
    return n - len(pivots)


def contour_defects(phi, u, top=4):
    """Pairing failures of the integral of u^(X-1) (1-u)^(Y-1) phi(u), each checked against the residue at infinity."""
    w, out = sp.Symbol("w"), {}
    for a, d in product(range(top + 1), repeat=2):
        form = sp.factor(phi / (u ** (a + 1) * (1 - u) ** (d + 1)))
        defect = sp.expand(sp.residue(form, u, 0) + sp.residue(form, u, 1))
        assert sp.expand(defect - sp.residue(sp.together(form.subs(u, 1 / w) / w**2), w, 0)) == 0
        if defect:
            out[a, d] = defect
    return out


def main():
    """Four-point pairing for every r, then five-point pairing at levels <= 1 and <= 2."""
    values = [Fraction(0), Fraction(1, 3), Fraction(1, 2), Fraction(1), Fraction(-1, 4)]
    for r in values:
        assert all(rho(a, Fraction(a - k), r) == rho(k - a, Fraction(-a), r) for k in range(9) for a in range(k + 1))
        one, two = solve(1, r), solve(2, r)
        print(f"r = {r}: four points paired; five points free parameters, levels <= 1: {one}, levels <= 2: {two}", flush=True)
        assert one is not None and (two is None) == (r != 0)
    half = Fraction(1, 2)
    kept = [solve(L, half, 0) for L in (1, 2)], [solve(L, half, 1) for L in (1, 2, 3, 4)]
    print("r = 1/2, free parameters: K >= 0, levels <= 1, 2:", kept[0], " K >= 1, levels <= 1, 2, 3, 4:", kept[1])
    assert kept[0][1] is None and None not in kept[1][:3] and kept[1][3] is None
    u, x, y = sp.symbols("u x y")
    assert contour_defects(sp.Integer(1), u) == {}
    sat = contour_defects(1 + x * u * (1 - u), u)
    five = contour_defects(x + y * u, u)
    print("satellite failures", sat, " five-point string, common level 1:", five)
    assert set(sat) == {(0, 1), (1, 0)} and set(five) == {(0, 0)}
    print("pass")


if __name__ == "__main__":
    main()
