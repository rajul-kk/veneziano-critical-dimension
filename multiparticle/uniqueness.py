"""Check of Theorem 26: the solutions of residue pairing with the crossing-spin bound. Usage: python uniqueness.py [prime]"""
import random
import sys
from itertools import combinations, product

import numpy as np

HIGH = 2  # largest single level


class Bootstrap:
    """Dihedral-symmetric maximal residues of n points, every level <= HIGH and total level <= top, as unknown polynomials mod the prime p."""

    def __init__(self, n, top, p):
        self.n, self.top, self.p = n, top, p
        self.chords = [(i, j) for i in range(n) for j in range(i + 2, n) if (i, j) != (0, n - 1)]
        self.pos = {c: i for i, c in enumerate(self.chords)}
        self.triangulations = [t for t in combinations(self.chords, n - 3) if not any(map(self.cross, *zip(*combinations(t, 2))))]
        self.perms = [[self.pos[self.key(r * a + s, r * b + s)] for a, b in self.chords] for s in range(n) for r in (1, -1)]
        levels = [m for m in product(range(HIGH + 1), repeat=n - 3) if sum(m) <= top]
        reps = {self.canonical(t, m)[0] for t in self.triangulations for m in levels}
        self.blocks, self.size = {}, 0
        for rep in sorted(reps, key=lambda r: (-sum(m for _, m in r), r)):
            free, monomials = self.monomials(rep)
            self.blocks[rep] = free, monomials, self.size
            self.size += len(monomials)

    def key(self, i, j):
        i, j = i % self.n, j % self.n
        return min(i, j), max(i, j)

    @staticmethod
    def cross(a, b):
        return a[0] < b[0] < a[1] < b[1] or b[0] < a[0] < b[1] < a[1]

    def canonical(self, chords, levels):
        """Smallest image of (triangulation, levels) under the dihedral group, and the group element."""
        return min((tuple(sorted((g[self.pos[c]], m) for c, m in zip(chords, levels))), i) for i, g in enumerate(self.perms))

    def monomials(self, rep):
        """All exponents allowed by the crossing-spin bound."""
        free = [i for i in range(len(self.chords)) if i not in dict(rep)]
        hits = [[self.cross(self.chords[v], self.chords[c]) for c, _ in rep] for v in free]
        out = [((), tuple(m for _, m in rep))]
        for h in hits:
            out = [(e + (d,), tuple(r - d * x for r, x in zip(rest, h))) for e, rest in out
                   for d in range(1 + min(r for r, x in zip(rest, h) if x))]
        return free, np.array([e for e, _ in out], dtype=np.int64)

    def row(self, chords, levels, point):
        """The residue at the point, as a linear form in the unknowns."""
        rep, g = self.canonical(chords, levels)
        moved = [0] * len(point)
        for i, x in enumerate(point):
            moved[self.perms[g][i]] = x
        free, monomials, start = self.blocks[rep]
        value = np.ones(len(monomials), dtype=np.int64)
        for k, v in enumerate(free):
            powers = np.array([pow(moved[v], e, self.p) for e in range(HIGH + 1)])
            value = value * powers[monomials[:, k]] % self.p
        out = np.zeros(self.size, dtype=np.int64)
        out[start:start + len(value)] = value
        return out

    def cell(self, i, j):
        """c_ij = Y_ij + Y_(i+1)(j+1) - Y_i(j+1) - Y_(i+1)j as {chord: coefficient}; sides vanish."""
        terms = ((i, j, 1), (i + 1, j + 1, 1), (i, j + 1, -1), (i + 1, j, -1))
        return {self.pos[self.key(a, b)]: s for a, b, s in terms if self.key(a, b) in self.pos}

    def random_point(self, equations):
        """Random solution of the linear equations ({chord: coefficient}, value)."""
        p, pivots = self.p, {}
        for form, value in equations:
            while (hit := next((k for k in form if k in pivots), None)) is not None:
                c, (other, v) = form[hit], pivots[hit]
                form = {k: x for k in {*form, *other} if (x := (form.get(k, 0) - c * other.get(k, 0)) % p)}
                value -= c * v
            k = next(iter(form))
            inverse = pow(form[k], -1, p)
            pivots[k] = {j: x * inverse % p for j, x in form.items()}, value * inverse % p
        point = [None if i in pivots else random.randrange(p) for i in range(len(self.chords))]
        for k, (form, value) in reversed(pivots.items()):
            point[k] = (value - sum(x * point[j] for j, x in form.items() if j != k)) % p
        return point

    def equation(self):
        """One random instance of pairing: residue before the flip minus residue after it."""
        while True:
            t = random.choice(self.triangulations)
            e = random.choice(t)
            common = {c: random.randint(0, HIGH) for c in t if c != e}
            m, r = random.randint(0, HIGH), random.randint(0, HIGH)
            f = next(c for c in self.chords if self.cross(c, e) and not any(self.cross(c, s) for s in common))
            a, b, c, d = sorted(e + f)
            level = lambda i, j: common.get(self.key(i, j), 0)
            left, right, shift = random.choice([(range(a, b), range(c, d), level(b, c) + level(a, d)),
                                                (range(b, c), range(d, a + self.n), level(a, b) + level(c, d))])
            if sum(common.values()) + max(m, r) <= self.top and m + r >= shift:
                break
        cells = dict.fromkeys(product(left, right), 0)
        for _ in range(m + r - shift):
            cells[random.choice(list(cells))] += 1
        fixed = [({self.pos[s]: 1}, -h) for s, h in {**common, e: m, f: r}.items()]
        fixed += [(self.cell(*ij), -k) for ij, k in cells.items()]
        point = self.random_point(fixed[:-1])  # the last cell follows from the others
        assert all((sum(x * point[j] for j, x in form.items()) - value) % self.p == 0 for form, value in fixed)
        before = self.row(t, [{**common, e: m}[s] for s in t], point)
        after = {**common, f: r}
        return (before - self.row(tuple(after), after.values(), point)) % self.p

    def solutions(self):
        """Basis of the solution space; random equations are added until eight blocks of 60 add nothing."""
        basis, have = np.zeros((self.size, self.size), dtype=np.int64), np.zeros(self.size, dtype=bool)
        idle = 0
        while idle < 8:
            rank = have.sum()
            block = np.array([self.equation() for _ in range(60)])
            for j in range(self.size):
                if not block[:, j].any():
                    continue
                if not have[j]:
                    lead = block[np.nonzero(block[:, j])[0][0]]
                    basis[j], have[j] = lead * pow(int(lead[j]), -1, self.p) % self.p, True
                block = (block - np.outer(block[:, j], basis[j])) % self.p
            idle = idle + 1 if have.sum() == rank else 0
        out = []
        for f in np.nonzero(~have)[0]:
            x = np.zeros(self.size, dtype=np.int64)
            x[f] = 1
            for j in reversed(np.nonzero(have)[0]):
                x[j] = -sum(int(a) * int(b) for a, b in zip(basis[j, j + 1:], x[j + 1:]) if a and b) % self.p
            out.append(x)
        return out


def string_residue(boot, levels, point):
    """Coefficient of z^levels in the Koba-Nielsen integrand prod (1 - z_i ... z_(j-1))^(-c_ij) at the fan of vertex 0."""
    n, p = boot.n, boot.p
    series = {(0,) * (n - 3): 1}
    for i, j in combinations(range(1, n - 1), 2):
        power = (point[boot.pos[i, i + 2]] - 1 if j == i + 1 and (i, i + 2) in boot.pos else 0) if j == i + 1 else \
            -sum(x * point[k] for k, x in boot.cell(i, j).items())
        step = [int(i - 1 <= k < j - 1) for k in range(n - 3)]
        factor, term = [1], 1
        for k in range(max(levels)):
            term = term * (k - power) * pow(k + 1, -1, p) % p
            factor.append(term)
        new = {}
        for e, x in series.items():
            for k, y in enumerate(factor):
                g = tuple(a + k * b for a, b in zip(e, step))
                if all(a <= b for a, b in zip(g, levels)):
                    new[g] = (new.get(g, 0) + x * y) % p
        series = new
    return series.get(tuple(levels), 0)


def check(n, top, p):
    """The solution space is exactly span(Koba-Nielsen, 1), on every fan residue with total level <= top."""
    boot = Bootstrap(n, top, p)
    basis = boot.solutions()
    print(f"n = {n}, levels <= {HIGH}, total level <= {top}: {len(boot.triangulations)} triangulations, {boot.size} unknowns, solutions: {len(basis)}", flush=True)
    assert len(basis) == 2
    fan = tuple((0, j) for j in range(2, n - 1))
    rows, wanted = [], []
    for levels in product(range(HIGH + 1), repeat=n - 3):
        for _ in range(3 if sum(levels) <= top else 0):
            point = [random.randrange(p) for _ in boot.chords]
            for c, m in zip(fan, levels):
                point[boot.pos[c]] = -m % p
            row = boot.row(fan, levels, point)
            rows.append([int(sum(int(a) * int(b) for a, b in zip(row, x) if a and b) % p) for x in basis])
            wanted.append((string_residue(boot, levels, point), 1))
    a, b = next((a, b) for a, b in combinations(rows, 2) if (a[0] * b[1] - a[1] * b[0]) % p)
    inverse = pow(a[0] * b[1] - a[1] * b[0], -1, p)
    i, j = rows.index(a), rows.index(b)
    for k in range(2):
        s, t = wanted[i][k], wanted[j][k]
        x, y = (s * b[1] - t * a[1]) * inverse, (a[0] * t - b[0] * s) * inverse
        assert all((x * r[0] + y * r[1] - w[k]) % p == 0 for r, w in zip(rows, wanted))
    print(f"  they are the Koba-Nielsen residues and the constant ({len(rows)} random points on the fan)", flush=True)


def main():
    p = int(sys.argv[1]) if len(sys.argv) > 1 else 1000003
    random.seed(p)
    check(5, 4, p)
    check(6, 5, p)  # at total 4 one extra solution is left, on residues of total 4 only
    print("pass")


if __name__ == "__main__":
    main()
