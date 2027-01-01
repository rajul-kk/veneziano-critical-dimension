"""Checks for Theorems 34 and 35 (n gluons): solution counts of the monodromy relations, the inverse of F and its Regge limit, Lemma C, orbits. Usage: python allgluon.py"""
from itertools import combinations, permutations, product
from math import factorial

import numpy as np
from scipy.linalg import expm
from scipy.special import beta, gamma, roots_genlaguerre, roots_jacobi

rng = np.random.default_rng(1)


def kinematics(n, channel=None, value=None):
    """Random symmetric s_ij with zero row sums; optionally the sum over pairs inside channel is set to value."""
    pairs = list(combinations(range(n), 2))
    rows, rhs = [[float(i in p) for p in pairs] for i in range(n)], [0.0] * n
    if channel:
        rows.append([float(set(p) <= set(channel)) for p in pairs])
        rhs.append(value)
    rows, x = np.array(rows), rng.normal(size=len(pairs))
    x += np.linalg.lstsq(rows, np.array(rhs) - rows @ x, rcond=None)[0]
    s = np.zeros((n, n))
    for (i, j), v in zip(pairs, x):
        s[i, j] = s[j, i] = v
    return s


def kinematics_4d(n, channel, value):
    """Random s_ij = <ij>[ij] of n massless momenta in 4D (real spinors), rescaled so that the sum over pairs inside channel is value."""
    a, b = rng.normal(size=(2, n, 2))
    b[:2] = -np.linalg.solve(a[:2].T, a[2:].T @ b[2:])
    s = np.prod([np.outer(v[:, 0], v[:, 1]) - np.outer(v[:, 1], v[:, 0]) for v in (a, b)], axis=0)
    return s * 2 * value / s[np.ix_(channel, channel)].sum()


def solution_space(n, s, channel=None):
    """Dimension of the vectors over cyclic orderings that obey all monodromy relations; with channel, only orderings where it is contiguous."""
    def allowed(order):
        inside = [i in channel for i in order] if channel else []
        return not channel or sum(inside[i] != inside[i - 1] for i in range(n)) == 2

    index = {}
    for rest in permutations(range(1, n)):
        if allowed((0,) + rest):
            index[(0,) + rest] = len(index)
    gram = np.zeros((len(index), len(index)))
    for leg in range(n):
        others = [i for i in range(n) if i != leg]
        for rest in permutations(others[1:]):
            ring, row, phase = (others[0],) + rest, {}, 0.0
            for m in range(n - 1):
                order = ring[:m] + (leg,) + ring[m:]
                k = order.index(0)
                if (key := order[k:] + order[:k]) in index:
                    row[index[key]] = np.exp(1j * np.pi * phase)
                phase += s[leg, ring[m]]
            if not row:
                continue
            v = np.array(list(row.values()))
            gram[np.ix_(list(row), list(row))] += np.outer(v, v.conj()).real
    values = np.linalg.eigvalsh(gram)
    small = int(np.sum(values < 1e-9 * values[-1]))
    assert small == len(values) or values[small] > 1e-6 * values[-1], values[:small + 2]
    return small


def disk(x, y, one_y, both, one_x):
    """int_0^1 dx dy x^(x-1) y^(y-1) (1-y)^(one_y-1) (1-xy)^both (1-x)^(one_x-1)."""
    j = np.arange(1 << 16)
    ratio = (j - both) / (j + 1) * (x + j) / (x + one_x + j) * (y + j) / (y + one_y + j)
    partial = np.cumsum(np.concatenate(([1.0], np.cumprod(ratio))))
    sums, power = [partial[(1 << m) - 1] for m in range(7, 17)], one_x + one_y + both
    while len(sums) > 4:  # Richardson: the tail is N^-power (c0 + c1/N + ...)
        sums = [(2**power * b - a) / (2**power - 1) for a, b in zip(sums, sums[1:])]
        power += 1
    return beta(x, one_x) * beta(y, one_y) * sums[-1]


def five(s, scale=1):
    """F on the orderings 12345 and 13245 (rows) and Yang-Mills 12345, 13245 (columns)."""
    def row(p):
        t = lambda i, j: scale * s[p[i - 1], p[j - 1]]
        x14 = 1 + t(1, 2) + t(1, 3) + t(2, 3)
        return (t(1, 2) * t(3, 4) * disk(x14, t(1, 2), t(2, 3) + 1, t(2, 4), t(3, 4)),
                t(1, 3) * t(2, 4) * disk(x14, t(1, 2) + 1, t(2, 3) + 1, t(2, 4) - 1, t(3, 4) + 1))
    a, b = row((0, 1, 2, 3, 4)), row((0, 2, 1, 3, 4))
    return np.array([[a[0], a[1]], [b[1], b[0]]])


def intersection(s, string):
    """Inverse KLT kernel on the same two orderings: of the string (cot, 1/sin) or of field theory."""
    def block(p):
        t = [s[p[i], p[(i + 1) % 5]] for i in range(5)]
        if not string:
            return sum(1 / (t[i] * t[(i + 2) % 5]) for i in range(5)), -(1 / t[3] + 1 / t[4]) / t[1]
        c = [1 / np.tan(np.pi * v) for v in t]
        return (np.pi**2 * (1 + sum(c[i] * c[(i + 2) % 5] for i in range(5))), -np.pi**2 * (c[3] + c[4]) / np.sin(np.pi * t[1]))
    (a, b), (c, d) = block((0, 1, 2, 3, 4)), block((0, 2, 1, 3, 4))
    assert np.isclose(b, d)
    return np.array([[a, b], [b, c]])


def boosted(z, a, b, p3, c):
    """z^s12 F on the rows and columns 12345, 12435 with s12 = a, s34 = b, and s23, s24 = c z, s13, s14 = -c z + const."""
    s23, s24, p4 = c[0] * z, c[1] * z, -a - b - p3  # p3 = s13 + s23, p4 = s14 + s24

    def row(s23, s24, p3, p4):
        (t, wt), (x, wx) = roots_genlaguerre(60, a - 1), roots_jacobi(40, b - 1, a + p3)
        x, wx, scale = (1 + x) / 2, wx / 2 ** (a + p3 + b), s23 + s24
        y, xx = np.meshgrid(t / scale, x, indexing="ij")
        w = np.outer(wt, wx) * scale**-a * np.exp(y * scale + s23 * np.log1p(-y) + s24 * np.log1p(-xx * y))
        s13, s14 = p3 - s23, p4 - s24
        own, moved = a * b * w.sum(), s13 * s24 * (w * y * (1 - xx) / (1 - xx * y)).sum()  # columns 12345, 13245
        return own - moved * p3 / s13, -moved * (p3 + b) / s13  # BCJ: 13245 in terms of 12345, 12435

    one, two = row(s23, s24, p3, p4), row(s24, s23, p4, p3)
    return z**a * np.array([[one[0], one[1]], [two[1], two[0]]])


def nonadjacent(n, s):
    """Largest BCJ coefficient of the orderings where legs 0, 1 are not adjacent, in the basis (0, 1, sigma, n-1)."""
    index = {(0,) + p: i for i, p in enumerate(permutations(range(1, n)))}
    rows = []
    for leg in range(n):
        others = [i for i in range(n) if i != leg]
        for rest in permutations(others[1:]):
            ring, pair, phase = (others[0],) + rest, np.zeros((2, len(index))), 0.0  # orders 0 and 1 of monodromy
            for m in range(1, n):
                phase += s[leg, ring[m - 1]]
                order = ring[:m] + (leg,) + ring[m:]
                k = order.index(0)
                pair[:, index[order[k:] + order[:k]]] += 1, phase
            rows += [pair[0], pair[1] / abs(pair[1]).max()]
    null = np.linalg.svd(np.array(rows))[2][-factorial(n - 3):].T
    basis = [index[(0, 1) + p + (n - 1,)] for p in permutations(range(2, n - 1))]
    c = null @ np.linalg.inv(null[basis])
    return max(abs(c[i]).max() for order, i in index.items() if 1 not in (order[1], order[-1]))


def orbit():
    """Singular values of the map from rotations of the pairs (1,3), (1,4), (1,3), ... to the spinors of legs 1, 3, 4."""
    random = lambda *shape: rng.normal(size=shape) + 1j * rng.normal(size=shape)
    start, angles, step = random(2, 3, 2), 0.4 * random(6, 3), 1e-6

    def run(angles):
        left, right = start.copy()
        for i, (a, b, c) in enumerate(angles):
            pair = [0, 1 + i % 2]
            total = left[pair].T @ right[pair]
            left[pair] = left[pair] @ expm(np.array([[a, b], [c, -a]])).T
            right[pair] = np.linalg.solve(left[pair].T, total)
        return np.concatenate([left.ravel(), right.ravel()])

    moves = step * np.eye(18).reshape(18, 6, 3)
    return np.linalg.svd([(run(angles + d) - run(angles - d)) / (2 * step) for d in moves], compute_uv=False)


def main():
    for n in (4, 5, 6):
        assert solution_space(n, kinematics(n)) == factorial(n - 3)
        for p in range(2, n // 2 + 1):
            channel, expected = tuple(range(p)), factorial(p - 2) * factorial(n - p - 2)
            found = [solution_space(n, kinematics(n, channel, float(k)), channel) for k in (-1, -2, -3, 1)]
            assert found == [expected] * 4 and solution_space(n, kinematics(n, channel, -0.4), channel) == 0
            print(f"n = {n}, channel of {p}: monodromy leaves {expected} residue vector(s) at integer s_I, none at s_I = -0.4", flush=True)
    for p, level in product((2, 3), (-1.0, -2.0)):
        assert solution_space(7, kinematics(7, tuple(range(p)), level), tuple(range(p))) == factorial(p - 2) * factorial(5 - p)
    print("n = 7: same count at s_I = -1, -2", flush=True)

    for p, level in product((2, 3), (-1.0, -2.0)):
        s = kinematics_4d(6, tuple(range(p)), level)
        assert np.allclose(s.sum(0), 0) and np.linalg.matrix_rank(s, 1e-9 * abs(s).max()) == 4
        assert solution_space(6, s, tuple(range(p))) == factorial(p - 2) * factorial(4 - p)
    print("n = 6: same count for four-dimensional momenta", flush=True)

    for _ in range(20):
        s = kinematics(5) / 12
        left = five(s) @ intersection(s, False) @ five(s, -1).T
        assert np.allclose(left, intersection(s, True), rtol=1e-6), (left, intersection(s, True))
    print("n = 5: F(s) m(s) F(-s)^T = inverse string KLT kernel")
    for a, b, p3, c in ((0.3, 0.4, -0.3, (0.5, 0.7)), (0.25, 0.6, -0.35, (1.1, 0.4)), (0.5, 0.3, -0.45, (0.2, 0.9))):
        p4 = -a - b - p3  # s35 = -p3 - b, s45 = -p4 - b
        limit = c[0] ** p3 * c[1] ** p4 * sum(c) ** (b - a) * np.prod(gamma([1 + a, 1 + b, 1 - p3 - b, 1 - p4 - b]))
        for angle in (0, 1, -1, 1.3):
            error = [abs(np.linalg.det(boosted(z * np.exp(1j * angle), a, b, p3, c)) / limit - 1) for z in (1e3, 1e4, 1e5)]
            assert error[2] < 3e-5 and error[0] > 5 * error[1] > 25 * error[2], error
    print("n = 5: det(z^s12 F) tends to the Gamma product of step 4 at arg z = 0, 1, -1, 1.3")


    for n in (4, 5, 6):
        s, boost = kinematics(n), np.zeros((n, n))
        boost[1, 2:] = np.append(c := rng.uniform(0.5, 1.5, n - 3), -c.sum())
        boost[0] = -boost[1]
        size = [nonadjacent(n, s + z * (boost + boost.T)) for z in (1e3, 1e4)]
        assert np.isclose(size[0], 10 * size[1], rtol=0.1), size
    print("n = 4, 5, 6: BCJ coefficients of orderings with 1, 2 not adjacent fall like 1/z")
    values = orbit()
    assert values[7] > 1e-4 * values[0] and values[8] < 1e-7 * values[0], values
    print("rotations of (1,3) and (1,4) reach all 8 dimensions of three legs with fixed total momentum")


if __name__ == "__main__":
    main()
    print("pass")
