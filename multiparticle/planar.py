"""Checks of Theorem 58 (planar poles and integer levels from finite spin). Usage: python planar.py"""
import itertools
import numpy as np

rng = np.random.default_rng(58)


def null(rows, scale=1e-9):
    """Dimension of the null space of the given rows, and the singular values around the gap."""
    sv = np.linalg.svd(np.array(rows), compute_uv=False)
    sv = np.concatenate([sv, np.zeros(max(0, len(rows[0]) - len(sv)))]) / sv[0]
    dim = int((sv < scale).sum())
    return dim, sv[-dim - 1], sv[-dim] if dim else None


def arc(k, S=(), level=1):
    """Null space of the relations inside one arc of k legs, and det V against Varchenko's product; s_S = level."""
    s = np.zeros((k, k))
    for i, j in itertools.combinations(range(k), 2):
        s[i, j] = s[j, i] = rng.uniform(-1, 1)
    total = lambda T: sum(s[i, j] for i, j in itertools.combinations(T, 2))
    if S:
        shift = level - total(S)
        s[S[0], S[1]] += shift
        s[S[1], S[0]] += shift
    perms = list(itertools.permutations(range(k)))
    at = {p: i for i, p in enumerate(perms)}
    rows = []
    for leg in range(k):
        for rest in itertools.permutations([x for x in range(k) if x != leg]):
            for sign in (1, -1):
                row = np.zeros(len(perms), complex)
                for slot in range(k):
                    row[at[rest[:slot] + (leg,) + rest[slot:]]] = np.exp(sign * 1j * np.pi * sum(s[leg, x] for x in rest[:slot]))
                rows.append(row)
    V = np.array([[np.exp(1j * np.pi * sum(s[a, b] for a, b in itertools.combinations(p, 2) if q.index(a) > q.index(b)))
                   for q in perms] for p in perms])
    fact = lambda x: int(np.prod(range(1, x + 1)))
    formula = np.prod([(1 - np.exp(2j * np.pi * total(T))) ** (fact(r - 2) * fact(k - r + 1))
                       for r in range(2, k + 1) for T in itertools.combinations(range(k), r)])
    return null(rows)[0], abs(np.linalg.det(V) - formula)


def kinematics(n, I, m, D=10):
    """s_ij(z) = c z + b + d/z on s_I = m for a boost of the legs I with P_I fixed (real momenta, signature (5,5): all phases have modulus 1)."""
    g = np.array([1.0, -1.0] * (D // 2))
    dot = lambda x, y: np.sum(g * x * y)
    def unit(sign, *orth):
        while True:
            v = rng.normal(size=D)
            for o in orth:
                v = v - dot(v, o) / dot(o, o) * o
            if dot(v, v) * sign > 0.5:
                return v / np.sqrt(abs(dot(v, v)))
    def side(legs, P):
        while True:
            p = {l: (unit(1) + 0 * P) for l in legs[:-2]}
            for l in p:
                p[l] = 0.7 * (p[l] + unit(-1, p[l]))
            Q = P - sum(p.values(), np.zeros(D))
            if 0.1 < abs(dot(Q, Q)):
                w = np.sqrt(abs(dot(Q, Q))) / 2 * unit(-np.sign(dot(Q, Q)), Q)
                p[legs[-2]], p[legs[-1]] = Q / 2 + w, Q / 2 - w
                return p
    J = [j for j in range(n) if j not in I]
    P = np.sqrt(m) * unit(1)
    e1 = unit(1, P)
    e2 = unit(-1, P, e1)
    q, qb = (e1 + e2) / 2, e1 - e2
    while True:
        p = {**side(list(I), P), **side(J, -P)}
        def s(z):
            w = {l: (v + (z - 1) * dot(v, qb) * q + (1 / z - 1) * dot(v, q) * qb if l in I else v) for l, v in p.items()}
            PI = sum(w[l] for l in I)
            assert max(abs(dot(v, v)) for v in w.values()) < 1e-8 and abs(dot(PI, PI) - m) < 1e-8
            return np.array([[2 * dot(w[i], w[j]) for j in range(n)] for i in range(n)])
        ends = [s(z) for z in (-2, -0.5, 0.5, 1, 2)]
        swing = np.ptp(ends, axis=0)[np.ix_(I, J)]
        if np.abs(ends).max() < 12 and swing.min() > 0.5:
            return s


def residues(n, I, m, deg, strings=True):
    """Null space of all insertion relations (string or field-theory ones) for residues that are Laurent polynomials of degree deg in z."""
    s = kinematics(n, I, m)
    rule = (lambda sign, x: np.exp(sign * 1j * np.pi * x)) if strings else (lambda sign, x: 1 if sign > 0 else x)
    orders = [(0,) + p for p in itertools.permutations(range(1, n))]
    at = {o: i for i, o in enumerate(orders)}
    powers = np.arange(-deg, deg + 1)
    rows = []
    for _ in range(8 * deg + 32):
        z = rng.choice([-1, 1]) * rng.uniform(0.5, 2)
        S = s(z)
        for leg in range(n):
            others = [x for x in range(n) if x != leg]
            for rest in itertools.permutations(others[1:]):
                rest = (others[0],) + rest
                for sign in (1, -1):
                    row = np.zeros((len(orders), len(powers)), complex)
                    for slot in range(1, n):
                        o = rest[:slot] + (leg,) + rest[slot:]
                        k = o.index(0)
                        row[at[o[k:] + o[:k]]] += rule(sign, sum(S[leg, y] for y in rest[:slot])) * z ** powers
                    rows.append(row.ravel() / np.abs(row).max())
    rows = np.array(rows)
    _, sv, vh = np.linalg.svd(rows.conj().T @ rows)
    sv = np.sqrt(sv / sv[0])
    dim = int((sv < 1e-6).sum())
    planar = [i for i, o in enumerate(orders) if any(set(o[(a + b) % n] for b in range(len(I))) == set(I) for a in range(n))]
    v = np.abs(vh[len(sv) - dim:].reshape(dim, len(orders), len(powers))) if dim else np.zeros((1, len(orders), 1))
    off = max((v[:, i].max() for i in range(len(orders)) if i not in planar), default=0)
    return dim, sv[len(sv) - dim - 1], off


if __name__ == "__main__":
    for k, S in [(2, ()), (2, (0, 1)), (3, ()), (3, (0, 1)), (3, (0, 1, 2)), (4, ()), (4, (0, 1, 2, 3))]:
        print("arc of", k, "legs, integer s_S for S =", S, ": solutions, |det V - product| =", arc(k, S))
    fact = lambda x: int(np.prod(range(1, x + 1)))
    for n, I, deg in [(4, (0, 1), 1), (5, (0, 1), 1), (5, (0, 1), 2), (5, (0, 1, 2), 1), (6, (0, 1), 1), (6, (0, 1, 2), 1)]:
        want = fact(len(I) - 2) * fact(n - len(I) - 2) * (2 * deg + 1)
        for m in (1, 2, 0.6, 1.5):
            dim, gap, off = residues(n, I, m, deg)
            assert dim == (want if m == int(m) else 0) and off < 1e-10
            print("strings n =", n, "I =", I, "degree", deg, "m =", m, ": dimension", dim, "gap %.1e, largest non-planar entry %.1e" % (gap, off))
    for n, I in [(4, (0, 1)), (5, (0, 1)), (5, (0, 1, 2)), (6, (0, 1, 2))]:
        print("control, field theory n =", n, "I =", I, "m = 0.6 : dimension %d, gap %.1e, largest non-planar entry %.1e" % residues(n, I, 0.6, 1, False))
