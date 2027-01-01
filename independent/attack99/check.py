"""Exact checks for the attack on Theorem YY'. Usage: python -B -X utf8 check.py (one core, about a minute)"""
from fractions import Fraction as F
from itertools import combinations, product
import numpy as np

# 1. One cusp with k = 2 and N = 9: no single B, C, BC, D system, and E8 + A1 is the only pair.
assert not [(s, p) for s in range(5) for p in range(5) if s + p <= 4 and 2 * 9 + s + 16 * p == 32]
print('k = 3, N = 9 has (s, p) =', [(s, p) for s in range(9) for p in range(9) if s + p <= 8 and 18 + s + 8 * p == 32])

def cartan(kind, n):
    edges = [(i, i + 1) for i in range(n - 1)]
    if kind in 'DE': edges = [(i, i + 1) for i in range(n - 2)] + [(n - 3 if kind == 'D' else 2, n - 1)]
    C = 2 * np.eye(n, dtype=int)
    for i, j in edges: C[i, j] = C[j, i] = -1
    return C

def roots(C):
    """Roots of a simply laced system as rows of simple root coefficients."""
    seen = {tuple(r) for r in np.eye(len(C), dtype=int)}
    todo = list(seen)
    while todo:
        r = np.array(todo.pop())
        for i, c in enumerate(C @ r):
            s = r.copy(); s[i] -= c
            if tuple(s) not in seen: seen.add(tuple(s)); todo.append(tuple(s))
    return np.array(sorted(seen))

def sixth(C, R):
    """c if sum over lines of (q.x)^6 is c (x.x)^3, else None (integer test points)."""
    rng, vals = np.random.default_rng(0), set()
    for _ in range(12):
        x = rng.integers(-4, 5, len(C))
        n = int(x @ C @ x)
        if n: vals.add(F(int(((R @ C @ x) ** 6).sum()), 2 * n**3))
    return vals.pop() if len(vals) == 1 else None

good = {k + str(n): c for k, n in [('A', n) for n in range(1, 9)] + [('D', n) for n in range(4, 9)] + [('E', n) for n in (6, 7, 8)]
        if (c := sixth(cartan(k, n), roots(cartan(k, n)))) is not None}
assert good == {'A1': 8, 'E8': 15}, good
# Two orbits: ratio long/short of line weights for B2, G2, F4 only matters for rank 2 and 4, and 9 = 1 + 8 is the only sum.
assert [p for p in combinations((1, 2, 4, 8), 2) if sum(p) == 9] == [(1, 8)]
print('one component of full power (x.x)^3, simply laced:', {a: str(c) for a, c in good.items()}, '; rank 9 needs 1 + 8')

# 2. Part 1, step 3: roots of w^perp for w = 2e + nf + y, by the formula in the text.
E = cartan('E', 8); R8 = roots(E); G = R8 @ E
two = next(a + b for a, b in combinations(R8, 2) if a @ E @ b == 0)      # norm 4
grid = np.unique(np.vstack([R8, np.zeros((1, 8), int)] + [R8 + r for r in R8]), axis=0)   # norms 0 to 8, all of norm 0, 2, 4
grid = np.vstack([grid, *[grid + v for v in (R8[0], two)]]); grid = np.unique(grid, axis=0)
counts = []
for m in range(2, 40):
    y = R8[0] if m % 2 else two
    ny = int(y @ E @ y); assert (2 * m + ny) % 4 == 0
    tot = 0
    for a in range(-2, 3):
        z = 2 * grid - a * y                                          # |z|^2 = 4(2 - a^2 m/2)
        ok = np.einsum('ij,jk,ik->i', z, E, z) == 8 - 2 * a * a * m
        x = grid[ok]; n = (2 * m + ny) // 4
        # v = a e + b f + x orthogonal to w: 2b + n a = x.y
        tot += int(((x @ E @ y - n * a) % 2 == 0).sum())
    counts.append(tot)
assert max(counts) < 240
print('roots of w^perp, m = 2, 3, ...:', counts[:6], 'maximum', max(counts))

# 3. Rank 2 shifts of A1. T over g and P over 2g inside (Z/4)^2, T generates.
pts = list(product(range(4), repeat=2)); idx = {p: i for i, p in enumerate(pts)}
def table(a, b): return np.array([[idx[(a * x[0] + b * y[0]) % 4, (a * x[1] + b * y[1]) % 4] for y in pts] for x in pts])
twice, four, minus = table(2, -1), table(4, -1), table(1, -1)
def closed(S, by, t): return all(t[n, m] in S for n in by for m in S)
T_all, P_all = [], []
for bits in range(1, 2**16):
    S = [i for i in range(16) if bits >> i & 1]
    if bits & 1 and len(S) >= 5 and closed(set(S), S, twice) and len({(pts[i][0] % 2, pts[i][1] % 2) for i in S}) >= 3: T_all.append(set(S))
    if len(S) < 14 and closed(set(S), S, twice): P_all.append(set(S))
one = sorted({F(len(T), 16) for T in T_all}); two_len = set()
for T in T_all:
    dbl = {twice[n, 0] for n in T}
    for P in P_all:
        if P & dbl or not closed(P, T, four): continue
        if all(minus[p, n] in T for p in P for n in T): two_len.add((F(len(T), 16), F(len(P), 16)))
assert one == [F(3, 4), 1]
# weight t^3 (T + 64 P), t = 2 or 1/2;  15 / n_E = weight / n  with n the index of the lattice G
cases = [(8 * u * s) for u in one for s in (F(1), F(64), F(1, 64))] + [t**3 * (T + 64 * P) for T, P in two_len for t in (F(2), F(1, 2))]
assert all((15 / c).numerator % 5 == 0 for c in cases)
print('k = 2 densities of T alone', [str(u) for u in one], ', of (T, P)', sorted((str(a), str(b)) for a, b in two_len), ': 5 always divides n_E')
bad = [c for c in range(4, 9) if (F(15) / F(8 * c, 8)).numerator % 5]
print('k = 3: %d to 8 of 8 classes possible, 5 is lost for %s classes' % (4, bad)); assert bad == [5]

# 4. A solution of the averaged equation with E8 + A1 and all roots of norm 2, if one charge had weight 56.
assert 8 * 1 + 56 * F(1, 8) == 15
print('8 + 56/8 = 15: equal shifts are possible if g/2 could have weight 56 (heterotic theory on its E7 locus)')

# 5. W(E8) and one more reflection over F_5, dimension 9, by layers (orbit of the E8 part, coefficient of w).
p5 = 5 ** np.arange(8); V = (np.arange(5**8)[:, None] // p5 % 5).astype(np.int8)
orb = np.full(5**8, -1, np.int8); reps = []
perms = []
for i in range(8):                                                     # reflection in simple root i
    c = (V.astype(np.int32) @ E[i]) % 5
    perms.append(np.arange(5**8) + ((V[:, i] - c) % 5 - V[:, i]) * p5[i])
while (orb < 0).any():
    start = int(np.argmax(orb < 0)); k = len(reps); reps.append(start); orb[start] = k; front = np.array([start])
    while len(front):
        new = np.unique(np.concatenate([q[front] for q in perms])); front = new[orb[new] < 0]; orb[front] = k
norm = np.einsum('ij,jk,ik->i', V.astype(np.int32), E, V.astype(np.int32)) % 5
members = [np.flatnonzero(orb == k) for k in range(len(reps))]; rn = [int(norm[r]) for r in reps]
def reach(k0):
    """Layers (orbit, s) of norm 2 vectors a + s w obtained from W(E8) and R = reps[k0] + w."""
    w2 = (2 - rn[k0]) % 5; have = {(int(orb[sum(R8[0] % 5 * p5)]), 0), (k0, 1)}; todo = list(have)
    def image(i, s, j, t):                                            # reflect rep of (i, s) in all members of (j, t)
        x, Y = V[reps[i]].astype(int), V[members[j]].astype(np.int32)
        c = (Y @ (E @ x) + s * t * w2) % 5
        return set(zip(orb[((x - c[:, None] * Y) % 5) @ p5].tolist(), ((s - c * t) % 5).tolist()))
    while todo:
        a = todo.pop()
        for b in list(have):
            new = (image(*a, *b) | image(*b, *a)) - have
            have |= new; todo += new
    want = {(k, s) for k in range(len(reps)) for s in range(5) if (rn[k] + s * s * w2) % 5 == 2}
    return have == want
tested = [k for k in range(1, len(reps)) if rn[k] != 2]
assert reps[0] == 0 and len(reps) == 15 and all(reach(k) for k in tested)
print('dimension 9: %d non-degenerate cases, every vector of norm 2 is reached' % len(tested))

# 6. Null plane: u(x) = (x,a) b - (x,b) a has u^2 = 0, and Q -> Q - v for the shift with s = Q/2.
H = np.kron(np.eye(6, dtype=int), [[0, 1], [1, 0]]); e = np.eye(12, dtype=int)
U = np.outer(e[2], H @ e[0]) - np.outer(e[0], H @ e[2])
assert not (U @ U).any() and not (U.T @ H + H @ U).any() and U.any()
rng = np.random.default_rng(2)
for _ in range(50):                                                    # fifth power of any lift is 1 + 5u modulo 25
    h = np.eye(12, dtype=int) + U + 5 * rng.integers(0, 5, (12, 12))
    assert ((np.linalg.matrix_power(h, 5) - np.eye(12, dtype=int) - 5 * U) % 25 == 0).all()
print('fifth power of a lift of 1 + u is 1 + 5u modulo 25')
