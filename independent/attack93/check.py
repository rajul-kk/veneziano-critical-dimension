"""Independent exact checks of Theorems TT and UU. Usage: python -B -X utf8 check.py (seconds)"""
from fractions import Fraction as Fr
from itertools import combinations, product


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def subsets(items, first=()):
    items = list(items)
    return [frozenset(first) | frozenset(c) for r in range(len(items) + 1) for c in combinations(items, r)]


# 1. Rank 2 (B2, C2, BC2), every closed system of shifts. Half units: G = 2Z^k; e1-e2, e1+e2, 2e_i have shifts in G mod 2G,
#    e_i in G/2 mod G. Independent lifts of e1-e2 and e1+e2 are allowed for; only "0 in both" and closure are imposed.
def b2_ratios(k):
    G = list(product((0, 2), repeat=k))
    half = list(product((0, 1), repeat=k))
    zero = (0,) * k
    add = lambda a, b, c: tuple((x + c * y) % 4 for x, y in zip(a, b))
    spans = lambda S: len({tuple(sum(x) % 4 for x in zip(*c)) if c else zero for r in range(len(S) + 1) for c in combinations(S, r)}) == 2 ** k
    found = set()
    for Sm in subsets(G[1:], (zero,)):
        if not spans(sorted(Sm)):
            continue
        for T, P in product(subsets(half), subsets(G)):
            if not T and not P:
                continue
            Tfull = frozenset(add(t, g, 1) for t in T for g in G)
            t0 = next(iter(Tfull or P))
            Sp = frozenset(add(n, t0, 2 if Tfull else 1) for n in Sm)      # reflection of e1-e2 in one e2 or 2e2 charge
            if zero not in Sp:
                continue
            S = {}
            for s in (1, -1):
                S[(s, -s)], S[(s, s)] = Sm, Sp
                for e in ((s, 0), (0, s)):
                    S[e], S[(2 * e[0], 2 * e[1])] = Tfull, P
            if all(add(n, m, -(2 * dot(q, r) // dot(r, r))) in S[tuple(a - 2 * dot(q, r) // dot(r, r) * b for a, b in zip(q, r))]
                   for r in S for m in S[r] for q in S for n in S[q]):
                exclusive = not any(add(t, t, 1) in P for t in Tfull)
                found.add((len(T), len(P), Fr(len(Sm), 2 ** k), (len(T) + Fr(64 * len(P), 2 ** k)) / Fr(len(Sm), 2 ** k), exclusive))
    return found


for k in (1, 2):
    f = b2_ratios(k)
    ratios = sorted({r for *_, r, _ in f})
    print('1. B2, k = %d: %d closed types, densities of e1-e2 %s, A/B = %s' % (k, len(f), sorted({str(d) for _, _, d, _, _ in f}), [str(r) for r in ratios]))
    assert 8 not in ratios
    assert all(p + s <= 2 ** k for s, p, d, _, ex in f if ex and d == 1)
print('   A/B = 8 never occurs, also for k = 2 and even if Q and 2Q were both allowed: B2 needs k >= 3 (there p = 1, s = 0 gives 8)')

# 2. CHL Z2 lattices, all cusps: L = U^a + U(2)^b + K, W charges = norm 2, or norm 4 in 2L*. Shifts counted in Lambda mod 4Lambda.
e8 = [tuple(Fr(s, 2) for s in v) for v in product((1, -1), repeat=8) if v.count(-1) % 2 == 0]
D = lambda n: [tuple(s if i == a else t if i == b else 0 for i in range(n)) for a, b in combinations(range(n), 2) for s, t in product((1, -1), repeat=2)]
e8 += D(8)
P6 = lambda charges, x: sum(w * dot(q, x) ** 6 for q, w in charges)


def null_test(charges, N):
    """x^2 | P tested exactly as P = 0 on Gaussian-integer null vectors."""
    ok = True
    for z in ([(3, 0), (0, 5), (4, 0)], [(1, 0), (0, 1)], [(5, 0), (0, 13), (12, 0)], [(1, 0), (2, 0), (2, 0), (0, 3)], [(2, 1), (1, -2)], [(1, 2), (2, -1), (3, 0), (0, 3)]):
        for shift in range(3):
            z0 = [(0, 0)] * N
            for i, c in enumerate(z):
                z0[(i * (1 + shift) + shift) % N] = c
            if sum(a * a - b * b for a, b in z0) or sum(a * b for a, b in z0):
                continue
            re = im = 0
            for q, w in charges:
                a, b = sum(x * c[0] for x, c in zip(q, z0)), sum(x * c[1] for x, c in zip(q, z0))
                re += w * (a ** 6 - 15 * a ** 4 * b ** 2 + 15 * a ** 2 * b ** 4 - b ** 6)
                im += w * (6 * a ** 5 * b - 20 * a ** 3 * b ** 3 + 6 * a * b ** 5)
            ok &= re == 0 and im == 0
    return ok


print('2. CHL Z2, every cusp (long charges Q in 2L*):')
pad = lambda v, l, r: (0,) * l + tuple(v) + (0,) * r
unit = lambda n: [tuple(s * (i == a) for i in range(n)) for a in range(n) for s in (1, -1)]
d4long = [tuple(2 * a for a in v) for v in unit(4)] + list(product((1, -1), repeat=4))
for d in range(9, 3, -1):
    k = 10 - d
    for name, half_disc in (('E8', 0), ('D8', 1), ('D4+D4', 2), ('D8*(2)', 3), ('E8(2)', 4)):
        u1, u2 = 1 + half_disc, k - 1 - half_disc
        if u2 < 0:
            continue
        # shift n in Lambda: norm 2 needs nothing; norm 4 needs n in 2L*, i.e. even components along each U
        rho = Fr(sum(all(c % 2 == 0 for c in n[:u1]) for n in product(range(2), repeat=k)), 2 ** k)
        if name == 'D8':                                       # C8: Lambda_B = Lambda
            p, s, N = rho * 2 ** k, 0, 8
            charges = [(q, 1) for q in D(8)] + [(tuple(2 * a for a in q), rho) for q in unit(8)]
        elif name == 'D8*(2)':                                 # B8: Lambda_B of index 1/rho in Lambda, e_i for all of Lambda
            p, s, N = 0, 1 / rho, 8
            charges = [(q, 1 / rho) for q in unit(8)] + [(q, 1) for q in D(8)]
        elif name == 'D4+D4':
            p = None
            charges = [(pad(q, l, 4 - l), 1) for l in (0, 4) for q in D(4)] + [(pad(q, l, 4 - l), rho) for l in (0, 4) for q in d4long]
        else:
            p, charges = None, [(q, 1) for q in e8]
        assert null_test(charges, 8)
        note = 'F4 density %s' % rho if name == 'D4+D4' else 'one orbit' if p is None else 'p = %s, s = %s, 2N + s + 2^(6-k) p = %s' % (p, s, 2 * N + s + Fr(64, 2 ** k) * p)
        assert p is None or (2 * N + s + Fr(64, 2 ** k) * p == 32 and p + s <= 2 ** k)
        if d >= 6:
            print('   d = %d, K = %-6s: %s' % (d, name, note))

# 3. The lattice Z^9 has a cusp neighbour E8 + Z: v = (r, -z^2/2r, z) in U + Z^9 is null and v^perp/v = {y : y.z = 0 mod r} + Z z/r.


def short(z, r, top):
    """Vectors of norm <= top in the neighbour, by residues."""
    out = {n: 0 for n in range(1, top + 1)}
    for j in range(r):
        stack = [((), 0)]
        for zi in z:
            vals = [v for v in range(-2 * r, 2 * r + 1) if (v - j * zi) % r == 0]
            stack = [(x + (v,), n + v * v) for x, n in stack for v in vals if n + v * v <= top * r * r]
        for x, n in stack:
            y = [(a - j * b) // r for a, b in zip(x, z)]
            if n and dot(y, z) % r == 0:
                out[n // (r * r)] += 1
                assert n % (r * r) == 0
    return out


z = (1,) * 6 + (-2,) * 3                                     # v = (3, -3, z) in U + Z^9
hit = (3, z, short(z, 3, 2))
print('3. neighbour of Z^9 at r = %d, z = %s: vectors of norm 1, 2: %s (E8 + Z has 2 and 240)' % hit)
assert hit[2] == {1: 2, 2: 240}

# 4. Ranks N = N_V - k. One component: TT. Two: ranks 1, 8, and from k = 3 also 2, 4. Second cusp for N >= 11: only D12 (p > 0 = s) with E8+F4, and 16.
print('4. solutions, and what a second cusp leaves (N >= 4; parity of N_V as quoted in BOUND.md):')
for k in range(1, 7):
    sols = {(N, p, s) for N in range(3, 17) for p in range(2 ** k + 1) for s in range(2 ** k + 1 - p) if 2 * N + s + Fr(64, 2 ** k) * p == 32}
    parts = (1, 8) if k < 3 else (1, 2, 4, 8)
    pairs = {a + b for a in parts for b in parts}
    before = {N for N, _, _ in sols} | pairs | {8}
    if k >= 3:
        before.add(4)
    after = {N for N in before if N <= 10 or N == 16 or (N == 12 and k >= 3)}
    f = lambda R: [N + k for N in sorted(R) if N >= 4]
    print('   d = %d: N_V <= %d or %s; second cusp: %s%s' % (10 - k, k + 3, f(before), f(after), '; with parity %s' % [n for n in f(after) if (n + k) % 2 == 0] if k <= 2 else ''))
    if k <= 2:
        assert f(after) == {1: [9, 10, 17], 2: [9, 10, 11, 18]}[k]

# 5. A phantom that passes at both cusps: U^3 + D12 = U^3 + E8 + D4, d = 7, N_V = 15.
c12 = [(q, 1) for q in D(12)] + [(tuple(2 * a for a in q), Fr(1, 8)) for q in unit(12)]
ef = [(pad(q, 0, 4), 1) for q in e8] + [(pad(q, 8, 0), 1) for q in D(4)] + [(pad(q, 8, 0), Fr(1, 8)) for q in d4long]
assert null_test(c12, 12) and null_test(ef, 12)
assert 24 + 8 * 1 == 32
b6 = [(pad(q, 0, 6), 1) for q in e8] + [(pad(q, 8, 0), 1) for q in D(6)] + [(pad(q, 8, 0), 20) for q in unit(6)]
bad = [(q, 1) for q in D(14)] + [(q, 5) for q in unit(14)]
assert not null_test(b6, 14) and not null_test(bad, 14)
assert null_test([(q, 1) for q in D(14)] + [(q, 4) for q in unit(14)], 14)
print('5. C12 (p = 1, d = 7) and E8+F4 both hold; controls E8+B6 and B14 with A = 5B fail')
