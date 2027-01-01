"""Exact checks for the attack on Theorem YY. Usage: python -B -X utf8 check.py (one core, under a minute)"""
from fractions import Fraction as F
from itertools import product
from math import factorial
import numpy as np

# 1. Shift sets over g (T) and 2g (P) for k = 1 and 2: T holds 0, both closed under all reflections, no root with its double.
def shift_cases(k):
    m = 8 if k == 1 else 4                                  # shifts live in (Z/m)^k, which T generates
    pts = list(product(range(m), repeat=k))
    comb = lambda a, x, b, y: tuple((a * i + b * j) % m for i, j in zip(x, y))
    def closure(start, rules):
        s = set(start)
        while True:
            new = {r for x in s for y in s for r in rules(x, y)} - s
            if not new:
                return frozenset(s)
            s |= new
    refl = lambda x, y: (comb(2, x, -1, y),)
    zero = (0,) * k
    def closed_sets(seeds):
        found, todo = set(), {closure([s], refl) for s in seeds}
        while todo:
            s = todo.pop()
            found.add(s)
            todo |= {closure(s | {q}, refl) for q in pts if q not in s} - found
        return found
    odd = lambda s: {tuple(i % 2 for i in x) for x in s}
    Ts = [s for s in closed_sets([zero]) if len(odd(s)) >= k + 1]   # generates modulo 2, so generates
    Ps = closed_sets(pts)
    out = set()
    for T in Ts:
        for P in Ps:
            if any(comb(1, p, -1, n) not in T for p in P for n in T): continue
            if any(comb(4, n, -1, p) not in P for p in P for n in T): continue
            if any(comb(2, n, 0, n) in P for n in T): continue
            out.add((F(len(T), m**k), F(len(P), m**k)))
    return sorted(F(len(T), m**k) for T in Ts), sorted(out)

one, both = shift_cases(1)
assert set(one) == {1} and both == [(1, F(1, 2))], (one, both)
for c in [F(8), F(512), F(1, 8)] + [w * (F(1, 8) * a + 8 * b) for a, b in both for w in (1, 64)]:
    assert (15 / c).numerator % 5 == 0                      # n_E / n = 15 / c
print('k = 1: T is a full coset, P the odd multiples only, 5 divides n_E in every case')
one, both = shift_cases(2)
ratios = sorted({15 / (a / 8 + 8 * b) for a, b in both})
print('k = 2: densities of (T, P):', [(str(a), str(b)) for a, b in both])
print('   index ratios without a factor 5:', [str(r) for r in ratios if r.numerator % 5])

# 2. Reflection groups over F_5 containing W(E8): dimension 9, every W(E8) orbit of the E8 part of the new root.
roots = [tuple(2 * (a * (i == p) + b * (i == q)) for i in range(8)) for p in range(8) for q in range(p) for a in (1, -1) for b in (1, -1)]
roots += [v for v in product((1, -1), repeat=8) if np.prod(v) == 1]
E8 = np.array(roots) * 3 % 5                                # 1/2 = 3 in F_5, coordinates orthonormal
simple = np.array([(1, -1, -1, -1, -1, -1, -1, 1), (2, 2, 0, 0, 0, 0, 0, 0)] + [tuple(2 * (i == j + 1) - 2 * (i == j) for i in range(8)) for j in range(6)]) * 3 % 5

def orbit(start, gens, form):
    """Vectors reached from start by the reflections in gens, all of norm 2."""
    n = len(form)
    pw = 5 ** np.arange(n)
    seen = np.zeros(5**n, bool)
    front = np.array(start, np.int64).reshape(-1, n) % 5
    seen[front @ pw] = True
    while len(front):
        fresh = []
        for g in gens:
            v = (front - (front @ (g * form % 5) % 5)[:, None] * g) % 5
            code = np.unique(v @ pw)
            code = code[~seen[code]]
            seen[code] = True
            fresh.append(code)
        code = np.concatenate(fresh)
        front = code[:, None] // pw % 5
    return seen

I8 = np.ones(8, np.int64)
digits = np.arange(5**8)[:, None] // 5 ** np.arange(8) % 5
left, reps = np.ones(5**8, bool), []
left[0] = False
while left.any():
    u = digits[np.argmax(left)]
    o = orbit(u, simple, I8)
    reps.append((u, int(o.sum())))
    left &= ~o
print('W(E8) orbits on non-zero vectors of E8/5:', [(int(u @ u % 5), s) for u, s in reps])
tested = 0
for u, _ in reps:
    c = int(2 - u @ u) % 5
    if c == 0: continue                                     # degenerate span, treated by hand in the report
    form = np.append(I8, c)
    gens = np.vstack([np.hstack([simple, np.zeros((8, 1), int)]), np.append(u, 1)])
    seen = orbit(gens, gens, form)
    norm = ((digits**2).sum(1)[None] + c * np.arange(5)[:, None] ** 2).ravel() % 5
    assert (seen == (norm == 2)).all()
    tested += 1
print('dimension 9: all %d non-degenerate cases reach every vector of norm 2, so the group contains Omega_9(5)' % tested)

# 3. W(E8) is in no symmetric or monomial group of dimension 10 or 11 (orders).
weyl, simple_order = 696729600, 174182400
assert len(E8) == 240 and factorial(13) % weyl and factorial(11) % simple_order
print('orders: W(E8) not in S_13, the simple group of W(E8) no section of S_11')

# 4. The transvection moves Q to Q + v and preserves the form.
rng = np.random.default_rng(1)
def H(x, y): return x[0] * y[1] + x[1] * y[0] + sum(a * b for a, b in zip(x[2:], y[2:]))
v, Q = [F(1), F(0), F(0), F(0)], [F(0), F(0), F(1), F(1)]
s = [q / 2 for q in Q]
def T(x): return [a + H(x, s) * b - H(x, v) * c - H(x, v) * H(s, s) / 2 * b for a, b, c in zip(x, v, s)]
assert T(Q) == [a + b for a, b in zip(Q, v)]
for _ in range(20):
    x, y = ([F(int(i)) for i in rng.integers(-9, 9, 4)] for _ in range(2))
    assert H(T(x), T(y)) == H(x, y)
print('transvection: Q goes to Q + v')
