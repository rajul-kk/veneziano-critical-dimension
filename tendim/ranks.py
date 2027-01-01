"""Checks for Theorems WW and XX of RANKS.md: a second cusp, the numbers of vector multiplets that are left, and the lattices G of XX. Usage: python -B -X utf8 ranks.py (seconds)"""
from itertools import combinations, product
import numpy as np

# WW: the genus of Z^9 contains E8 + Z, seen from the null vector (3, -3; 1^6, -2^3) of U + Z^9
z = np.array([1] * 6 + [-2] * 3)
r = 3
assert z @ z == 2 * r * r
count = {}
for y in product((-1, 0, 1), repeat=9):             # vectors of Z^9 orthogonal to z mod r, shifted by multiples of z / r
    y = np.array(y)
    if (y @ z) % r == 0:
        for j in range(-3, 4):                      # j labels the coset; the neighbour is spanned by z/r and these y
            w = 3 * y + j * z
            q = w @ w
            if q in (9, 18):
                count.setdefault(q // 9, set()).add(tuple(w))
assert {int(a): len(b) for a, b in count.items()} == {1: 2, 2: 240}
print('WW: neighbour of Z^9 has vectors of norm 1, 2:', {int(a): len(b) for a, b in sorted(count.items())}, 'as E8 + Z')

for k in (1, 2):
    pairs = [(p, s) for p in range(2 ** k + 1) for s in range(2 ** k + 1 - p)]
    one = {N for N in range(3, 17) for p, s in pairs if 2 * N + s + 2 ** (6 - k) * p == 32}
    one = {N for N in one if N <= 10 or N == 16} | {8}          # 12 needs F4, so k >= 3
    two = {1 + 1, 1 + 8, 8 + 8}                                # B2, G2, F4 need k >= 3
    left = sorted(N + k for N in one | two if N >= 4)
    parity = [N for N in left if N % 2 == k % 2]
    assert parity == [k + 8, k + 16]
    print('WW: d = %d: N_V <= %d or %s; with parity %s' % (10 - k, k + 3, left, parity))

# XX, step 3: G = {x in E8 : (x,u) = (x,v) = 0 mod l} contains q and is not a rescaled E8
E = [tuple(2 * (a * (i == p) + b * (i == q)) for i in range(8)) for p, q in combinations(range(8), 2) for a, b in product((1, -1), repeat=2)]
E = np.array(E + [v for v in product((1, -1), repeat=8) if np.prod(v) == 1])       # twice the roots of E8
q = E[0]
sums = np.unique((E[:, None] + E[None]).reshape(-1, 8), axis=0)
sums = sums[sums @ q == 0]
for l in (2, 3):
    c = sums[(sums * sums).sum(1) == 8 * l]                 # norm 2l
    pair = None
    for u in c:
        for v in c[(c @ u // 4) % l == 0]:
            images = {tuple((E @ (a * u + b * v) // 4) % l) for a, b in product(range(l), repeat=2)}
            if len(images) == l * l:                        # u, v independent mod l, so the index is l^2 and det G = l^4
                pair = u, v
                break
        if pair:
            break
    u, v = pair
    n = int((((E @ u // 4) % l == 0) & ((E @ v // 4) % l == 0)).sum())
    assert 0 < n < 240
    print('XX: l = %d: G has determinant %d and %d roots of norm 2, so it is not E8' % (l, l ** 4, n))
