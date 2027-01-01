"""Solves 248 + dim G = 24 (C + 1), all components with hv/k = C, for total rank up to 26 (zero U(1) factors)."""
from fractions import Fraction as Q
from functools import lru_cache
R = 26
comps = []   # name, rank, dim, dual Coxeter, long/short ratio
for n in range(1, R + 1):
    comps.append((f'A{n}', n, n*n + 2*n, n + 1, 1))
    if n >= 2: comps.append((f'C{n}', n, 2*n*n + n, n + 1, 2))
    if n >= 3: comps.append((f'B{n}', n, 2*n*n + n, 2*n - 1, 2))
    if n >= 4: comps.append((f'D{n}', n, 2*n*n - n, 2*n - 2, 1))
comps += [('E6', 6, 78, 12, 1), ('E7', 7, 133, 18, 1), ('E8', 8, 248, 30, 1), ('F4', 4, 52, 9, 2), ('G2', 2, 14, 4, 3)]
print('single simple factor, level 1:', [(c[0], c[2] + 248, 24*(c[3] + 1)) for c in comps if c[2] + 248 == 24*(c[3] + 1)])
def solve(levels, extra):
    """extra(level p): allowed levels k for a component of given ratio."""
    out = {}
    Cs = {Q(c[3], k) for c in comps for k in levels}
    for C in Cs:
        need = 24*(C + 1) - 248
        if need <= 0 or need.denominator != 1: continue
        need = int(need)
        L = [(f'{c[0]}' + (f'_{k}' if k > 1 else ''), c[1], c[2]) for c in comps for k in levels if Q(c[3], k) == C and extra(c, k)]
        def rec(i, r, d, acc):
            if d == 0: out.setdefault(sum(x[1] for x in acc), []).append((str(C), '+'.join(x[0] for x in acc))); return
            if i == len(L): return
            m = 0
            while m*L[i][2] <= d and m*L[i][1] <= r:
                rec(i + 1, r - m*L[i][1], d - m*L[i][2], acc + [L[i]]*m); m += 1
        rec(0, R, need, [])
    return out
print('simply laced, level 1:', solve([1], lambda c, k: c[4] == 1))
for p in (2, 3, 5, 7):
    s = solve([1, p], lambda c, k: (c[4] in (1, p) and k == 1) or (c[4] == 1 and k == p))
    print('level', p, s)
