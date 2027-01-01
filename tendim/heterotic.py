"""Checks for HETEROTIC.md, exact: python -B -X utf8 heterotic.py"""
from itertools import combinations, combinations_with_replacement, product

import sympy as sp

# Lemma 1, step 3: homogeneous solutions T of D_[e T_a]bcd = 0 on SO(N,1)/SO(N); direction 0 is the radius.
for N in (2, 3, 4):
    T = {a: sp.Symbol('T%d%d%d%d' % a) for a in combinations_with_replacement(range(N), 4)}

    def get(*a):
        return T[tuple(sorted(a))]

    def grad(e, a):
        """D_e T: zero along the radius, the rotation J_e0 along e."""
        if e == 0:
            return 0
        swap = {0: (e, 1), e: (0, -1)}
        return sum(swap[x][1] * get(*a[:p], swap[x][0], *a[p + 1:]) for p, x in enumerate(a) if x in swap)

    eqs = [grad(e, (a, *b)) - grad(a, (e, *b)) for e, a in combinations(range(N), 2) for b in product(range(N), repeat=3)]
    null = sp.linear_eq_to_matrix(eqs, list(T.values()))[0].nullspace()
    delta = sp.Matrix([sum((a[0] == a[i]) * (a[j] == a[k]) for i, j, k in ((1, 2, 3), (2, 1, 3), (3, 1, 2))) for a in T])
    assert len(null) == 1 and sp.Matrix.hstack(null[0], delta).rank() == 1
print('the tree coefficient is c delta_(ab delta_cd): N = 2, 3, 4')

# Theorem: gamma = beta K from d = -K/(t(1 + beta t)); with gamma g^2 = K^2 and beta = 1/m1^2.
t, K, b, g2, w, K1, K2 = sp.symbols('t K beta g2 w K1 K2', positive=True)
gamma = sp.limit(-K / (t * (1 + b * t)) + K / t, t, 0)
assert sp.solve(sp.Eq(gamma * g2, K**2), b) == [K / g2]
print('beta = K/g^2, so m1^2 = g^2/kappa^2')

# Two strings mixed: gamma - K^2 is a variance.
mix = w * K1**2 + (1 - w) * K2**2 - (w * K1 + (1 - w) * K2)**2
assert sp.expand(mix - w * (1 - w) * (K1 - K2)**2) == 0
print('mixtures: gamma - K^2 = w(1 - w)(K1 - K2)^2')
