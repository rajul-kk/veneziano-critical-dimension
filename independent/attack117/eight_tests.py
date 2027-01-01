"""Rechecks the numbers of the section on eight dimensions. Usage: python eight_tests.py"""
from fractions import Fraction as Q
from itertools import product, combinations
import random
import numpy as np
R = [tuple(2*s*(i == a)+2*t*(i == b) for i in range(8)) for a, b in combinations(range(8), 2) for s in (1, -1) for t in (1, -1)]
R += [s for s in product((1, -1), repeat=8) if np.prod(s) == 1]
R = np.array(R)/2; assert len(R) == 240
x = np.random.default_rng(0).normal(size=8); n = x@x
print('E8 half sums: 6th power', round(((R@x)**6).sum()/2/n**3, 9), ' square', round(((R@x)**2).sum()/2/n, 9))
v = np.array([[0,0,1,0,1,0,0],[-1,-1,0,-1,0,0,1],[1,1,-1,1,0,0,0],[0,0,0,-1,1,1,1]])
G = v@v.T; print('D7 Gram', G.tolist(), 'det', round(np.linalg.det(G)), 'mod 8 =', round(np.linalg.det(G)) % 8, 'orthogonal', (v[:, 0]-v[:, 1]).tolist())
assert round(np.linalg.det(G)) % 8 == 1 and all(G[i, i] % 2 == 0 for i in range(4))
for N in (7, 8): print('N', N, 'coefficients', 48*(N-1)+24-2*N*(N-1), 24-2*N, 'left', 248+N)
# N_V=11: maximise s_E under both relations with 0<=s1,s2<=1
best = 0
for b in np.linspace(.01, .7071, 400):
    # s2 = sE (b^-2-2)/(4b), s1 = 30 sE/b - 4 s2
    s2 = (b**-2-2)/(4*b); s1 = 30/b-4*s2
    if s1 < -1e-12: continue
    best = max(best, 504*min(1/max(s1, 1e-300), 1/max(s2, 1e-300)))
print('N_V=11: 504 D at most', best, ' needed 257')
# N=7, odd p: scale c must be compared at a second prime since 2 is a nonsquare unit e.g. at 3, 5
print('2 is a square mod', [p for p in (3, 5, 7, 11, 13, 17) if pow(2, (p-1)//2, p) == 1], 'only: Z_p^7(2) != Z_p^7 at the others')
