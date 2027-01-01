"""Tests Proposition 2: modes of A, R, L, Q=B G act on the odd states of 2 fermions x N=1 c=9 vacuum module without a second lowest state. Usage: python generate.py"""
from fractions import Fraction as Q
from functools import lru_cache
import sympy as sp

C = 9
# internal states: words of modes (kind, 2*mode) acting on the vacuum; kind 'G' or 'L'; ordered basis L_{-n}.. G_{-r}.. with n>=2, r>=3/2
def basis(N):                                 # N = 2*level
    out = []
    def L(left, mx, cur):
        G(left, 99, cur)
        for n in range(min(mx, left), 3, -1):
            if n % 2 == 0: L(left-n, n, cur+[('L', -n)])
    def G(left, mx, cur):
        if left == 0: out.append(tuple(cur)); return
        for r in range(min(mx, left), 2, -1):
            if r % 2: G(left-r, r-1, cur+[('G', -r)])
    L(N, N, []); return out
@lru_cache(None)
def vev(w):                                   # vacuum expectation value of a word of modes (doubled indices)
    if not w: return Q(1)
    k, m = w[-1]
    if m >= (-1 if k == 'G' else -2): return Q(0)
    i = next((i for i in range(len(w)-1, -1, -1) if w[i][1] > 0), None)
    if i is None or sum(x[1] for x in w): return Q(0)
    a, b, rest = w[i], w[i+1], (w[:i], w[i+2:])
    sign = -1 if a[0] == b[0] == 'G' else 1
    tot = sign*vev(rest[0]+(b, a)+rest[1])
    m, n = Q(a[1], 2), Q(b[1], 2); s = a[1]+b[1]
    if a[0] == b[0] == 'L': c, k, cen = m-n, 'L', Q(C, 12)*(m**3-m)
    elif a[0] == b[0] == 'G': c, k, cen = Q(2), 'L', Q(C, 3)*(m*m-Q(1, 4))
    elif a[0] == 'L': c, k, cen = m/2-n, 'G', 0
    else: c, k, cen = m-n/2, 'G', 0
    if c: tot += c*(vev(rest[0]+((k, s),)+rest[1]) if (k, s) != ('L', 0) else h0(rest[1])*vev(rest[0]+rest[1]))
    if s == 0 and cen: tot += cen*vev(rest[0]+rest[1])
    return tot
def h0(right): return Q(-sum(x[1] for x in right), 2)
def adj(w): return tuple((k, -m) for k, m in reversed(w))
MAX = 10                                      # doubled level
B = {N: basis(N) for N in range(MAX+1)}
Gram = {N: sp.Matrix(len(B[N]), len(B[N]), lambda i, j: sp.Rational(vev(adj(B[N][i])+B[N][j]))) for N in B}
Inv = {N: Gram[N].inv() if B[N] else None for N in B}
def act(mode, N):                             # matrix of a mode from level N to N - mode
    M = N-mode[1]
    if M < 0 or M > MAX or not B[N] or not B[M]: return None
    return Inv[M]*sp.Matrix(len(B[M]), len(B[N]), lambda i, j: sp.Rational(vev(adj(B[M][i])+(mode,)+B[N][j])))
print('internal states per level 0,1/2,...:', [len(B[N]) for N in B], ' Gram matrices positive:', all(Gram[N].is_positive_definite for N in B if B[N]))
# lowest states |q> x w: conditions from the proof
found = []
for N in range(MAX+1):
    if not B[N]: continue
    for q in range(0, 5):
        if (q+N) % 2 == 0: continue           # total fermion number must be odd
        rmin = 3-2*q if q else 3              # doubled: G_r w = 0 for r >= 3/2 - q (q >= 1), r >= 3/2 (q = 0)
        ms = [act(('L', 2*m), N) for m in range(1, N//2+1)]+[act(('G', r), N) for r in range(rmin, N+1, 1) if r % 2]
        ms = [m for m in ms if m is not None]
        null = sp.Matrix.vstack(*ms).nullspace() if ms else sp.eye(len(B[N])).columnspace()
        if null: found.append((q, Q(N, 2), len(null)))
print('lowest states (fermion charge, internal level, number):', [(q, str(l), n) for q, l, n in found])
assert found == [(1, 0, 1)]
