"""The gluon tower in D=4 contains the N=1 c=9 vacuum module; constant without closed-channel characters. Usage: python tower.py"""
from fractions import Fraction as Q
from math import pi, exp
import numpy as np
import sympy as sp

K = 9                                         # work to q^{K/2}, in powers of w = q^{1/2}
def mul(a, b):
    c = [0]*(K+1)
    for i, x in enumerate(a):
        for j, y in enumerate(b[:K+1-i]): c[i+j] += x*y
    return c
def osc(rmin, nmin, sets):
    p = [1]+[0]*K
    for _ in range(sets):
        for r in range(rmin, K+1, 2): p = mul(p, [1]+[0]*(r-1)+[1]+[0]*(K-r))
        for n in range(nmin, K+1, 2): p = mul(p, [int(j % n == 0) for j in range(K+1)])
    return p
transverse_times_vacuum = mul(osc(1, 2, 2), osc(3, 4, 1))
no_ghost = mul(osc(1, 2, 3), [1, -1]+[0]*(K-1))            # covariant D=4: physical minus null
assert transverse_times_vacuum == no_ghost
print('tower states at alpha\' m^2 = 0,1,2,3:', transverse_times_vacuum[1::2][:4])

# direct check: rank of the Gram matrix of physical states built from D=4 oscillators, levels 1/2 and 3/2
def fock(N2):                                 # states as (sorted modes); mode = (kind, 2*level, mu)
    modes = [('b', r, m) for r in range(1, N2+1, 2) for m in range(4)]+[('a', n, m) for n in range(2, N2+1, 2) for m in range(4)]
    out = []
    def rec(i, left, cur):
        if left == 0: out.append(tuple(cur)); return
        for j in range(i, len(modes)):
            k, l, m = modes[j]
            if l <= left: rec(j+(k == 'b'), left-l, cur+[modes[j]])
    rec(0, N2, []); return out
eta = [-1, 1, 1, 1]
def ann(kind, l, mu, st):                     # apply psi_l or alpha_l (l>0) to a basis state
    out = {}
    s = 1
    for i, (k, L, m) in enumerate(st):
        if k == kind and L == l and m == mu:
            rest = st[:i]+st[i+1:]
            out[rest] = out.get(rest, 0)+(s*eta[mu] if kind == 'b' else Q(l, 2)*eta[mu])
        if k == 'b': s = -s
    return out
def cre(kind, l, mu, st):
    m = (kind, l, mu)
    if kind == 'b':
        if m in st: return {}
        b = [x for x in st if x[0] == 'b']; a = [x for x in st if x[0] == 'a']
        i = sum(x < m for x in b); return {tuple(b[:i]+[m]+b[i:]+a): (-1)**i}
    b = [x for x in st if x[0] == 'b']; a = sorted([x for x in st if x[0] == 'a']+[m]); return {tuple(b+a): 1}
def op(kind, l, mu, vec, p):
    out = {}
    for st, c in vec.items():
        r = ({st: p[mu]} if l == 0 else ann(kind, l, mu, st) if l > 0 else cre(kind, -l, mu, st))
        for k, v in r.items(): out[k] = out.get(k, 0)+c*v
    return out
def G(r, st, p, N2):                          # G_{r/2} = sum alpha_{-n} psi_{r/2+n}, metric eta (own inverse)
    out = {}
    for l in range(-N2-2, N2+r+3):
        if l % 2 == 0: continue
        a = r-l
        if a % 2: continue
        for mu in range(4):
            v = op('a', a, mu, op('b', l, mu, {st: 1}, p), p) if l > 0 else op('b', l, mu, op('a', a, mu, {st: 1}, p), p)
            for k, x in v.items(): out[k] = out.get(k, 0)+eta[mu]*x
    return out
def physical_rank(N2):
    # alpha' p^2 = -(N2-1)/2 in units with alpha_0 = p, p^2/2 + N2/2 = 1/2
    p = {1: [1, 1, 0, 0], 3: [Q(3, 2), Q(1, 2), 0, 0]}[N2]
    assert sum(e*x*x for e, x in zip(eta, p)) == 1-N2
    B = fock(N2); rows = []
    for r in (1, 3):
        if r > N2: continue
        T = fock(N2-r); idx = {s: i for i, s in enumerate(T)}
        M = sp.zeros(len(T), len(B))
        for j, st in enumerate(B):
            for k, x in G(r, st, p, N2).items(): M[idx[k], j] += sp.Rational(Q(x))
        rows.append(M)
    null = sp.Matrix.vstack(*rows).nullspace()
    def norm(s):
        n = Q(1)
        for m in set(s):
            c = s.count(m)
            for i in range(1, c+1): n *= eta[m[2]]*(i*Q(m[1], 2) if m[0] == 'a' else 1)
        return sp.Rational(n)
    W = sp.Matrix.hstack(*null); D = sp.diag(*[norm(s) for s in B]); g = W.T*D*W
    ev = np.linalg.eigvalsh(np.array(g.tolist(), float))
    return len(null), g.rank(), int((ev < -1e-9).sum())
for N2 in (1, 3):
    n, r, neg = physical_rank(N2); print(f'level {N2}/2: {n} physical, {r} after removing null, {neg} negative; expected', transverse_times_vacuum[N2])
    assert r == transverse_times_vacuum[N2] and neg == 0

# constant with positivity of total closed exchange only
def Z(t):                                     # internal trace over the vacuum module
    q = exp(-2*pi*t); n = np.arange(1, 400)
    return exp(3*pi*t/4)*(1-q**.5)*np.prod((1+q**(n-.5))/(1-q**n))
def c(t, hs=.5):
    d = hs-3/8; e = 1e-5; dZ = (Z(t+e)-Z(t-e))/(2*e)
    return ((2*pi*d/t**2)*Z(t)-dZ)*t**2/(2*pi*hs)*exp(-3*pi/(4*t))
ts = np.linspace(.1, (8*.125/3)**.5, 300); v = [c(t) for t in ts]; i = int(np.argmax(v))
print('constant from positivity of closed exchange alone: c = %.4g at t = %.3f (t_max = %.3f)' % (v[i], ts[i], ts[-1]))
from math import gamma
F2 = lambda h: (gamma(1-4*h)/gamma(1-2*h)**2)**2
hs = [x for x in np.linspace(0, .49799, 200001) if abs(x-.25) > 1e-9]
r = max(((.498-h)/.498)*exp(-4*pi*h)/F2(h) for h in hs)
print("on-shell version: c' = %.4g, largest w/F^2 = %.4f (must be <= 1)" % (c(.5, .498), r)); assert r <= 1+1e-12
print("M_s threshold at alpha = .022: %.3g GeV" % (.022*(8*pi*c(.5, .498))**.5*2.435e18))
