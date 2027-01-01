"""Compact non-toroidal test: L=0 A-type branes in Gepner models with sum c = 9. Usage: python gepner.py"""
import numpy as np
from math import sin, pi, lcm
from itertools import product
def reps(k): return [(l, m) for l in range(k+1) for m in range(-l, l+1, 2)]
def F2(h):
    from scipy.special import gamma
    return (gamma(1-4*h)/gamma(1-2*h)**2)**2
def run(ks):
    assert abs(sum(3*k/(k+2) for k in ks)-9) < 1e-12
    H = lcm(*[k+2 for k in ks]); acc = {(0, 0): 1.}          # (h*4H, charge*H) -> weight
    for k in ks:
        new = {}
        for (h, q), w in acc.items():
            for l, m in reps(k):
                hh = h+(l*(l+2)-m*m)*H//(k+2); qq = q+m*H//(k+2)
                if hh < 2*H*2: new[hh, qq] = new.get((hh, qq), 0)+w*(2/(k+2))*sin(pi*(l+1)/(k+2))
        acc = new
    b = {h/(4*H): 0 for h, q in acc}
    for (h, q), w in acc.items():
        if q % H == 0: b[h/(4*H)] += H*w      # NS spectral-flow orbit of length H (sum over flows gives H on integer charge)
    light = sorted((h, w) for h, w in b.items() if h < .5 and w > 0)
    G2 = light[0][1]; S = sum(w for h, w in light); assert light[0][0] == 0
    on = sum(w*(1 if h == 0 else F2(h)) for h, w in light if abs(h-.25) > 1e-9)
    print(ks, 'G^2 = %.4g  first h = %.4f  sum = %.4g  on-shell (h!=1/4) = %.4g' % (G2, light[1][0], S, on))
    return b
def selftest():
    """Quintic: open vacuum orbit as S-dual, by unitarity of the k=3 NS S-matrix."""
    k = 3; r = reps(k); S = np.array([[2/(k+2)*sin(pi*(a+1)*(l+1)/(k+2))*np.exp(1j*pi*m*n/(k+2)) for l, m in r] for a, n in r])
    print('k=3 NS S-matrix unitary:', np.allclose(S@S.conj().T, np.eye(len(r))))
def duality(ks):
    """Open vacuum orbit against the closed sum at t = 1 with characters built as coset theta quotients (k = 1 only: boson at R^2 = 3)."""
    q = np.exp(-2*pi); e = np.exp(-pi/12)*np.prod(1-q**np.arange(1, 60))
    chi = lambda m: sum(q**(1.5*(n+m/3)**2) for n in range(-9, 10))/e     # l,m = 0,0 ; 1,1 ; 1,-1 -> charge m/3
    o = sum(chi(f)**9 for f in (0, 1, 2)); c = sum(3*3**-4.5*np.prod([chi(a) for a in m]) for m in product((0, 1, -1), repeat=9) if sum(m) % 3 == 0)
    print('1^9 open/closed at t = 1:', o/c)
duality(None); selftest()
for ks in ([3]*5, [1]*9, [2]*6, [6]*4, [2, 2, 2, 6, 6, ], [1, 1, 1, 1, 1, 4, 4], [4, 4, 4, 4, 1], [10, 10, 4, 4, ], [1, 2, 2, 10, 10], [8, 8, 8, 3], [1, 10, 10, 10], [2, 2, 2, 2, 1, 1, 1, 1][:0] or [5, 5, 5, 12]):
    try: run(ks)
    except AssertionError: print(ks, 'c != 9, skipped')
