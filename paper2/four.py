"""Checks the inputs of the four-dimensional theorem. Usage: python four.py"""
from fractions import Fraction as Q
from math import gcd
from itertools import combinations_with_replacement as cwr
g = lambda h: h*(1 - 2*h*h)                       # gravitational U(1) anomaly of helicity h, up to (-1)^(2h)
assert (g(Q(1))/g(Q(1, 2)), g(Q(3, 2))/g(Q(1, 2))) == (-4, -21)
A = lambda states: sum((-1)**int(2*h)*n*q*g(h) for h, n, q in states)
grav = A([(Q(3, 2), 4, Q(1, 2)), (Q(1), 6, Q(1)), (Q(1, 2), 4, Q(3, 2))])
vec = A([(Q(1), 1, Q(-1)), (Q(1, 2), 4, Q(-1, 2))])
print('anomaly: gravity', grav, ' vector', vec, ' ratio', grav/vec)
assert grav == 2*vec
# one Weyl fermion of charge q: helicity sum -q/4, two zero modes on K3; K3 has |p1/2| = 24
print('weight per unit of p1/2 =', abs(vec)*8/24, '* (N_V + 2)')
assert abs(vec)*8/24 == Q(1, 2)
F = {1: {1: 24}, 2: {1: 8, 2: 8}, 3: {1: 6, 3: 6}, 4: {1: 4, 2: 2, 4: 4}, 5: {1: 4, 5: 4},
     6: {1: 2, 2: 2, 3: 2, 6: 2}, 7: {1: 3, 7: 3}, 8: {1: 2, 2: 1, 4: 1, 8: 2}}
for N, f in F.items():                            # eta products of the CHL strings, group Gamma_0(N)
    nv, index, charges = sum(f.values()) - 2, Q(N), []
    for c in range(1, N + 1):
        if N % c == 0:
            if c > 1 and all(c % d for d in range(2, c)): index *= 1 + Q(1, c)
            k = gcd(c, N//c)
            charges += [sum(Q(N*gcd(c, d)**2*r, 24*k*c*d) for d, r in f.items())]*sum(gcd(i, k) == 1 for i in range(1, k + 1))
    assert nv + 2 == 24*sum(charges)/index and nv <= 24*sum(charges)/len(charges) - 2 and max(charges) == 1
    print('order', N, ' N_V', nv, ' charges', *charges, ' bound', 24*sum(charges)/len(charges) - 2)
# signatures (g; e_i; t cusps) with 2g-2+t+sum(1-1/e) = 1/6, t >= 1
sols = [(gg, t, e) for gg in range(3) for t in range(1, 4) for r in range(4) for e in cwr(range(2, 14), r)
        if 2*gg - 2 + t + sum(1 - Q(1, x) for x in e) == Q(1, 6)]
print('signatures of covolume pi/3 with a cusp:', sols); assert sols == [(0, 1, (2, 3))]
