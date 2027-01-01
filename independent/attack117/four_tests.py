"""Tests N_V+2 = 8 pi m/v on the CHL classes of 1504.07260 and the islands of 2611.37764. Usage: python four_tests.py"""
from fractions import Fraction as Q
from math import gcd
import re
# weight per p1/2 = 24 on K3, second route: Maxwell weights ((chi+sigma)/4,(chi-sigma)/4) and Dirac index 2
chi, sig = 24, 16
photon = Q(sig, 2)                                  # difference of holomorphic and antiholomorphic weight
gaugini = 4*2*Q(1, 2)                               # 4 fermions, 2 zero modes, charge 1/2
gravitino_index = 21*2                              # |index| of Rarita-Schwinger incl. ghosts, relative to 2 for Dirac
grav = 4*Q(1, 2)*gravitino_index - 6*photon - 4*2*Q(3, 2)
print('weight on K3: vector', photon+gaugini, ' gravity', grav, ' per p1/2:', (photon+gaugini)/24, grav/24)
assert (photon+gaugini, grav) == (12, 24)

CHL = '''1^24;1^8 2^8;1^6 3^6;1^4 2^2 4^4;1^4 5^4;1^2 2^2 3^2 6^2;1^3 7^3;1^2 2^1 4^1 8^2;1^2 11^2;1 2 7 14;1 3 5 15;2^12;3^8;4^6;2^4 4^4;6^4;
2^2 10^2;2 4 6 12;2^3 6^3;4^2 8^2;1^8 2^-8 4^8;1^4 2^-2 4^-2 8^4;2^4 4^-4 8^4;1^3 3^-2 9^3;1^2 2^-2 3^2 4^2 6^-2 12^2;
1^4 2 3^-4 6^5;1^5 2^-4 3 6^4;1^2 2 5^-2 10^3;1^3 2^-2 5 10^2;1 2^2 3 4^-2 12^2;1^2 3^-2 4 6^2 12;
1^-8 2^16;1^-3 3^9;1^-4 2^6 4^4;2^-4 4^8;1^-1 5^5;1^-4 2^5 3^4 6;1^-2 2^4 3^-2 6^4;1^-1 2^-1 3^3 6^3;1^-2 2^3 4 8^2;1^-2 2^3 5^2 10;1^-2 2^2 3^2 4 12'''
ISL = '''1^-4 2^10 4^-4;1^-2 2 3^6 6^-3;1^-3 2^6 3 6^-2;1^6 2^-3 3^-2 6;1^-2 2^3 4^3 8^-2;1^4 2^-2;1^3 3^-1;1^-1 2 3^-1 4^2 6^3 12^-2;
1^-2 2^3 3^2 4^-1 6 12^-1;1^2 2 3^-2 4^-1 6^3 12^-1;1^-1 2^-1 3^3 4^3 6^-1 12^-1;1^3 2^-3 3^-1 4^3 6 12^-1;1^2 2^-1 3^2 6^-1;1^2 2^-1 7^2 14^-1;
1^-1 3^2 5^2 15^-1;1 2 3^-1 9^2 18^-1;1^-1 2 4 5 10 20^-1;1 4 5^-1 10^2 20^-1;1^-1 2 3 8 12 24^-1;1 3^-1 6 8 12 24^-1;1 2^-1 6 10 15 30^-1;1 23'''
parse = lambda s: {int(a): int(b or 1) for a, b in re.findall(r'(\d+)(?:\^(-?\d+))?', s)}
phi = lambda n: sum(gcd(i, n) == 1 for i in range(1, n+1))
def data(m):
    N = max(m)
    while not all(N % a == 0 for a in m): N += max(m)
    # Gamma_0(M) with |eta quotient| invariant always holds for M = lcm of the a
    idx = N
    for p in range(2, N+1):
        if N % p == 0 and all(p % r for r in range(2, p)): idx = idx*(p+1)//p
    cusps = [(c, phi(gcd(c, N//c)), Q(N, 24*gcd(c, N//c)*c)*sum(Q(gcd(c, a)**2*e, a) for a, e in m.items())) for c in range(1, N+1) if N % c == 0]
    return N, idx, cusps, sum(k*o for _, k, o in cusps)
def balanced(m):
    n = min(m)*max(m); return all(n % a == 0 and m.get(n//a, 0) == e for a, e in m.items())
for name, L, nv in (('CHL', CHL, None), ('islands', ISL, 0)):
    print(name); shapes = [parse(s) for s in L.replace('\n', '').split(';')]; print(len(shapes))
    for m in shapes:
        w = Q(sum(m.values()), 2); NV = 2*w-2
        if nv is not None: assert NV == nv
        N, idx, cusps, tot = data(m)
        assert tot == w*idx/12 and all(o >= 0 for _, _, o in cusps)
        fr = tot/2 if balanced(m) and N > 1 else None
        nonint = [str(o) for _, _, o in cusps if o.denominator > 1]
        print(f"{' '.join(f'{a}^{e}' for a, e in m.items()):38} N_V={NV} level {N} index {idx} m={tot}"
              + (f' with Fricke {fr}' if fr is not None and max(m)*min(m) == N else '') + (f' non-integral charges {nonint}' if nonint else '')
              + (' zero charge cusp' if any(o == 0 for _, _, o in cusps) else ''))
