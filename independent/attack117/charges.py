"""Largest R^2 charge per cusp of the 42 CHL and 22 island eta quotients for Gamma_0(M) and Gamma_1(M). Usage: python charges.py"""
import io, contextlib
from fractions import Fraction as Q
from math import gcd, lcm
with contextlib.redirect_stdout(io.StringIO()):
    from four_tests import CHL, ISL, parse, data
for name, L in (('CHL', CHL), ('islands', ISL)):
    res = []
    for s in L.replace('\n', '').split(';'):
        m = parse(s); lam = min(m) if name == 'CHL' and s.strip() != '2^-4 4^8' else 1  # that class has lambda = 1
        N, idx, cusps, tot = data(m)                       # lcm level
        M = N*(lam if lam > 1 else 1)                      # level N*lambda of 1504.07260, never below the lcm
        c0, c1 = [], []
        for c in range(1, M+1):
            if M % c: continue
            k = gcd(c, M//c)
            o = Q(M, 24*k*c)*sum(Q(gcd(c, a)**2*e, a) for a, e in m.items())
            c0 += [o]*sum(gcd(i, k) == 1 for i in range(1, k+1))
            r = Q(gcd(c*c, M), c)                          # width ratio Gamma_1 / Gamma_0
            c1.append(o*(1 if M == 4 else r))              # Gamma_1(4) = Gamma_0(4) in PSL
        res.append((max(c0), max(c1), s, sum(c0)/len(c0)))
    print(name, 'max charge Gamma_0:', max(r[0] for r in res), ' Gamma_1:', max(r[1] for r in res))
    print('  above 1:', [(r[2], str(r[0]), str(r[1])) for r in res if max(r[:2]) > 1])
    print('  averages:', sorted({str(r[3]) for r in res}))
