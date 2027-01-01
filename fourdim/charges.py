"""Cusp charges for the 42 CHL classes and 22 island shapes: is each 0 or 1/q? Usage: python charges.py"""
import re
from collections import Counter
from fractions import Fraction as Q
from math import gcd, lcm
from pathlib import Path
txt = (Path(__file__).parents[1]/'independent/attack117/four_tests.out').read_text()
shapes = [dict((int(a), int(b)) for a, b in re.findall(r'(\d+)\^(-?\d+)', l.split('N_V')[0]))
          for l in txt.splitlines() if 'N_V=' in l]
def charges(f):
    """Orders at the cusps of Gamma_0(N) in the local parameter, one (denominator, charge) per cusp."""
    N = lcm(*f)
    out = []
    for c in (c for c in range(1, N+1) if N % c == 0):
        k = gcd(c, N//c)
        n = sum(Q(N*gcd(c, d)**2*r, 24*k*c*d) for d, r in f.items())
        out += [n]*sum(gcd(i, k) == 1 for i in range(1, k+1))
    return N, out
tot = Counter(); bad = []
for f in shapes:
    N, cs = charges(f); tot.update(cs)
    if any(n < 0 or (n and n.numerator != 1) for n in cs): bad.append((f, cs))
    assert max(cs) > 0
print(len(shapes), 'shapes; charges:', {str(k): v for k, v in sorted(tot.items())}); print('not 0 or 1/q:', bad)
