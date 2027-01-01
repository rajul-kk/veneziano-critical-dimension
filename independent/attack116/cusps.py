"""Quotients of U+U+<b> at rational null planes for b=9/16: they are not all <b>. Usage: python cusps.py"""
from fractions import Fraction as F
from math import gcd
b=F(9,16)
# lattice U+<b>, v=3e-6f+8g primitive null; quotient of its orthogonal complement
v=(3,-6,8); G=lambda x,y:x[0]*y[1]+x[1]*y[0]+b*x[2]*y[2]
assert G(v,v)==0 and gcd(gcd(3,6),8)==1
n=set()
R=range(-40,41)
for x in R:
    for y in R:
        for z in R:
            if G(v,(x,y,z))==0: n.add(G((x,y,z),(x,y,z)))
n.discard(0); print('b =',b,' generator norm at the other cusp =',min(n)); assert min(n)==F(1,4)
