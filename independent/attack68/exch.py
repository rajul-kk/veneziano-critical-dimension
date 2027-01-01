"""Growth rate of |sin(pi c) F21| in the flat-singularity example of EXCHANGE.md. Usage: python -X utf8 exch.py"""
import sys
sys.path.insert(0, '../../tendim')
from exchange import *
a = mp.mpf('.3'); mp.mp.dps = 40
def F21(b):   # rotate the contour in y = (1-z)/z: z = 1/(1+y), dz z^(c-1)(1-z)^b = -dy (1+y)^(-1-c-b) y^b; ray arg y = th < 3pi/4, inside analyticity
    c = -a - b; s = 1 if mp.im(b) > 0 else -1
    th = s * mp.mpf(TH)
    e = mp.expj(th)
    g = lambda t: mp.exp(t * (b + 1)) * mp.exp(1j * th * (b + 1)) * (1 + mp.exp(t) * e) ** (-1 - c - b) * flat(u_of(1 / (1 + mp.exp(t) * e)))
    L = mp.linspace(-30, 30, 61)
    return mp.quad(g, L)
for y in (6, 12):
    b = mp.mpc('-.5', y)
    TH = 0; v0 = F21(b); TH = '1.8'; v1 = F21(b)
    print('contour check', y, mp.nstr(abs(v0), 8), mp.nstr(abs(v1), 8), mp.nstr(abs(deformed(a, b)[1]), 8), flush=True)
TH = '2.2'
old = None
for y in (6, 9, 12, 18, 24, 36, 48, 72, 96):
    b = mp.mpc('-.5', y)
    v = mp.log(abs(sin(a + b) * F21(b)))
    v2 = mp.log(abs(F21(b)))
    print(y, 'ln|sin F21| = %s' % mp.nstr(v, 6), '' if old is None else 'local rate/pi %s' % mp.nstr((v - old[1]) / (y - old[0]) / mp.pi, 4), flush=True)
    old = y, v
