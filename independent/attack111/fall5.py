"""Falloff of all slots at five points, half-plane with the poles (five.py fails near the positive axis at these z, see check5.py). Usage: python -X utf8 fall5.py"""
import os, sys
import mpmath as mp
from concurrent.futures import ProcessPoolExecutor
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path[:0] = [os.path.join(B, 'attack110'), os.path.join(B, '..', 'multiparticle')]
from five import own
from lift import kin, O
mp.mp.dps = 25


def job(a):
    i, d, s12, s13 = a
    v = []
    for r in (20.37, 40.37):
        s = kin(r * mp.expjpi(mp.mpf(d) / 180), s23=3.3, s12=s12, s13=s13)
        v.append(mp.log(abs(own(O[i], s)), 2))
    return a, float(v[1] - v[0])


if __name__ == '__main__':
    J = [(i, d, *s) for s in ((.37, .52), (-.8, -.7)) for i in range(4) for d in (90, 135, 170, 180)]
    with ProcessPoolExecutor(4) as ex:
        for (i, d, a, b), x in ex.map(job, J):
            if d == 90: print('\norder', O[i], 's23=3.3 s123=%.2f' % (3.3 + a + b), end=' : ')
            print('%d: %.2f' % (d, x), end=' | ')
