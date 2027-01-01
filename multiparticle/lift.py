"""Five-point check of LIFT.md: boost legs 2, 3 with leg 1 at rest. Usage: python -X utf8 lift.py (about a minute)"""
import os
import sys
from concurrent.futures import ProcessPoolExecutor
import mpmath as mp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'independent', 'attack110'))
from five import Z, own
mp.mp.dps = 25
O = [(1, 2, 3, 4, 5), (2, 1, 3, 4, 5), (2, 3, 1, 4, 5), (2, 3, 4, 1, 5)]
e = lambda x: mp.exp(1j * mp.pi * x)


def kin(z, s23=4.3, s12=.37, s13=.52, s14=-.29, s24=.33):
    """Invariants with every s_1j and s_23 fixed; s_34 = z + ... grows, s_24 = -z + ..."""
    s = {(1, 2): s12, (1, 3): s13, (1, 4): s14, (1, 5): -s12 - s13 - s14, (2, 3): s23}
    s[4, 5] = s12 + s13 + s23
    s[3, 4] = z + .21 + .4 / z
    s[2, 4] = -s14 - s[4, 5] - s[3, 4]
    s[2, 5] = -s12 - s23 - s[2, 4]
    s[3, 5] = -s13 - s23 - s[3, 4]
    return s


def slots(s):
    return [0, s[1, 2], s[1, 2] + s[1, 3], s[1, 2] + s[1, 3] + s[1, 4]]


def sat(o, s):
    """Satellite: the same disk integral with all five planar exponents raised by 2."""
    p = {tuple(sorted((o[i], o[(i + 1) % 5]))): s[tuple(sorted((o[i], o[(i + 1) % 5])))] + 2 for i in range(5)}
    return own(o, p)


def job(a):
    kind, r, deg = a
    z = r * mp.expjpi(mp.mpf(deg) / 180)
    s = kin(z)
    f = Z if kind == 'string' else sat
    v = [f(o, s) for o in O]
    w = sum(e(x) * y for x, y in zip(slots(s), v))
    return a, [float(mp.log(abs(y), 10)) for y in v], float(abs(w) / max(abs(y) for y in v))


if __name__ == '__main__':
    J = [(k, r, d) for k in ('string', 'satellite') for d in (0, 60, 90, 150, 180) for r in (8.82, 17.82)]
    with ProcessPoolExecutor(4) as ex:
        R = {a: (v, w) for a, v, w in ex.map(job, J)}
        for k in ('string', 'satellite'):
            print(k, '| power of |z| for leg 1 in slots 1..4, and |W|/largest term')
            for d in (0, 60, 90, 150, 180):
                (v1, w1), (v2, w2) = R[k, 8.82, d], R[k, 17.82, d]
                print('  arg z = %3d' % d, ' '.join('%6.2f' % ((b - a) / float(mp.log(17.82 / 8.82, 10))) for a, b in zip(v1, v2)), '  %.1e %.1e' % (w1, w2))
