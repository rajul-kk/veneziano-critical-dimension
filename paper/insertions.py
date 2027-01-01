"""Five-point insertions of leg 1 when legs 2, 3 are boosted with leg 1 at rest. Usage: python -X utf8 insertions.py (about a minute)"""
from concurrent.futures import ProcessPoolExecutor
import mpmath as mp
mp.mp.dps = 25
FIX = (1, 2, 3, 4, 5)
pairs = lambda o: [(o[i], o[(i + 1) % 5]) for i in range(5)]
k = lambda i, j: (min(i, j), max(i, j))


def own(o, s):
    """Disk integral with the Parke-Taylor factor of its own ordering; rotate so that the 3F2 excess is largest."""
    X = [s[k(*p)] for p in pairs(o)]
    r = max(range(5), key=lambda i: mp.re(X[i]))
    a, b, c, d, e = [X[(r + 1 + i) % 5] for i in range(5)]      # X12, X23, X34, X45, X51=e
    B = lambda x, y: mp.gammaprod([x, y], [x + y])
    # sum the 3F2 at 1 directly with a tail expansion
    A1, A2, A3, B1, B2 = a, d, b + c - e, a + b, c + d
    return B(a, b) * B(c, d) * f32(A1, A2, A3, B1, B2)


def f32(a, b, c, d, e, N=60):
    """3F2(a,b,c;d,e;1) with Thomae shifts until the excess is large, then the plain sum."""
    s = d + e - a - b - c
    best = None
    for x, y, z in ((a, b, c), (b, a, c), (c, a, b)):           # 3F2 = G(d)G(e)G(s)/(G(x)G(s+y)G(s+z)) 3F2(d-x,e-x,s;s+y,s+z)
        if best is None or mp.re(x) > mp.re(best[0]):
            best = (x, y, z)
    x, y, z = best
    if mp.re(x) > mp.re(s) and mp.re(x) > 0:
        pre = mp.gammaprod([d, e, s], [x, s + y, s + z])
        a, b, c, d, e, s = d - x, e - x, s, s + y, s + z, x
    else:
        pre = 1
    t, tot, n = mp.mpc(1), mp.mpc(0), 0
    M = 1500
    part = []
    while n < 8 * M:
        tot += t
        t *= (a + n) * (b + n) * (c + n) / ((d + n) * (e + n) * (n + 1))
        n += 1
        if n in (M, 2 * M, 4 * M, 8 * M):
            part.append(tot)
    for j in range(3):                                          # Richardson: tail ~ n^(-s-j)
        q = mp.mpf(2) ** (-(s + j))
        part = [(part[i + 1] - q * part[i]) / (1 - q) for i in range(len(part) - 1)]
    return pre * part[0]


def Z(o, s):
    """Disk integral over ordering o with the fixed Parke-Taylor factor (12345)."""
    s = dict(s)
    for p in pairs(FIX): s[k(*p)] -= 1
    for p in pairs(o): s[k(*p)] += 1
    pos = {l: i for i, l in enumerate(o)}
    sg = 1
    for a, b in pairs(FIX): sg *= 1 if pos[a] > pos[b] else -1
    for a, b in pairs(o): sg *= 1 if pos[a] > pos[b] else -1
    return sg * own(o, s)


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
