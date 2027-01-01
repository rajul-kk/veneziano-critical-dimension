"""Common-kinematics tests of T3 and of the string Kleiss-Kuijf formula at five points, disk integrals continued with 3F2(1). Usage: python -X utf8 five.py (about a minute); 'deep' for one more ordering"""
import sys
import mpmath as mp
mp.mp.dps = 15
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


def kin(z, r):
    """Massless five-point invariants on the boost orbit; r fixes everything but z."""
    s34, s35, s45, b3, b4, c3, c4, d3, d4 = r
    s = {(3, 4): s34, (3, 5): s35, (4, 5): s45, (1, 2): s34 + s35 + s45}
    s[2, 3], s[2, 4] = c3 * z + b3 + d3 / z, c4 * z + b4 + d4 / z
    s[2, 5] = -s[1, 2] - s[2, 3] - s[2, 4]
    s[1, 3] = -s34 - s35 - s[2, 3]
    s[1, 4] = -s34 - s45 - s[2, 4]
    s[1, 5] = -s35 - s45 - s[2, 5]
    return s


if __name__ == '__main__':
    if 'deep' in sys.argv:                                      # the ordering with 1 after leg 4 at Lorentzian signs, from adjacent orderings
        r = (-.37, 1.15, .93, .21, .13, .9, .8, .4, .2)
        e = lambda x: mp.exp(1j * mp.pi * x)
        def shifted(s, sgn):                                    # Z for fixed (12345), 1 after leg 4
            a = e(sgn * (s[2, 3] + s[2, 4] + s[3, 4]))
            return a * (e(sgn * (s[3, 5] + s[4, 5])) * Z((2, 1, 4, 3, 5), s) + e(sgn * s[4, 5]) * Z((2, 1, 4, 5, 3), s) + Z((2, 1, 5, 4, 3), s))
        s = kin(.8j + .1, r)
        print('two-leg formula ratio', mp.nstr(Z((2, 3, 4, 1, 5), s) / shifted(s, 1), 8))
        Y = (4, 8, 16)
        L = [mp.log(abs(shifted(kin(1j * y, r), 1))) for y in Y]
        sol = mp.lu_solve(mp.matrix([[-mp.pi * y, mp.log(y), 1] for y in Y]), mp.matrix(L))
        print('rate/pi = %.4f (1.70), power %.2f' % (sol[0], sol[1]))
        for y in Y:
            print(y, 'direct/formula', mp.nstr(Z((2, 3, 4, 1, 5), kin(1j * y, r)) / shifted(kin(1j * y, r), 1), 6))
        sys.exit()
    P = [('s_ij>0', (.31, .42, .53, .17, -.23, 1., .7, .2, .3)),
         ('s_ij>0', (.77, .28, .64, -.41, .36, .6, 1.1, .5, .1)),
         ('Lorentzian signs s34<0', (-.37, 1.15, .93, .21, .13, .9, .8, .4, .2))]
    e = lambda x: mp.exp(1j * mp.pi * x)
    for name, r in P:
        c3, c4 = r[5], r[6]
        s = kin(.8j + .1, r)
        O = [(1, 2, 3, 4, 5), (2, 1, 3, 4, 5), (2, 3, 1, 4, 5), (2, 3, 4, 1, 5)]
        S = [0, s[1, 2], s[1, 2] + s[1, 3], s[1, 2] + s[1, 3] + s[1, 4]]
        v = [Z(o, s) for o in O]
        for g in (1, -1):
            w = sum(e(g * x) * y for x, y in zip(S, v))
            print(name, 'monodromy residual', mp.nstr(abs(w) / max(abs(e(g * x) * y) for x, y in zip(S, v)), 3))
        kk = e(s[2, 3]) * (e(s[3, 4] + s[3, 5]) * Z((2, 1, 3, 4, 5), s) + e(s[3, 5]) * Z((2, 1, 4, 3, 5), s) + Z((2, 1, 4, 5, 3), s))
        print('   KK formula: ratio A(2,3,1,4,5)/rhs =', mp.nstr(v[2] / kk, 6))
        for o, C in zip(O, (0, 0, c3, c3 + c4)):
            for sg in (1, -1):
                Y = (4, 8, 16)
                L = [mp.log(abs(own(o, kin(sg * 1j * y, r)))) for y in Y]
                M = mp.matrix([[-mp.pi * y, mp.log(y), 1] for y in Y])
                sol = mp.lu_solve(M, mp.matrix(L))
                print('  ', o, '%+di y' % sg, 'rate/pi = %.4f (C_j = %.2f), power = %.2f (s12 = %.2f)' % (sol[0], C, sol[1], r[0] + r[1] + r[2]))
