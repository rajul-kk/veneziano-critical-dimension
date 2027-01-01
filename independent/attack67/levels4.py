"""Sum rule of Theorem M from open-string levels only: forward cut of the ab + ba pairs in four dimensions. Usage: python -X utf8 levels4.py [m^2 ...]
Integrands from attack66/disc.py (alpha' = 1, no closed channel); here with d = 4 phase space and masses m^2 + level."""
import sys
from pathlib import Path
import numpy as np
from math import pi, sqrt
from scipy.special import betaln
sys.path.insert(0, str(Path(__file__).parents[1] / 'attack66'))
import disc as D


def cut(S, I, m2):
    """{(n, m): Im A/g^4 with unit-charge loop} at energy S."""
    I = {o: [D.coeff(np.exp(S * l) * X) for X in (A[0] + S * S * A[1], A[2], A[3])] for o, (l, A) in I.items()}
    out = {}
    for n in range(D.M // 4):
        for m in range(D.M // 4):
            if sqrt(m2 + n) + sqrt(m2 + m) >= sqrt(S):
                continue
            k = sqrt((S - 2 * m2 - n - m) ** 2 - 4 * (m2 + n) * (m2 + m)) / 2 / sqrt(S)
            T, U = (n + m - S) / 2 + k * sqrt(S) * D.cx, (n + m - S) / 2 - k * sqrt(S) * D.cx
            wt, wu, s2, g = D.weights(T), D.weights(U), 1 - D.cx ** 2, 0
            for (sd, se), Xs in I.items():
                A, B = (wt if sd > 0 else wu), (wu if se > 0 else wt)
                for X, f in zip(Xs, (1, k * k * s2, k ** 4 * s2 ** 2 / 2)):
                    g = g + f * np.einsum('tj,jl,tl->t', A, X[2 * n, 2 * m].real / D.RHO ** (2 * n + 2 * m), B)
            out[n, m] = 2 * k / sqrt(S) / (32 * pi) * (D.cw * g).sum()
    return out


def lightest(m2):
    """Share of the lowest full multiplet pair (level 0, 0) in the total 1/(16 pi^2 m^4)."""
    x, w = np.polynomial.legendre.leggauss(400)
    b, wb = (x + 1) / 2, w / 2
    tot = 0
    for bb, ww in zip(b, wb):
        S = 4 * m2 / (1 - bb * bb)
        t = S / 2 * (1 - bb * x)
        tot += ww * 2 * bb / (1 - bb * bb) / S ** 2 * bb / (32 * pi) * (w * S * S * np.exp(2 * betaln(t, S - t))).sum()
    return 2 / pi * tot * 16 * pi ** 2 * m2 ** 2


if __name__ == '__main__':
    print('share of level pair (0,0), full multiplet, with string form factors:')
    for m2 in (1e-3, 1e-2, .1, .25, .5, 1, 2, 4, 8):
        print("  alpha' m^2 = %-6g y^2/alpha' = %-8.4g share %.3e" % (m2, 4 * pi ** 2 * m2, lightest(m2)))
    V, VS = D.pieces('v'), D.pieces('vs')
    for m2 in map(float, sys.argv[1:] or (.15,)):
        top, tot = 12., {'v': {}, 'vs': {}}
        th = sorted({(sqrt(m2 + n) + sqrt(m2 + m)) ** 2 for n in range(12) for m in range(12)} | {top})
        th = [s for s in th if s <= top]
        x, w = np.polynomial.legendre.leggauss(3)
        for lo, hi in zip(th, th[1:]):
            if hi - lo < 1e-9:
                continue
            for xx, ww in zip(x, w):
                r = (xx + 1) / 2                        # S = lo + (hi - lo) r^2 softens the threshold
                S, jac = lo + (hi - lo) * r * r, (hi - lo) * r * ww
                for name, I in (('v', V), ('vs', VS)):
                    for nm, im in cut(S, I, m2).items():
                        tot[name][nm] = tot[name].get(nm, 0) + 2 / pi * jac * im / S ** 3 * 16 * pi ** 2 * m2 ** 2
        v, vs = (sum(tot[k].values()) for k in ('v', 'vs'))
        print("m^2 %.3g, y^2/alpha' %.3g, S < %g: v %.4f  v+s %.4f  smallest level pair v %.1e  ->  v + (1 - (v+s))/2 = %.4f"
              % (m2, 4 * pi ** 2 * m2, top, v, vs, min(tot['v'].values()), v + (1 - vs) / 2))
        print('   by highest level (v):', *('%d: %.4f' % (k, sum(c for nm, c in tot['v'].items() if max(nm) <= k)) for k in (0, 1, 2, 4)))
