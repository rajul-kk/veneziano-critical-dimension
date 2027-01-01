"""Strict Regge test of A(AAphiphi) at m^2 = -1 (remarks to Theorem 16): python strict.py string | limit | search r D fit top size"""
import sys
from fractions import Fraction as F
from math import log


def mul(p, q):
    out = [F(0)]*(len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i+j] += x*y
    return out


def add(p, q, c=1):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else F(0)) + c*(q[i] if i < len(q) else F(0)) for i in range(n)]


diff = lambda p: [i*v for i, v in enumerate(p)][1:] or [F(0)]


def harmonics(top, d, w):
    """Monic Gegenbauer polynomials in u, with |k|^2 |k'|^2 = w, in d space dimensions."""
    H = [[F(1)], [F(0), F(1)]]
    for i in range(1, top):
        H.append(add([F(0)] + H[i], H[i-1], -F(i*(i + d - 3), (2*i + d - 2)*(2*i + d - 4))*w))
    return H


def demand(m, r, D):
    """Coefficient n_j (monic, x = cos) of each spin j = 1..m in A phi -> A phi forced by A(A phi phi phi)."""
    d, P2 = D - 1, F(1 - m)
    k2, q2 = 1 - P2/4, F(1, 2) - P2/4 - 1/(4*P2)
    R, off = [F(1)], [F(4, m)]
    for i in range(m):
        R = [v/(1 + r + i) for v in mul(R, [2 + r + i - 2*k2, F(2)])]
    for i in range(1, m):
        off = [v/i for v in mul(off, [k2 - F(1, 2) - P2/4 - i, F(-2)])]
    Hp, Hx, n = harmonics(m, d, k2*k2), harmonics(m, d, k2*q2), {}
    for j in range(m, 0, -1):
        g2, beta = R[j], off[j-1]
        R, off = add(R, Hp[j], -g2), add(off, diff(Hx[j]), -beta/j)
        n[j] = beta**2/(2*g2*(1 + r))/j**2*q2**(j-1)
    return n


def residue(term, m):
    """Residue at t = -m of G(s+i)G(t+j)/G(s+t+l), a polynomial in s (list), times nothing else."""
    i, j, l = term
    if m < j:
        return [F(0)]
    p = [F(1)]
    for v in range(1, m - j + 1):
        p = [x/-v for x in p]
    for v in range(m - l + i):
        p = mul(p, [F(l - m + v), F(1)])
    return p


def waves(a, b, m, D):
    """(natural n_j, unnatural o_j) of the t = -m residue a M1 + b M2 in A phi -> A phi, D - 1 space dimensions."""
    d, P2 = D - 1, F(1 - m)
    q2 = F(1, 2) - P2/4 - 1/(4*P2)
    line = [-P2/2 - 1/(2*P2), -2*q2]                                # s as a function of x = cos

    def sub(p):
        out = [F(0)]
        for c in reversed(p):
            out = add(mul(out, line), [c])
        return out
    a, b = sub(a), sub(b)
    W = [F(-2, m)*v for v in add(b, a, F(-2, m))]
    X = add(b, mul(W, [(line[0] + 1)/2, line[1]/2]))
    W = [v*q2 for v in W]
    X, W = X + [F(0)]*(m + 1 - len(X)), W + [F(0)]*(m + 1 - len(W))
    h, n, o = harmonics(m, d, F(1)), {}, {}
    assert not any(X[m:]) and not any(W[m-1:] if m > 1 else W)
    for j in range(m, 0, -1):                                       # natural j and unnatural j - 1 share the top powers
        i = j - 1
        lam = i*(i + d - 2)
        A = [[F(j), F(lam - i)], [F(j*(j-1)), F(-(d-2)*i - i*(i-1))]]
        y0, y1 = X[j-1], (W[j-2] if j > 1 else F(0))
        if i:
            det = A[0][0]*A[1][1] - A[0][1]*A[1][0]
            n[j], o[i] = (y0*A[1][1] - A[0][1]*y1)/det, (A[0][0]*y1 - A[1][0]*y0)/det
        else:
            n[j] = y0
        h1, h2 = diff(h[j]), diff(diff(h[j]))
        X, W = add(X, h1, -n[j]), add(W, h2, -n[j])
        if i:
            g, g1, g2 = h[i], diff(h[i]), diff(diff(h[i]))
            X = add(add(X, g, -o[i]*lam), [F(0)] + g1, o[i])
            W = add(add(W, g1, o[i]*(d-2)), [F(0)] + g2, o[i])
    assert not any(X) and not any(W)
    return n, o


def base(r):
    """Terms fixed by the low levels: string/(1+r), the phi pole at s = 0 and the vector pole at t = -1 of weight 1."""
    h, g = 1/(1 + r), r/(1 + r)
    return ({(0, 1, 1): 2*h, (0, 2, 2): 2*g, (1, 2, 2): 2*g, (2, 1, 3): 2*g, (2, 2, 3): -4*g}, {(1, 0, 2): -4*h, (2, 1, 3): 4*g})


def extra(size):
    """Satellites (a, b) keeping the Regge powers, spin <= level, and levels 0 and 1 of both channels."""
    box = [(i, j, l) for i in range(2, size) for j in range(2, size) for l in range(3, min(i + j, size + 1) + 1)]
    out = [({x: F(1)}, {}) for x in box if x[1] <= x[2] and x[0] <= x[2] - 2]
    out += [({}, {x: F(1)}) for x in box if x[1] <= x[2] - 2 and x[0] <= x[2] - 2]
    top = [(i, j) for i in range(2, size) for j in range(2, i + 2)]
    out += [({(i, j, i+1): F(1), (i+1, j, i+2): F(-1)}, {}) for i, j in top if (i + 1, j) in top]
    # the s^(m-1) terms of a and b must obey m b = 2 a for the spin to stay <= m
    out += [({(i, j, i+1): F(j, 2), (i, j+1, i+1): F(-1, 2)}, {(i, j, i+1): F(1)}) for i, j in top if j + 1 <= i]
    return out


def total(coef, m):
    out = [F(0)]
    for term, c in coef.items():
        out = add(out, residue(term, m), c)
    return out


def impact(L, r, D, k=40):
    """Large-m form of m b_m at log m = L, r > 0: (8/n) int d^n b G 2h O^2/Q, n = D - 2, G the Gaussian of width 2L."""
    import numpy as np
    from scipy.special import rgamma, gamma, roots_genlaguerre
    n, h = D - 2, 1/(1 + r)
    x, wx = np.polynomial.hermite.hermgauss(k)
    y, wy = roots_genlaguerre(k, (n - 3)/2)
    z, wz = roots_genlaguerre(k, n/2 - 1)
    p, q = np.meshgrid(x/L**.5, y/L, indexing='ij')                # momentum along b, transverse momentum squared
    w = np.outer(wx, wy)/(wx.sum()*wy.sum())
    tot = 0
    for zz, ww in zip(z, wz/wz.sum()):
        v = (zz/L)**.5                                              # b/(2L)
        qq = (p + 1j*v)**2 + q
        Q = (w*gamma(1 + r)*rgamma(2 + r - qq)).sum().real
        O = (w*rgamma(2 - qq)*(p + 1j*v)).sum().imag
        tot += ww*2*h*O*O/Q
    return 8*tot/n                                                  # 8, not 4: only spins with m - j even, at double strength


def string():
    """The wave decomposition applied to the string amplitude, below, at and above D = 26."""
    for D in (10, 26, 27):
        ok = True
        for m in range(2, 13):
            n, o = waves([2*v for v in residue((0, 1, 1), m)], [-4*v for v in residue((1, 0, 2), m)], m, D)
            ok &= min(n.values()) >= 0 and min(o.values()) >= 0
        print(f'string, D = {D}, levels 2..12: positive = {ok}')


def limit():
    """Exact m b_m (forward) against its large-m form, and that form's approach to 8/log m."""
    for r, D in ((F(1), 10), (F(1), 5)):
        for m in (50, 100, 200):
            n, q = demand(m, r, D), harmonics(m, D - 1, F(1))
            exact = float(m*sum(n[j]*sum(diff(q[j])) for j in n))
            print(f'r = {r}, D = {D}, m = {m}: exact {exact:.4f}, large-m form {impact(log(m), float(r), D):.4f}')
        print('   (large-m form) log m / 8 at log m = 10, 100, 1000, 10000:',
              [round(float(impact(L, float(r), D)*L/8), 4) for L in (10, 100, 1000, 10000)])


def search(r, D, fit, top, size):
    """Linear programme for the satellite coefficients on levels <= fit, then an exact check on levels <= top."""
    from scipy.optimize import linprog
    a0, b0 = base(r)
    ex = extra(size)
    rows, rhs = [], []
    for m in range(2, fit + 1):
        dem = demand(m, r, D)
        n0, o0 = waves(total(a0, m), total(b0, m), m, D)
        cols = [waves(total(x, m), total(y, m), m, D) for x, y in ex]
        for k, first, need in ((0, n0, dem), (1, o0, {})):
            for j in first:
                line = [c[k][j] for c in cols]
                gap = need.get(j, F(0)) - first[j]
                scale = max([abs(v) for v in line] + [abs(gap), need.get(j, F(0))]) or F(1)
                rows.append([float(-v/scale) for v in line])
                rhs.append(float(-gap/scale))
    N = len(ex)
    # maximise the common relative margin
    res = linprog([0]*N + [-1], A_ub=[x + [1] for x in rows], b_ub=rhs, bounds=[(-10**5, 10**5)]*N + [(None, 1)], method='highs')
    print(f'r = {r}, D = {D}: {N} satellites, levels 2..{fit}:', res.message.split('(')[0].strip(), 'margin', res.x[-1] if res.x is not None else None)
    if res.x is None or res.x[-1] < 0:
        return
    c = [F(x).limit_denominator(1000) for x in res.x[:N]]
    a, b = dict(a0), dict(b0)
    for v, (x, y) in zip(c, ex):
        for out, part in ((a, x), (b, y)):
            for term, coef in part.items():
                out[term] = out.get(term, F(0)) + v*coef
    a, b = ({x: v for x, v in q.items() if v} for q in (a, b))
    bad = []
    for m in range(2, top + 1):
        n, o = waves(total(a, m), total(b, m), m, D)
        dem = demand(m, r, D)
        bad += [(m, 'natural', j) for j in n if n[j] < dem[j]] + [(m, 'unnatural', j) for j in o if o[j] < 0]
    print('  a:', {k: str(v) for k, v in a.items()})
    print('  b:', {k: str(v) for k, v in b.items()})
    print(f'  exact check, levels 2..{top}: violations', bad[:12], len(bad))


if __name__ == '__main__':
    if sys.argv[1] == 'search':
        search(F(sys.argv[2]), *map(int, sys.argv[3:]))
    else:
        {'string': string, 'limit': limit}[sys.argv[1]]()
