"""Exact expansion to fifth order of the map from I- to I+ for three-axis universes near de Sitter. Usage: python -X utf8 nearproof.py"""
from sympy import QQ, QQ_I, Matrix, cancel, expand, factor, lambdify, ring, symbols

N = 5
R, x, y, X, Y, t = ring('x,y,X,Y,t', QQ_I)
I = QQ_I(0, 1)


def add(f, g, c=1):
    """f + c g for functions stored as {frequency m: polynomial}, meaning sum p_m(t) e^{imt}."""
    h = dict(f)
    for m, p in g.items():
        q = h.get(m, R.zero) + p * c
        if q:
            h[m] = q
        else:
            h.pop(m, None)
    return h


def mul(f, g):
    h = {}
    for m, p in f.items():
        for n, q in g.items():
            h[m + n] = h.get(m + n, R.zero) + p * q
    return {m: p for m, p in h.items() if p}


def conv(a, b, n):
    """Order n of the product of two series in epsilon."""
    c = {}
    for f, g in zip(a[:n + 1], reversed(b[:n + 1])):
        if f and g:
            c = add(c, mul(f, g))
    return c


def lin(*terms):
    out = {}
    for c, f in terms:
        out = add(out, f, c)
    return out


def texp(p, a):
    """Solution of y' + a y = p as a polynomial in t."""
    if not a:
        return R.from_dict({e[:4] + (e[4] + 1,): k / QQ_I(e[4] + 1, 0) for e, k in p.items()})
    out, d, c = R.zero, p, QQ_I(1, 0) / a
    while d:
        out, d, c = out + d * c, d.diff(t), -c / a
    return out


def solve(f, w, start):
    """Solve (d/dt - iw) y = f with y(0) = start."""
    y_ = {m: texp(p, I * (m - w)) for m, p in f.items()}
    y0 = sum((p.subs(t, 0) for p in y_.values()), R.zero)
    return add(y_, {w: R(start) - y0})


class Fields:
    """The unknowns and the series built from them, all filled order by order."""

    def __init__(self):
        new = lambda k: [[{} for _ in range(N + 1)] for _ in range(k)]
        self.b, self.q, self.w, self.e4, self.e2, self.d4, self.d2, self.r = (new(3) for _ in range(8))
        self.u, self.uu, self.qq, self.G = new(4)
        self.u[0] = {1: R(QQ_I(0, QQ(-1, 2))), -1: R(QQ_I(0, QQ(1, 2)))}
        self.fill(0)

    def fill(self, n):
        """Order n of the composite series from the present unknowns."""
        for i in range(3):
            for c, e in ((4, self.e4[i]), (-2, self.e2[i])):
                e[n] = {0: R.one} if n == 0 else {}
                for k in range(1, n + 1):
                    if self.b[i][k] and e[n - k]:
                        e[n] = add(e[n], mul(self.b[i][k], e[n - k]), QQ_I(QQ(c * k, n), 0))
            self.d4[i][n], self.d2[i][n] = conv(self.e4[i], self.q[i], n), conv(self.e2[i], self.q[i], n)
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            self.r[i][n] = lin((2, self.e4[i][n]), (-2, self.e4[j][n]), (-2, self.e4[k][n]), (4, self.e2[i][n]))
        self.uu[n] = conv(self.u, self.u, n)
        self.qq[n] = lin(*[(1, conv(v, v, n)) for v in self.q])
        self.G[n] = lin((HALF, conv(self.uu, self.qq, n)), *[(-SIXTH, r[n]) for r in self.r])


HALF, SIXTH, THIRD = (QQ_I(QQ(1, k), 0) for k in (2, 6, 3))


def initial_ricci():
    """Trace-free Ricci of the initial shape: the initial value of q."""
    f = Fields()
    f.b[0][1], f.b[1][1], f.b[2][1] = {0: x}, {0: y}, {0: -x - y}
    for n in range(1, N + 1):
        f.fill(n)
    tr = [lin(*[(THIRD, r[n]) for r in f.r]) for n in range(N + 1)]
    return [[add(r[n], tr[n], -1).get(0, R.zero) for n in range(N + 1)] for r in f.r]


def expand_map():
    """Orders 0..5 of (beta+ - beta-, w+ + w-) for components 1, 2, as polynomials in the data and pi (variable t)."""
    q0, F = initial_ricci(), Fields()
    b0, w0 = [x, y], [X, Y]
    third = lambda v, n: v[2].__setitem__(n, lin((-1, v[0][n]), (-1, v[1][n])))
    for n in range(1, N + 1):
        F.fill(n)
        src = conv(F.G, F.u, n)                                # u_n and q_n are still 0 here, so G_0 = -1 drops out
        F.u[n] = solve(solve(src, 1, 0), -1, 0)
        dr = [lin((8, F.d4[i][n]), (-8, F.d4[(i + 1) % 3][n]), (-8, F.d4[(i + 2) % 3][n]), (-8, F.d2[i][n])) for i in range(3)]
        for i in (0, 1):
            j, k = (i + 1) % 3, (i + 2) % 3
            s = lin((1, conv(F.G, F.q[i], n)), (-2 * THIRD, dr[i]), (THIRD, dr[j]), (THIRD, dr[k]))
            w00 = w0[i] if n == 1 else R.zero
            F.q[i][n] = solve(solve(s, 3, w00 + 3 * I * q0[i][n]), -3, q0[i][n])      # q'' + 9q = s
            F.w[i][n] = diff(F.q[i][n])
        third(F.q, n)
        for i in (0, 1):
            F.b[i][n] = solve(conv(F.u, F.q[i], n), 0, b0[i] if n == 1 else 0)
        third(F.b, n)
        F.fill(n)
    return land(F.b, F.w, F.u)


def diff(f):
    return {m: d for m, p in f.items() if (d := p.diff(t) + p * I * m)}


def land(b, w, u):
    """Evaluate at the next zero of u, t = pi + shift(eps)."""
    def at_pi(f):
        out = R.zero
        for m, p in f.items():
            out += -p if m % 2 else p
        return out                                             # t now stands for pi

    def shifted(a, shift):
        out, f, pw, fact = [R.zero] * (N + 1), a, [R.one] + [R.zero] * N, 1
        for k in range(N // 2 + 1):
            vals = [at_pi(g) for g in f]
            for i in range(N + 1):
                for j in range(N + 1 - i):
                    out[i + j] += vals[i] * pw[j] * QQ_I(QQ(1, fact), 0)
            f, fact = [diff(g) for g in f], fact * (k + 1)
            pw = [sum((pw[i] * shift[n - i] for i in range(n + 1)), R.zero) for n in range(N + 1)]
        return out
    shift = [R.zero] * (N + 1)
    for n in range(1, N + 1):
        shift[n] += shifted(u, shift)[n]                       # u' = -1 at pi
    assert not any(shifted(u, shift))
    out = []
    for f, s, init in ((b[0], -1, x), (b[1], -1, y), (w[0], 1, X), (w[1], 1, Y)):
        v = shifted(f, shift)
        v[1] += s * init
        out.append(v)
    return out


def main():
    x, y, X, Y, t, c, s, p, r = symbols('x y X Y t c s p r')
    V = [x, y, X, Y]
    rows = expand_map()
    M = [Matrix([row[n].as_expr() for row in rows]) for n in range(N + 1)]
    v = Matrix([x + 2 * y, -2 * x - y, -X - 2 * Y, 2 * X + Y])
    assert not any(M[1]) and not any(M[2])
    assert (M[3] + 4 * t * (Y * x - X * y) * v).applyfunc(expand).is_zero_matrix
    print('order 3 = -4 pi (Yx - Xy) (x+2y, -2x-y, -X-2Y, 2X+Y)')

    cone = {x: c * p, y: c * r, X: s * p, Y: s * r}            # shear parallel to shape
    v0, m4 = v.subs(cone), M[4].subs(cone)
    D1 = factor(cancel(m4[0] / (4 * t * v0[0])))               # Yx - Xy at next order
    assert (m4 - 4 * t * D1 * v0).applyfunc(expand).is_zero_matrix
    print('next order: Yx - Xy =', D1)
    k = D1 / ((c * c + s * s) * 2 * (p * p + p * r + r * r))
    y1 = k * Matrix([s * (p + 2 * r), -s * (2 * p + r), -c * (p + 2 * r), c * (2 * p + r)])
    left = M[5].subs(cone) + M[4].jacobian(V).subs(cone) * y1 - 4 * t * D1 * v.subs(dict(zip(V, y1)), simultaneous=True)
    for i in (0, 1):                                           # combinations that do not see the unknown order-5 shift
        print('order 5:', factor(cancel(s * left[i] + c * left[i + 2])))

    import noscatter as ns
    import numpy as np
    f = [[lambdify([*V, t], e) for e in m] for m in M[1:]]
    for e in (.04, .02, .01):                                  # against the numerical solver
        d = e * np.array([1, .3, -.8, 2.1])
        b, w = np.r_[d[:2], -d[0] - d[1]], np.r_[d[2:], -d[2] - d[3]]
        ric = ns.ric(b)
        z, _ = ns.run(ns.step(np.r_[b, ric - ric.mean(), w, 0, 1.], 1e-3)[0])
        got = np.array([z[0] - d[0], z[1] - d[1], z[6] + d[2], z[7] + d[3]])
        size = max(abs(g(*d, np.pi)) for g in f[4])
        err = max(abs(got[i] - sum(m[i](*d, np.pi) for m in f)) for i in range(4))
        print('eps', e, 'solver minus expansion, relative to the order-5 term: %.1e' % (err / size))


if __name__ == '__main__':
    main()
