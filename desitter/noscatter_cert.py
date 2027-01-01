"""Interval proof that three-axis universes without scattering exist: python -X utf8 noscatter_cert.py same|turned|scatters  (needs python-flint; 1-2 minutes a case)"""
import sys
from fractions import Fraction
from flint import arb, ctx, arb_mat
ctx.dps = 70
CASES = {  # shape along (1,1,-2), shear along (1,-1,0), half conformal time, axis f fixed by the matching
    'same': (0.25329291, 1.30044797, 2.3574, 2),
    'turned': (0.17967993, 0.84979036, 1.7996, 0)}
ORDER = 22


class D:
    """Number with derivatives in (X, P)."""
    __slots__ = 'c',
    def __init__(s, *c): s.c = c
    def __add__(s, o): return D(*(a + b for a, b in zip(s.c, o.c)))
    def __sub__(s, o): return D(*(a - b for a, b in zip(s.c, o.c)))
    def __mul__(s, o):
        if not isinstance(o, D): return D(*(a * o for a in s.c))
        a, b = s.c, o.c; return D(a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[0] * b[2] + a[2] * b[0])
    def inv(s): i = 1 / s.c[0]; return D(i, -s.c[1] * i * i, -s.c[2] * i * i)
    def sqrt(s): r = s.c[0].sqrt(); return D(r, s.c[1] / (2 * r), s.c[2] / (2 * r))


Z = D(arb(0), arb(0), arb(0))


def taylor(y, n):
    """Taylor coefficients 0..n of the flow of (A1..3, q1..3, w1..3, u, v), A1 A2 A3 = 1."""
    A, q, w = [[[y[3 * k + i]] for i in range(3)] for k in range(3)]; u, v = [y[9]], [y[10]]
    diff, d, Aq, qq = [[], [], []], [[], [], []], None, []
    ric, uq, uu, G = [[], [], []], [[], [], []], [], []
    def conv(a, b, k): 
        s = Z
        for i in range(k + 1): s = s + a[i] * b[k - i]
        return s
    for k in range(n):
        for i in range(3):
            j, l = (i + 1) % 3, (i + 2) % 3
            diff[i].append(A[j][k] - A[l][k]); d[i].append(conv(A[i], q[i], k) * 2); uq[i].append(conv(u, q[i], k))
        dr = []
        for i in range(3):
            j, l = (i + 1) % 3, (i + 2) % 3
            ric[i].append((conv(A[i], A[i], k) - conv(diff[i], diff[i], k)) * 2)
            s = Z
            for m in range(k + 1): s = s + A[i][m] * d[i][k - m] - diff[i][m] * (d[j][k - m] - d[l][k - m])
            dr.append(s * 4)
        mean = (dr[0] + dr[1] + dr[2]) * (arb(1) / 3)
        qq.append(conv(uq[0], uq[0], k) + conv(uq[1], uq[1], k) + conv(uq[2], uq[2], k))
        G.append(qq[k] * (arb(1) / 2) - (ric[0][k] + ric[1][k] + ric[2][k]) * (arb(1) / 6))
        f = arb(1) / (k + 1)
        for i in range(3):
            A[i].append(conv(d[i], u, k) * f); q[i].append(w[i][k] * f); w[i].append((conv(G, q[i], k) - dr[i] + mean) * f)
        u.append(v[k] * f); v.append(conv(G, u, k) * f)
    return A + q + w + [u, v]


hull = lambda a, r: a + arb(0, r)


def step(y, h):
    """Validated step: enclosure at time h and over [0, h]."""
    H = arb(h.upper() / 2, h.upper() / 2)                   # contains [0, h]
    c = taylor(y, ORDER)
    B = [D(*(sum((c[s][k].c[m] * H ** k for k in range(1, 6)), y[s].c[m]) for m in range(3))) for s in range(11)]
    for _ in range(40):                                     # Picard: y + [0,h] f(B) inside B
        B = [D(*(hull(a, float(a.rad()) * .2 + 1e-5) for a in b.c)) for b in B]
        f = taylor(B, 1); P = [D(*(y[s].c[m] + H * f[s][1].c[m] for m in range(3))) for s in range(11)]
        if all(B[s].c[m].contains(P[s].c[m]) for s in range(11) for m in range(3)): break
        B = [D(*(a.union(b) for a, b in zip(B[s].c, P[s].c))) for s in range(11)]
    else: raise ArithmeticError('step too long')
    R = taylor(B, ORDER + 1)
    out = []
    for s in range(11):
        t = []
        for m in range(3):
            z = R[s][ORDER + 1].c[m]
            if not abs(z * h ** (ORDER + 1)) < 1e-32: raise ArithmeticError('remainder too large')
            for k in range(ORDER, -1, -1): z = z * h + c[s][k].c[m]
            t.append(z)
        out.append(D(*t))
    return out, B


def flow(X, P, T, path=False):
    """State and derivatives at half time T from the throat A=(X,X,X^-2), shear (P,-P,0)."""
    X, P = D(X, arb(1), arb(0)), D(P, arb(0), arb(1)); Y = (X * X).inv(); A = [X, X, Y]
    r = [(A[i] * A[i] - (A[(i + 1) % 3] - A[(i + 2) % 3]) * (A[(i + 1) % 3] - A[(i + 2) % 3])) * 2 for i in range(3)]
    R = r[0] + r[1] + r[2]; iu = ((R - P * P * 2) * (arb(1) / 6)).sqrt()
    m = R * (arb(1) / 3)
    y = A + [P * iu, P * iu * -1, Z] + [(m - a) * iu for a in r] + [iu.inv(), Z]
    done, size = Fraction(0), Fraction(1, 128)
    while done < 1:                                         # exact fractions of T, halved whenever Picard fails
        size = min(size, 1 - done)
        try: y_, B = step(y, T * size.numerator / size.denominator)
        except ArithmeticError: size /= 2; continue
        y, done, size = y_, done + size, size * 5 / 4 if size.denominator < 10 ** 6 else Fraction(1, int(1 / size))
        if path: assert B[9].c[0] > 0 or B[10].c[0] < 0     # u > 0 until it decreases to its first zero
    return y


def system(z, f, path=False):
    """F = (u, A_j - A_k, w_f) and its Jacobian in (X, P, T)."""
    y = flow(*z, path=path); j, k = (f + 1) % 3, (f + 2) % 3; d = [a[1].c[0] for a in taylor(y, 1)]
    F = [y[9], y[j] - y[k], y[6 + f]]
    return [a.c[0] for a in F], arb_mat([[F[0].c[1], F[0].c[2], d[9]], [F[1].c[1], F[1].c[2], d[j] - d[k]], [F[2].c[1], F[2].c[2], d[6 + f]]]), y


def prove(name):
    x, p, T, f = CASES[name]
    z = [(2 * arb(x) / arb(6).sqrt()).exp(), arb(p) / arb(2).sqrt(), arb(T)]
    mid = lambda v: [a.mid() for a in v]
    z = mid(z)
    for it in range(7):
        F, J, _ = system(z, f); Y = arb_mat([[a.mid() for a in r] for r in J.inv().tolist()])
        s = Y * arb_mat([[a] for a in F]); z = mid([z[i] - s[i, 0] for i in range(3)])
        if max(abs(float(s[i, 0].mid())) for i in range(3)) < 1e-24: break
    F, J, _ = system(z, f); Y = arb_mat([[a.mid() for a in r] for r in J.inv().tolist()]); e = 1e-18
    box = [hull(a, e) for a in z]; _, JB, y = system(box, f, path=True)
    M = arb_mat([[arb(int(i == j)) for j in range(3)] for i in range(3)]) - Y * JB
    K = arb_mat([[a] for a in z]) - Y * arb_mat([[a] for a in F]) + M * arb_mat([[hull(arb(0), e)]] * 3)
    assert all(box[i].contains_interior(K[i, 0]) for i in range(3)), 'Krawczyk test failed'
    j, k = (f + 1) % 3, (f + 2) % 3
    assert not y[6 + j].c[0].contains(0)
    print(name, 'PROVED: unique zero within 1e-18 of X, P, T =', *(a.str(16, radius=False) for a in z))
    print('  at infinity A =', *(a.c[0].str(10, radius=False) for a in y[:3]), ' w =', *(a.c[0].str(10, radius=False) for a in y[6:9]), ' enclosure radii', max(float(a.c[0].rad()) for a in y))


def scatters():
    """One universe with three different axes at infinity and all w non-zero: its data cannot match (Theorem 4)."""
    X, P, T = arb('1.1'), arb('0.2'), arb('1.6')
    for _ in range(6): y = flow(X, P, T); T = (T - y[9].c[0] / y[10].c[0]).mid()
    y = flow(X, P, hull(T, 1e-18), path=True); a = [v.c[0] for v in y]
    assert flow(X, P, T - arb(1e-18))[9].c[0] > 0 > flow(X, P, T + arb(1e-18))[9].c[0]
    assert not any((a[i] - a[j]).contains(0) for i, j in ((0, 1), (0, 2), (1, 2))) and not any(a[i].contains(0) for i in (6, 7, 8))
    print('scatters PROVED: at infinity A =', *(v.str(10, radius=False) for v in a[:3]), ' w =', *(v.str(10, radius=False) for v in a[6:9]))


if __name__ == '__main__':
    for name in sys.argv[1:] or [*CASES, 'scatters']: scatters() if name == 'scatters' else prove(name)
