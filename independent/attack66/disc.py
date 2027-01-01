"""Forward discontinuity of the gluon-tower loop from open-string levels only. Usage: python -X utf8 disc.py

Polarisations e1=e2, e3=e4 transverse; alpha'=1; S = s-channel energy^2 of gluons 1,4; loop normalised as int dL L^-5 int d^3y.
Two strings (levels n, m) are cut: a = e^-beta1, b = e^-beta2 mark their lengths, z and v the gaps 1-4 and 2-3."""
import sys
import numpy as np
from math import pi, sqrt

M, RHO, K = 48, .6, 12                        # contour points in sqrt(a), radius, Chebyshev nodes in z and v
ph = RHO * np.exp(2j * pi * np.arange(M) / M)
al, be = ph[:M // 2 + 1, None, None, None], ph[None, :, None, None]
nod = .5 - .5 * np.cos(pi * (np.arange(K) + .5) / K)
z, v = nod[None, None, :, None], nod[None, None, None, :]
a, b = al ** 2, be ** 2
rz, rv = np.sqrt(z), np.sqrt(v)
w, rw = a * b * z * v, al * be * rz * rv
J = 9
W, RW = [w ** j for j in range(J + 1)], [rw ** j for j in range(2 * J + 2)]


def osc(x):                                    # -d^2 ln of the same-edge propagator, oscillator part
    f = lambda t: t / (1 - t) ** 2
    return sum(f(W[j] * x) + f(W[j + 1] / x) for j in range(J))


def lncross(x):
    return sum(np.log(1 + W[j] * x) + np.log(1 + W[j + 1] / x) for j in range(J))


def ns(rx, sg, cross):                         # NS fermion propagator, rx = e^{-y/2}; sg = -1: plain trace, +1: with (-1)^F
    c = 1 if cross else -1
    h = lambda t: t / (1 + c * t * t)
    return sum(sg ** j * (h(RW[j] * rx) + (sg if cross else -sg) * h(RW[j + 1] / rx)) for j in range(2 * J))


def ram(x, cross):                             # Ramond propagator, plain trace
    c = -1 if cross else 1
    h = lambda t: c * t / (1 - c * t)
    return .5 + sum((-1) ** j * (h(W[j] * x) + h(W[j + 1] / x)) for j in range(J))


# square roots of e^{-y} for the pairs 12, 43, 13, 42 in the four orders (sign delta, sign eps)
ORD = {(1, 1): (rz * be, be * rv, rz * be * rv, be), (1, -1): (rz * be * rv, be, rz * be, be * rv),
       (-1, 1): (be, rz * be * rv, be * rv, rz * be), (-1, -1): (be * rv, rz * be, be, rz * be * rv)}


def pieces(sector):
    """For each order: log of the momentum factor per unit S, and the coefficients of 1, S^2, 2p1^2 or 2p3^2, 4p1^2p3^2."""
    out = {}
    e8 = np.prod([(1 - W[n]) ** 8 for n in range(1, J)], axis=0)
    gap = lncross(z + 0 * w) + lncross(v + 0 * w)
    for (sd, se), (r12, r43, r13, r42) in ORD.items():
        P, Q = osc(r12 ** 2), osc(r43 ** 2)
        A = [0, 0, 0, 0]
        if 'v' in sector:
            for sg in (-1, 1):                 # GSO: odd fermion number
                Z = -sg * .5 / rw * np.prod([(1 - sg * RW[2 * n - 1]) ** 8 for n in range(1, J)], axis=0) / e8
                g = lambda r, c: ns(r, sg, c)
                F = g(r12, 0) * g(r43, 0) * (g(rz, 1) * g(rv, 1) - g(r13, 1) * g(r42, 1))
                A = [X + Z * Y for X, Y in zip(A, (P * Q, F, P + Q, 1))]
        if 's' in sector:
            Z = -8 * np.prod([(1 + W[n]) ** 8 for n in range(1, J)], axis=0) / e8
            g = lambda r, c: ram(r * r, c)
            F = -g(r12, 0) * g(r43, 0) * (sd * se * g(rz, 1) * g(rv, 1) + g(r13, 1) * g(r42, 1))
            A = [X + Z * Y for X, Y in zip(A, (P * Q, F, P + Q, 1))]
        out[sd, se] = lncross(r13 ** 2) + lncross(r42 ** 2) - gap, A
    return out


gx, gw = np.polynomial.legendre.leggauss(80)
gx, gw = (gx + 1) / 2, gw / 2
lag = np.array([np.prod([(gx ** 4 - nod[k]) / (nod[j] - nod[k]) for k in range(K) if k != j], axis=0) for j in range(K)])
lag0 = np.array([np.prod([-nod[k] / (nod[j] - nod[k]) for k in range(K) if k != j]) for j in range(K)])


def weights(T):
    """int_0^1 dz z^(-T-1) l_j(z) for T < 0; shape (len(T), K)."""
    x4 = gx ** 4
    rest = np.einsum('tq,jq,q->tj', x4 ** (-T[:, None] - 1), lag - lag0[:, None], gw * 4 * gx ** 3)
    return rest + lag0 / (-T[:, None])


cx, cw = np.polynomial.legendre.leggauss(40)


def coeff(X):
    """Fourier coefficients in sqrt(a), sqrt(b); X is real for real a, b, so half of the first circle is enough."""
    return np.fft.irfft(np.fft.fft(X, axis=1).conj() / M, n=M, axis=0)


def disc(S, I):
    I = {o: [coeff(np.exp(S * l) * X) for X in (A[0] + S * S * A[1], A[2], A[3])] for o, (l, A) in I.items()}
    tot, levels, half = 0., {}, 0.
    for i in range(0, M // 2):
        for j in range(0, M // 2):
            n, m = i / 2, j / 2
            if sqrt(n) + sqrt(m) >= sqrt(S):
                continue
            c = {o: [X[i, j].real / RHO ** (i + j) for X in Xs] for o, Xs in I.items()}
            if i % 2 or j % 2:
                half = max(half, max(np.abs(X).max() for Xs in c.values() for X in Xs))
                continue
            k = sqrt((S - n - m) ** 2 - 4 * n * m) / (2 * sqrt(S))
            T, U = (n + m - S) / 2 + k * sqrt(S) * cx, (n + m - S) / 2 - k * sqrt(S) * cx
            wt, wu, s2 = weights(T), weights(U), 1 - cx ** 2
            g = 0
            for (sd, se), Xs in c.items():
                A, B = (wt if sd > 0 else wu), (wu if se > 0 else wt)
                for X, f in zip(Xs, (1, 2 * k * k * s2 / 8, 4 * k ** 4 * s2 ** 2 / 80)):
                    g = g + f * np.einsum('tj,jl,tl->t', A, X, B)
            lev = k ** 7 / (2 * pi ** 3 * sqrt(S)) * pi ** 4 / 3 * (cw * s2 ** 3 * g).sum()
            levels[int(n), int(m)] = (lev, g.min())
            tot += lev
    return tot, levels, half


def selftest(I):
    """Bosons plus one fermion tower must give S^2 times the momentum factor, at every point."""
    return max(np.abs(np.array(A) - np.array([0, 1, 0, 0])[:, None, None, None, None]).max() for l, A in I.values())


if __name__ == '__main__':
    V, VS = pieces('v'), pieces('vs')
    print('v + s integrand minus S^2, largest error %.1e' % selftest(VS))
    print('prediction Im A / S^2 from the closed massless pole: v tower 1/(8 pi) = %.5f, v + s 1/(4 pi) = %.5f' % (1 / 8 / pi, 1 / 4 / pi))
    for S in map(float, sys.argv[1:] or (.5, 1, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 9.5, 10.5, 11.5, 12.5)):
        t, lv, h = disc(S, V)
        u = disc(S, VS)[0]
        print('S %5.1f  v: ImA/S^2 %.5f   v+s: %.5f   level pairs %d  smallest level integrand %.1e  half-integer levels %.0e'
              % (S, t / S ** 2, u / S ** 2, len(lv), min(x[1] for x in lv.values()), h), flush=True)
