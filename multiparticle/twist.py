"""Checks for TWIST.md: satellites break the parity rule; five-point disk integrals have the decay rate (E2). Usage: python -X utf8 twist.py (seconds)"""
from fractions import Fraction as Fr
from math import pi, factorial
import numpy as np


def rising(x, n):
    """Gamma(x + n)/Gamma(x) for any integer n."""
    out = Fr(1)
    for i in range(abs(n)):
        out = out * (x + i) if n > 0 else out / (x - 1 - i)
    return out


# four points: J = G(s+N)G(t+N)/G(s+t+M); its residue at t = -N-k is (sign/k!) G(s+N)/G(s-N-k+M)
for name, N, M in (('string, F-form', 0, 1), ('satellite N=1', 1, 2), ('satellite N=2', 2, 4), ('satellite N=3', 3, 6)):
    good = True
    for k in range(6):
        t = -N - k
        res = lambda v: rising(v + t + M, N - t - M)
        ratio = {res(v) / res(-v - t) for v in (Fr(1, 3), Fr(2, 7), Fr(5, 11))}
        good &= len(ratio) == 1
    print(name, '| exchange of the two legs gives a sign at every level:', good)

p = np.arange(-70, 70, 0.05)
L = -np.logaddexp(0, -p)                                    # log x, with x = 1/(1+e^-p); log(1-x) = L[::-1] up to the grid shift
Lm = -np.logaddexp(0, p)


def disk(im):
    """Disk integral of ordering 1..5, real parts of the planar invariants 0.4, imaginary parts im[(i,j)]."""
    g = lambda i, j: 0.4 + 1j * im[i, j]
    a, b, d, c = g(0, 1), g(1, 2), g(2, 3), g(3, 4)
    e = -0.4 + 1j * im[1, 3]
    f = np.exp(a * L + b * Lm)
    h = np.exp(c * L + d * Lm)
    # log(1 - xy) = log(e^-p + e^-q + e^-(p+q)) + log x + log y
    tot = 0
    for i in range(len(p)):
        l = np.logaddexp(np.logaddexp(-p[i], -p), -p[i] - p) + L[i] + L
        tot += f[i] * np.dot(h, np.exp(e * l))
    return tot * 0.05 ** 2


c = {3: 1.0, 4: 0.7, 5: -1.7}
for order, want in {(2, 1, 3, 4, 5): 0, (2, 3, 1, 4, 5): 1.0, (2, 3, 4, 1, 5): 1.7}.items():
    for sign in (1, -1):
        v = []
        for y in (1.5, 3.0):
            im = {}
            for i in range(5):
                for j in range(5):
                    A, B = order[i], order[j]
                    im[i, j] = sign * y * (c[B] if A == 2 and B > 2 else c[A] if B == 2 and A > 2 else -c[B] if A == 1 and B > 2 else -c[A] if B == 1 and A > 2 else 0)
            v.append(abs(disk(im)))
        print(order, 'direction %+d' % sign, 'decay rate / pi = %.3f' % (np.log(v[0] / v[1]) / 1.5 / pi), 'needed', want)

# a function that keeps the parity rule but not the relation: insert g(x), invariant under x -> 1-x and x -> x/(x-1)
P = np.arange(-60, 60, 0.002)
X = 1 / (1 + np.exp(-P))
lx, l1 = -np.logaddexp(0, -P), -np.logaddexp(0, P)
g = 1 / (1 - X + X * X) ** 3 * (X * (1 - X)) ** 2           # poles at exp(+-i pi/3)
for name, w in (('string', 1), ('with g', 1 + g)):
    v = [abs(np.sum(np.exp((0.4 + 1j * y) * lx + (0.4 - 1j * y) * l1) * w) * 0.002) for y in (3, 5)]
    print(name, '| four points, non-adjacent ordering: decay rate / pi = %.3f, needed 1' % (np.log(v[0] / v[1]) / 2 / pi))
v = [abs(np.sum(np.exp((0.4 + 1j * y) * lx + (0.4 - 1j * y) * l1) * g) * 0.002) for y in (5, 7, 10)]
for y, w, i in ((5, 7, 0), (7, 10, 1)):                    # triple pole: |A| ~ y^2 exp(-rate y)
    print('g alone, y = %d to %d: rate / pi = %.3f raw, %.3f without y^2, pole at 2/3' % (
        y, w, np.log(v[i] / v[i + 1]) / (w - y) / pi, np.log(v[i] / v[i + 1] * (w / y) ** 2) / (w - y) / pi))
# parity of g to all orders: g(x/(x-1)) = g(x), g(1-x) = g(x), exactly at rational points
G = lambda x: (x * (1 - x)) ** 2 / (1 - x + x * x) ** 3
assert all(G(x / (x - 1)) == G(x) == G(1 - x) for x in (Fr(1, 3), Fr(2, 7), Fr(-5, 3)))
