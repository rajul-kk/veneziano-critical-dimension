"""Exact time integral of the cubic Einstein vertex on dS_D, D even, for all TT modes: python -X utf8 time_integral.py D Lmax

TT mode of level L>=2 on the unit S^(D-1): h'' + (D-2) tan t h' + L(L+D-2) h = 0, positive frequency part u_L.
With N=1, N_i=0 at first order the cubic action is G(overlap on S^(D-1)) * J, J = f.p. int cos^(2-D) u1 u2 u3 dt.
"""
import itertools
import sys
from fractions import Fraction as F
from math import comb


def mode(L, D):
    """{frequency: coefficient} of the solution exp(iLt)(1 + ... + a exp(i(D-2)t)); terminates for even D."""
    lam = L * (L + D - 2)
    f, g = lambda w: F(lam - w * w, 2), lambda w: F((D - 2) * w, 2)
    assert f(L) == g(L)
    a = {L: F(1)}
    for w in range(L, L + D - 2, 2):
        a[w + 2] = -a[w] * (f(w) + g(w)) / (f(w + 2) - g(w + 2))
    assert f(L + D - 2) + g(L + D - 2) == 0
    return a


def product(Ls, signs, D):
    p = {0: F(1)}
    for L, sg in zip(Ls, signs):
        q = {}
        for a, x in p.items():
            for b, y in mode(L, D).items():
                q[a + sg * b] = q.get(a + sg * b, 0) + x * y
        p = q
    return p


def J_over_pi(p, D):
    """Integrand is pi-periodic: shift the contour to |exp(it)|<1 and keep the constant term of the expansion."""
    n = D - 2
    return 2 ** n * sum((-1) ** k * comb(n + k - 1, k) * p.get(-n - 2 * k, 0) for k in range(-min(p) // 2 + 1))


def residue(p, D):
    """Coefficient of 1/tau at t = pi/2+tau (log term); i^w is real up to a common factor since all w have one parity."""
    n, w0 = D - 2, min(p)
    sinc = [F(0)] * n                                # (tau/sin tau)^n to order n-1
    fact = [1]
    for k in range(1, 2 * n + 2):
        fact.append(fact[-1] * k)
    s = [F((-1) ** (k // 2), fact[k + 1]) if k % 2 == 0 else F(0) for k in range(n)]
    inv = [F(1)] + [F(0)] * (n - 1)
    for k in range(1, n):
        inv[k] = -sum(s[j] * inv[k - j] for j in range(1, k + 1))
    sinc = [F(1)] + [F(0)] * (n - 1)
    for _ in range(n):
        sinc = [sum(sinc[j] * inv[k - j] for j in range(k + 1)) for k in range(n)]
    tot = [0, 0]                                     # real and imaginary part of sum y (-1)^((w-w0)/2) (i w)^j/j! sinc
    for w, y in p.items():
        for j in range(n):
            c = y * (-1) ** ((w - w0) // 2) * F(w ** j, fact[j]) * sinc[n - 1 - j]
            tot[j % 2] += c * (-1) ** (j // 2)
    return tot


D, top = int(sys.argv[1]), int(sys.argv[2])
zero = logs = 0
bad, edge = [], []
for L in itertools.combinations_with_replacement(range(2, top + 1), 3):
    if sum(L) % 2:
        continue
    for sg in ((1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)):
        p, gap = product(L, sg, D), sum(a * b for a, b in zip(L, sg))
        v = J_over_pi(p, D)
        logs += residue(p, D) != [0, 0]
        if gap > 0:
            zero += v == 0
            bad += [(L, sg, v)] * (v != 0)
        elif v != 0:
            edge.append((L, sg, str(v)))
print(f"D={D}, 2<=L<={top}: J=0 for {zero} sign/level choices with s1L1+s2L2+s3L3>0, exceptions {bad}, log terms {logs}")
print("   J/pi non-zero only at sum<=0, e.g.", edge[:2])
