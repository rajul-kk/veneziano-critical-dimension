"""Exact all-mu certificate of partial-wave positivity, level by level. usage: certify.py NLO NHI

b=(1+m^2)/2 in [0,2/3]; R_n(x)=prod_k(a x+b+k-(n+1)/2), a=(n+3)/2-3b; d=D-1.
Outside a window each coefficient is certified >=0 at D_c itself; inside it, at a chord slightly above D_c.
"""
import sys
from math import comb, factorial
from flint import fmpq, fmpq_poly as P
from mpmath import mpf
from dc import crossings, dc

SCALARS = {(2, 0), (3, 0), (4, 0), (5, 0)}

def pieces():
    """(lo, hi, num, den, binding level): d=num/den is D2-1, D3-1, or a chord just above D_c-1 in the window."""
    x24, x45, x53 = (fmpq(round((1 + m)/2*10**7), 10**7) for m in crossings())
    lo, hi = fmpq(47, 200), fmpq(31, 100)
    knots = sorted({lo, hi, x24, x45, x53} | {fmpq(i, 200) for i in range(48, 62)})
    d = lambda b: fmpq(round((dc(mpf(int(b.p))/int(b.q)*2 - 1) - 1)*10**6), 10**6) + fmpq(1, 250)
    out = [(fmpq(0), lo, P([5, -6])**2, P([1, 0, -4]), 2), (hi, fmpq(2, 3), P([27, -27]), P([1, 1]), 3)]
    for u, v in zip(knots, knots[1:]):
        s = (d(v) - d(u))/(v - u)
        bind = 2 if v <= x24 else 4 if v <= x45 else 5 if v <= x53 else 3
        out.append((u, v, P([d(u) - s*u, s]), P([1]), bind))
    return out

def level(n):
    """Coefficients e_m of prod_k (y+k-(n+1)/2)."""
    e = P([1])
    for k in range(1, n + 1):
        e *= P([fmpq(2*k - n - 1, 2), 1])
    return e

def numer(n, j, num, den, e):
    """Gegenbauer coefficient (n,j) times a positive factor, as a polynomial in b."""
    a2 = P([fmpq(n + 3, 2), -3])**2
    K = (n - j)//2
    tail = [P([1])]
    for i in reversed(range(K)):
        tail.append(tail[-1]*(2*(j + i)*den + num))
    out, pref = P([0]), P([1])
    for k in range(K + 1):
        l = j + 2*k
        p = P([e[m]*comb(m, l) for m in range(l, n + 1)])
        out += p*pref*tail[K - k]*fmpq(factorial(l), factorial(j)*4**k*factorial(k))
        pref *= a2*2*den
    return out

def nonneg(p, lo, hi, depth=0):
    """True if Bernstein coefficients certify p>=0 on [lo,hi]; False if a negative value is found."""
    if p == 0:
        return True
    g = p.degree()
    q = p(P([lo, hi - lo]))
    c = [q[i] for i in range(g + 1)]
    bern = [sum((c[i]*fmpq(comb(k, i), comb(g, i)) for i in range(k + 1)), fmpq(0)) for k in range(g + 1)]
    if all(v >= 0 for v in bern):
        return True
    mid = (lo + hi)/2
    if bern[0] < 0 or bern[-1] < 0 or p(mid) < 0:
        return False
    if depth > 25:
        raise RuntimeError("undecided")
    return nonneg(p, lo, mid, depth + 1) and nonneg(p, mid, hi, depth + 1)

if __name__ == "__main__":
    bad, count, piece = [], 0, pieces()
    for n in range(int(sys.argv[1]), int(sys.argv[2]) + 1):
        e = level(n)
        for i, (lo, hi, num, den, bind) in enumerate(piece):
            for j in range(n + 1):
                p = numer(n, j, num, den, e)
                if i >= 2 and (n, j) in SCALARS:  # window: the binding scalar must be <=0 on the chord
                    if n != bind:
                        continue
                    p = -p
                count += 1
                if not nonneg(p, lo, hi):
                    bad.append((n, j, i))
    print(f"levels {sys.argv[1]}-{sys.argv[2]}: {count} polynomials, not certified: {bad}")
