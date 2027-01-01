"""All-level certificate on fixed Regge trajectories k=n-j at D_c (chord above it in the window). usage: trajectories.py K...

For each k the coefficient times a positive factor is a polynomial in (n,b). With n=N0+s, every coefficient in s
is certified >=0 on the b interval by Bernstein coefficients, which proves positivity for every n>=N0.
"""
import sys
from math import factorial
from flint import fmpq, fmpq_mpoly_ctx, fmpq_poly, Ordering
from certify import nonneg, pieces

ctx = fmpq_mpoly_ctx.get(["s", "b"], Ordering.lex)
S, Bv = ctx.gens()

def elem(k, n):
    """[L^i] of (L/2/sinh(L/2))^(n+1) for i<=k, as polynomials in n."""
    m = k//2
    g = [fmpq(1, 4**i*factorial(2*i + 1)) for i in range(m + 1)]
    out = [ctx.constant(1)]
    for i in range(1, m + 1):  # power recurrence for g^p, p=-(n+1)
        out.append(sum(((-(n + 1)*r - (i - r))*g[r]*out[i - r] for r in range(1, i + 1)), ctx.constant(0))*fmpq(1, i))
    return out

def coeff(k, N0, num, den):
    """[L^k] e^{bL} S^{n+1} 0F1(nu+1; a^2L^2/4) with nu+1=n-k+d/2, cleared of denominators."""
    n = S + N0
    up = lambda p: sum((p[i]*Bv**i for i in range(p.degree() + 1)), ctx.constant(0))
    num, den = up(num), up(den)
    a2 = ((n + 3)*fmpq(1, 2) - 3*Bv)**2
    e, K = elem(k, n), k//2
    tail = [ctx.constant(1)]
    for i in reversed(range(K)):
        tail.append(tail[-1]*(2*(n - k + i)*den + num))
    out, pref = ctx.constant(0), ctx.constant(1)
    for q in range(K + 1):
        inner = sum((e[i]*Bv**(k - 2*q - 2*i)*fmpq(1, factorial(k - 2*q - 2*i)) for i in range(K - q + 1)), ctx.constant(0))
        out += inner*pref*tail[K - q]*fmpq(1, factorial(q))
        pref *= a2*den*fmpq(1, 2)
    return out

def bern_ok(p, lo, hi):
    """Every s-coefficient of p(s,b) is certified >=0 on [lo,hi] by Bernstein coefficients."""
    rows = {}
    for (i, j), c in p.to_dict().items():
        rows.setdefault(i, {})[j] = c
    return all(nonneg(fmpq_poly([r.get(j, 0) for j in range(max(r) + 1)]), lo, hi) for r in rows.values())

if __name__ == "__main__":
    for k in map(int, sys.argv[1:]):
        worst = 0
        for lo, hi, num, den, _ in pieces():
            for N0 in range(max(k, 6), 200):
                if bern_ok(coeff(k, N0, num, den), lo, hi):
                    break
            else:
                N0 = None
            worst = None if N0 is None or worst is None else max(worst, N0)
        print(f"k={k}: positive for all n >= {worst}", flush=True)
