"""All-level, all-spin positivity certificate, one mass box at a time. usage: alllevels.py I0 I1 [boxes=200]

g=1+m^2 in [0,4/3], z=L/2, c=n+1, kappa=c+2-3g, w=2j+d-1, k=n-j=2P+eps. The coefficient (n,j) is a positive factor times
T=sum_u g^(2u)/(2u+eps)! h_(P-u), with (z/sinh z)^c 0F1(;j+d/2;(kappa z)^2/4)=sum_p h_p z^(2p) and
2p(2p-1+w) h_p = sum_{r=2}^{p+1} alpha_r M(p,r) h_(p+1-r), alpha_r=2^(2r-1)/(2r)!.
Bulk: M(p,r)>=0 for p<=P-q gives h_p>0 there. Strip: T>=sum_{R=q}^{P} E_R h_(P-R) with E_R>=0.
Both are coefficientwise certificates in j and nonnegative slacks. P<q is certified trajectory by trajectory for n>=61.
All use one d>=D_c-1 per box, so every spin of a level n>=61 is >=0 at that d, hence at every lower D.
Levels n<=60 are certify.py. The last line printed is the verdict for the boxes run.
"""
import sys
from math import factorial
from flint import fmpq, fmpq_mpoly_ctx, fmpq_poly, Ordering
from certify import nonneg
import trajectories

ctx = fmpq_mpoly_ctx.get(["j", "X", "Y", "Q", "t"], Ordering.lex)
J, X, Y, Q, T = ctx.gens()
ONE = ctx.constant(1)

def alpha(r):
    return fmpq(2**(2*r - 1), factorial(2*r))

def M(p, r, c, g, w):
    m = p + 1 - r
    s = 2 - 3*g
    return (s*(2*c + s)*r*(2*r - 1)*fmpq(1, 2) + c*(c*(2*r - 1) - 1 - w*(r - 1))
            - 2*m*(2*m - 1 + 2*c*(r - 1) + w))

def positive(p):
    """Every coefficient in (j,X,Y,Q) is a polynomial in t certified >=0 on [0,1]."""
    rows = {}
    for e, v in p.to_dict().items():
        rows.setdefault(e[:4], {})[e[4]] = v
    return all(nonneg(fmpq_poly([r.get(i, 0) for i in range(max(r) + 1)]), fmpq(0), fmpq(1)) for r in rows.values())

def bulk(q, eps, g, d):
    """M(p,r) for p<=P-q, slacks X=P-q-p, Y=r-2, Q=m."""
    r, p = Y + 2, Y + Q + 1
    P = p + q + X
    return M(p, r, J + 2*P + eps + 1, g, 2*J + d - 1)

def strip(q, eps, g, d):
    """Numerator of E_R/alpha_(R+1), slacks X=R-q, Y=P-R."""
    R, P = X + q, X + Y + q
    c, w = J + 2*P + eps + 1, 2*J + d - 1
    den = [(P - u)*2*(2*(P - u) - 1 + w) for u in range(q)]
    f = []
    for a in range(q):
        term = ONE*fmpq(1, factorial(2*a + eps))*g**(2*a)
        for v in range(a):
            term *= den[v]
        for u in range(a):
            x = f[u]*M(P - u, ONE*(a - u + 1), c, g, w)*alpha(a - u + 1)
            for v in range(u + 1, a):
                x *= den[v]
            term += x
        f.append(term)
    out = ctx.constant(0)
    for u in range(q):
        x = f[u]*M(P - u, R - u + 1, c, g, w)*fmpq(1, 4**u)
        for v in range(2*u):
            x *= 2*R + 2 - v
        for v in range(u + 1, q):
            x *= den[v]
        out += x
    return out

def low(q, eps, g0, g1, d):
    """Trajectories k=2P+eps with P<q, for every n>=61."""
    return all(trajectories.bern_ok(trajectories.coeff(2*P + eps, 61, fmpq_poly([d]), fmpq_poly([1])), g0/2, g1/2)
               for P in range(q))

def d_upper(g):
    """max over [g, ...] of min(D2,D3)-1, both decreasing where used; >= D_c-1."""
    d3 = 27*(2 - g)/(2 + g)
    return min(d3, (5 - 3*g)**2/(1 - g*g)) if g < fmpq(1, 2) else d3

def box(g0, g1, eps):
    """Smallest strip width q that certifies the box, or None."""
    g, d = g0 + (g1 - g0)*T, d_upper(g0)
    for q in range(1, 9):
        if positive(bulk(q, eps, g, d)) and positive(strip(q, eps, g, d)):
            return q if low(q, eps, g0, g1, d) else None
    return None

if __name__ == "__main__":
    N = int(sys.argv[3]) if len(sys.argv) > 3 else 200
    lo, hi, widths = int(sys.argv[1]), int(sys.argv[2]), []
    for i in range(lo, hi):
        g0, g1 = fmpq(4*i, 3*N), fmpq(4*(i + 1), 3*N)
        widths.append((box(g0, g1, 0), box(g0, g1, 1)))
        if None in widths[-1]:
            print(f"box {i} FAILED: m^2 in [{float(g0) - 1:.5f}, {float(g1) - 1:.5f}]")
    ok = sum(None not in w for w in widths)
    print(f"boxes {lo}-{hi - 1} of {N}: {ok}/{hi - lo} certified, widths {sorted({x for w in widths for x in w if x})}")
