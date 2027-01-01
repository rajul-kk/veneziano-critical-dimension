"""Independent checks: quadrature of the Gamma-function residue, the level-4 sliver, the all-level proof. usage: check.py gamma|sliver|audit|published|widths I0 I1"""
import random
import sys
from math import factorial
from flint import fmpq, fmpq_poly as P
from mpmath import mp, mpf, gamma, gegenbauer, quad
from alllevels import J, M, ONE, Q, X, Y, alpha, box, bulk, d_upper, strip
from certify import level, numer
from dc import branches

def gamma_coeff(n, j, mu, D):
    """Partial wave j of -Res_{s=mu+n} Gamma(mu-s)Gamma(mu-t)/Gamma(2mu-s-t), from the amplitude itself."""
    al, eps, s0 = (mpf(D) - 3)/2, mpf(10)**-20, mpf(mu) + n
    def res(x):
        s = s0 - eps
        t = (s0 - 4*mpf(mu))*(x - 1)/2
        return eps*gamma(mu - s)*gamma(mu - t)/gamma(2*mu - s - t)
    return quad(lambda x: (1 - x*x)**(al - mpf(1)/2)*gegenbauer(j, al, x)*res(x), [-1, -mpf(1)/3, mpf(1)/3 + mpf(1)/97, 1])

if sys.argv[1] == "gamma":
    mp.dps = 40
    for mu, n in ((mpf(1)/3, 3), (mpf("0.1"), 3), (mpf("-0.45"), 5), (mpf("-0.519"), 4), (mpf("-0.7"), 2)):
        D = branches(mu)[n]
        print("m^2", mp.nstr(mu, 4), "level", n, "D", mp.nstr(D, 8), "scalar at D-0.05, D, D+0.05:",
              [mp.nstr(gamma_coeff(n, 0, mu, D + e), 3) for e in (mpf("-0.05"), 0, mpf("0.05"))])
elif sys.argv[1] == "sliver":
    b, mu = fmpq(481, 2000), mpf("-0.519")
    br = branches(mu)
    print({k: mp.nstr(v, 9) for k, v in br.items()})
    d = fmpq(int((sorted(br.values())[0] + sorted(br.values())[1])/2*10**8), 10**8) - 1
    neg = [(n, j) for n in range(1, 41) for e in [level(n)] for j in range(n + 1) if numer(n, j, P([d]), P([1]), e)(b) < 0]
    print("just above D_c, negative up to level 40:", neg)
elif sys.argv[1] == "audit":
    random.seed(1)
    for _ in range(400):
        g, q, eps, j = fmpq(random.randint(0, 400), 300), 6, random.randint(0, 1), random.randint(0, 40)
        PP = random.randint(q, 25)
        d, c = d_upper(g), j + 2*PP + eps + 1
        w = 2*j + d - 1
        G = [g**(2*u)/factorial(2*u + eps) for u in range(PP + 1)]
        C = lambda p, r: alpha(r)*M(fmpq(p), fmpq(r), fmpq(c), g, w)/(2*p*(2*p - 1 + w))
        h = [fmpq(1)]
        for p in range(1, PP + 1):
            h.append(sum(C(p, r)*h[p + 1 - r] for r in range(2, p + 2)))
        F = []
        for a in range(q):
            F.append(G[a] + sum(F[u]*C(PP - u, a - u + 1) for u in range(a)))
        E = {R: sum(F[u]*C(PP - u, R - u + 1) for u in range(q)) for R in range(q, PP + 1)}
        T = sum(G[u]*h[PP - u] for u in range(PP + 1))
        R, clear = random.randint(q, PP), fmpq(1)
        for v in range(q):
            clear *= 2*(PP - v)*(2*(PP - v) - 1 + w)
        got = sum(v*fmpq(j)**e[0]*fmpq(R - q)**e[1]*fmpq(PP - R)**e[2] for e, v in strip(q, eps, g*ONE, d).to_dict().items())
        assert got == E[R]*clear/alpha(R + 1)
        n = j + 2*PP + eps
        direct = numer(n, j, P([d]), P([1]), level(n))(g/2)*fmpq(factorial(j)*2**(n - j), factorial(n))
        for i in range(PP):
            direct /= 2*(j + i) + d
        assert direct == g**eps*T == g**eps*sum((E[R] + G[R])*h[PP - R] for R in E)
        assert min(E.values()) >= 0 and min(h[:PP - q + 1]) >= 0
    print("400 random exact cases: recurrence, strip identity, strip() encoding and signs hold")
elif sys.argv[1] == "published":  # arXiv:2608.25183 eqs. S33, S42, S43: g=0, d=25, six-step strip
    s33 = (J**2 + 4*J*X*Y + 8*J*X + 8*J*Y**2 + 28*J*Y + 47*J + 8*X**2*Y + 12*X**2 + 24*X*Y**2 + 8*X*Y*Q + 124*X*Y + 16*X*Q
           + 154*X + 16*Y**3 + 16*Y**2*Q + 176*Y**2 + 56*Y*Q + 468*Y + 48*Q + 492)
    assert bulk(6, 0, 0*ONE, fmpq(25)) == s33
    p = strip(6, 0, 0*ONE, fmpq(25)).to_dict()
    scale = fmpq(1319504646933817344000000)/p[0, 0, 0, 0, 0]
    v = [x*scale for x in p.values()]
    print("bulk equals S33; strip: monomials", len(v), "degrees", [max(e[i] for e in p) for i in range(3)],
          "scale", scale, "all positive integers", all(x > 0 and x.q == 1 for x in v), "minimum", min(v))
elif sys.argv[1] == "widths":  # direct coefficients in the region the bulk and strip steps claim, levels <=60, both box ends
    lo, hi, count = int(sys.argv[2]), int(sys.argv[3]), 0
    E = [level(n) for n in range(61)]
    for i in range(lo, hi):
        g0, g1 = fmpq(4*i, 600), fmpq(4*(i + 1), 600)
        d, q = d_upper(g0), [box(g0, g1, 0), box(g0, g1, 1)]
        for g in (g0, g1):
            for n in [*range(6, 25), 40, 60]:
                y = E[n](P([g/2, (n + 3 - 3*g)/2]))
                for j in range(n + 1):
                    if (n - j)//2 >= q[(n - j) % 2]:
                        s, w = fmpq(0), fmpq(1)
                        for k in range((n - j)//2 + 1):
                            s += y[j + 2*k]*w
                            w *= fmpq((j + 2*k + 1)*(j + 2*k + 2), 4*(k + 1))/(j + k + d/2)
                        assert s >= 0, (i, n, j)
                        count += 1
    print(f"boxes {lo}-{hi - 1}: {count} direct coefficients >= 0")
