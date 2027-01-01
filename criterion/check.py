"""Self-attack on CRITERION.md: explicit inequalities, exact T against the contour and both limits, signs. usage: check.py constants|exact|saddle|hankel|signs|symbol"""
import random
import sys
import numpy as np
from flint import arb, arb_series, ctx, fmpq, fmpq_poly
from scipy.special import gammaln, ive, rgamma

ctx.prec = 256
SPLIT = arb(5)/4

def product_form(n, g, m2, d):
    """[c(n,j) for j=0..n] up to positive factors, exact."""
    a = (n - 3*m2)/2
    y = fmpq_poly([1])
    for i in range(1, n + 1):
        y *= fmpq_poly([g/2 + i - fmpq(n + 1, 2), a])
    out = []
    for j in range(n + 1):
        s, w = fmpq(0), fmpq(1)
        for k in range((n - j)//2 + 1):
            s += y[j + 2*k]*w
            w *= fmpq((j + 2*k + 1)*(j + 2*k + 2), 4*(k + 1))/(j + k + d/2)
        out.append(s)
    return out

def T(n, j, g, m2, d):
    """[z^(n-j)] of e^(gz) (z/sinh z)^(n+1) 0F1(;j+d/2;kappa^2 z^2/4), by power series."""
    k = n - j
    P, eps = k//2, k % 2
    old, ctx.cap, ctx.prec = ctx.prec, P + 1, 256 + 8*n
    s, h, G = [arb(1)], [arb(1)], [arb(1)]
    q = arb(n - 3*m2)**2/4
    for i in range(1, P + 1):
        s.append(s[-1]/((2*i)*(2*i + 1)))
        h.append(h[-1]*q/(i*(j + arb(d)/2 + i - 1)))
        G.append(G[-1]*arb(g)**2/((2*i + eps)*(2*i + eps - 1)))
    r = (arb_series(G)*arb_series(h)*(arb_series(s).log()*(-(n + 1))).exp())[P]*(arb(g) if eps else 1)
    ctx.prec = old
    return r

def sinhm(z, p):
    """log of sinh(z)^p on Re z>0."""
    return p*(z - np.log(2) + np.log1p(-np.exp(-2*z)))

def contour(n, j, g, m2, d, X, nodes=4000):
    """log-scale and value of (1/(pi i)) int_Gamma cosh or sinh(gz) z^(1-d/2) I_nu(kappa z)/sinh^(n+1) z, corner Re z=X."""
    kap, nu, scale = n - 3*m2, j + d/2 - 1, None
    F = lambda z: (np.log(ive(nu, kap*z) + 0j) + kap*z.real + sinhm(z, -(n + 1)) + (1 - d/2)*np.log(z)
                   + np.log((np.exp(g*z) + (-1)**(n - j)*np.exp(-g*z))/2))
    u, w = np.polynomial.legendre.leggauss(nodes)
    th, x = (u + 1)*np.pi/4, (u + 1)*X/2
    up, side = F(X + 1j*th), F(x + 0.5j*np.pi)
    scale = max(up.real.max(), side.real.max())
    # real part of the upper half, times 2/pi; the lower half is its complex conjugate
    v = (np.exp(up - scale)*1j*w*np.pi/4).sum() - (np.exp(side - scale)*w*X/2).sum()
    return scale, 2/np.pi*v.imag

def constants():
    """The explicit inequalities of steps 5 and 6, in ball arithmetic."""
    q = SPLIT*SPLIT.tanh()/2 - (SPLIT.sinh()/SPLIT.sin()).log()
    assert q > 0
    S, y2 = SPLIT.sinh()**2, (SPLIT/SPLIT.sinh())**2
    p2 = 1 - y2*((arb.pi()/2)**2 - SPLIT**2)/(2*SPLIT**2)**2
    rhs = lambda t: S*(1 + arb(t).sin()**2/S).log()
    p = p2.sqrt()
    assert arb("1.45")/2/p < rhs(SPLIT) and arb.pi()/4/p < rhs("1.45")
    N, worst = 400, 9.0  # (i) theta<=5/4, divided by theta^2, on N cells
    for i in range(N):
        t2 = (SPLIT**2*(2*i + 1)/(2*N)).union(SPLIT**2*i/N).union(SPLIT**2*(i + 1)/N)
        v = 1 - t2/3 + 2*t2**2/45 - t2**3/315  # below sin(theta)^2/theta^2
        gap = v - t2*v*v/(2*S)
        gap -= SPLIT/(SPLIT**2 + t2)
        assert gap > 0
        worst = min(worst, float(gap.lower()))
    print("q(5/4) =", q.str(5), " p0^2 =", p2.str(5), " step 6(i): gap/theta^2 >=", round(worst, 3))

def exact():
    """T against the product form, and the contour of step 3 against T."""
    random.seed(5)
    for _ in range(60):
        m2, g, d, n = fmpq(random.randint(-90, 90), 60), fmpq(random.randint(0, 80), 20), fmpq(random.randint(4, 160), 4), random.randint(6, 40)
        if n - 3*m2 > 0:
            c = product_form(n, g, m2, d)
            for j in (0, 1, n//2, n - 2):
                t = T(n, j, g, m2, d)
                assert (t > 0) == (c[j] > 0) and (t < 0) == (c[j] < 0)
    print("60 random points: the Taylor coefficient T has the sign of the product form")
    for n, j, g, m2, d in ((200, 0, 1., -1., 4.), (200, 21, .5, 2., 9.), (400, 101, 2., -1., 25.), (400, 60, 5., 3., 3.)):
        kap, nu = n - 3*m2, j + d/2 - 1
        sc, v = contour(n, j, g, m2, d, min(np.log(n)/2, 3))
        ref = T(n, j, fmpq(int(g*2), 2), fmpq(int(m2)), fmpq(int(d)))
        lg = float(abs(ref).log()) - gammaln(nu + 1) + nu*np.log(kap/2)
        print("contour/exact at", (n, j, g, m2, d), round(1.0*np.sign(v)*np.exp(sc + np.log(abs(v)) - lg)*(1 if ref > 0 else -1), 8))

def saddle():
    """Step 6: T over its leading term."""
    print("saddle regime, exact/leading term (tends to 1 as n grows):")
    for m2, g, d in ((-1, 1, 25), (2, 2, 3)):
        row = []
        for n in (100, 400, 1600):
            j, kap = n//2, n - 3*m2
            nu = j + d/2 - 1
            a = 1.0
            for _ in range(200):
                a = np.arcsinh(a*kap/nu)
            y, s = nu/kap, a/np.tanh(a)
            psi = s - y*np.log(1/np.tanh(a/2)) - np.log(np.sinh(a))
            k2 = (1 - np.tanh(a)/a)/np.sinh(a)**2
            G = np.log(np.cosh(g*a) if (n - j) % 2 == 0 else np.sinh(g*a))
            lead = (G + (1 - d/2)*np.log(a) - .5*np.log(s) - (1 + 3*m2)*np.log(np.sinh(a)) + kap*psi - np.log(kap*np.pi*np.sqrt(k2)))
            t = T(n, j, fmpq(g), fmpq(m2), fmpq(d))
            row.append(round(float(1 if t > 0 else -1)*np.exp(float(abs(t).log()) - gammaln(nu + 1) + nu*np.log(kap/2) - lead), 4))
        print("  m2,g,d =", (m2, g, d), row)

def hankel():
    """Step 7: T over its normalisation."""
    print("Hankel regime, T/normalisation at n=1e3, 1e4, 1e5, 1e6 against 1/Gamma(alpha+mu) (error ~ 1/log n):")
    for m2, g, d, mu in ((-1., 0., 3., 0.), (-1., 1., 3., .5), (2., 2., 2., 0.), (2., 2., 2., 1.), (3., 5., 2., 1.)):
        row = []
        for n in (10**3, 10**4, 10**5, 10**6):
            L, kap = np.log(n), n - 3*m2
            j = int(np.sqrt(mu*kap)*L)
            j += (n - j) % 2
            nu = j + d/2 - 1
            sc, v = contour(n, j, g, m2, d, L/2, 600)
            norm = ((n + 1)*np.log(2) - (3*m2 + 1)*L/2 + np.log(np.cosh(g*L/2)) + (1 - d)/2*np.log(L/2)
                    - .5*np.log(2*np.pi*kap) - nu**2/(kap*L))
            row.append(round(float(v*np.exp(sc - norm)), 3))
        print("  m2,g,d,mu =", (m2, g, d, mu), row, "->", round(float(rgamma((1 + g - 3*m2)/2 + mu)), 3))

def signs():
    """Theorem 1(b) at low levels."""
    for m2, g in ((2, 2), (3, 5), (4, 4), (2, 3)):  # alpha=1+r-m^2 = -3/2, -3/2, -7/2, -1
        for D in (3, 10, 26):
            assert all(min(product_form(n, fmpq(g), fmpq(m2), fmpq(D - 1))) < 0 for n in range(3*m2 + 6, 61))
    print("alpha <= 0: a negative coefficient at every level 3m^2+6..60, D = 3, 10, 26, four points")

def symbol():
    """Theorem 3 on the two-term symbol."""
    for w in (-2, -1):  # E = e^(3z) + w e^z
        out = []
        for n in (40, 80, 160):
            c = [T(n, j, fmpq(3), fmpq(0), fmpq(3)) + w*T(n, j, fmpq(1), fmpq(0), fmpq(3)) for j in range(n % 2, n, 2)]
            assert w == -2 or all(x > 0 for x in c)
            out.append(sum(1 for x in c if x < 0))
        print("symbol e^(3z) + w e^z, w =", w, ": number of negative coefficients with n-j even at n = 40, 80, 160:", out)

if __name__ == "__main__":
    globals()[sys.argv[1]]()
