"""Independent checks for the review of tendim/SIGMA.md. Usage: python -B -X utf8 check.py (alpha' = 1)."""
import numpy as np
import sympy as sp
from scipy.special import eval_gegenbauer, gammaln


def massless_moments():
    """k-th P^2 derivative at P = 0 of the two-gluon cut, int dOmega_8 1/((1-n.n1)(1-n.n2)), from SO(9) waves l <= N."""
    x, w = np.polynomial.legendre.leggauss(3000)
    out = []
    for N in (50, 100, 200, 400, 800):
        l = np.arange(N + 1)
        lnC1 = gammaln(l + 7) - gammaln(7) - gammaln(l + 1)                         # C_l^{7/2}(1)
        a = np.array([(w * (1 - x) ** 2 * (1 + x) ** 3 * eval_gegenbauer(n, 3.5, x)).sum() for n in l]) / np.exp(lnC1)
        dim = (2 * l + 7) / 7 * np.exp(lnC1)
        c = dim * a ** 2                                                            # coefficients of P_l, all >= 0
        lam = l * (l + 7.)
        out.append([(c * lam ** k).sum() for k in range(4)])
    out = np.array(out)
    print('1. two-gluon cut, partial sums N = 50..800 of the moments of l(l+7), relative to N = 50')
    for k in range(4):
        print('   k = %d ' % k, np.round(out[:, k] / out[0, k], 4))
    inc = np.diff(out[:, 2])
    print('   k = 2 increments per doubling', np.round(inc, 3), '(constant: logarithmic divergence)')
    assert abs(inc[-1] / inc[-2] - 1) < .05 and out[-1, 3] > 100 * out[0, 3] and abs(out[-1, 1] / out[-2, 1] - 1) < 1e-3


def lnchi(y, L, sg, J=14):
    s = y * (L - y) / (2 * L)
    for j in range(J):
        s = s + np.log(1 + sg * np.exp(-j * L - y)) + np.log(1 + sg * np.exp(-(j + 1) * L + y))
    return s


def XY(g, order):
    """X, Y from four (possibly complex) gaps in cyclic order; order lists the legs."""
    L = sum(g)
    pos = dict(zip(order, (0, g[0], g[0] + g[1], g[0] + g[1] + g[2])))
    d = lambda i, j, sg: lnchi(pos[j] - pos[i] if order.index(j) > order.index(i) else pos[i] - pos[j], L, sg)
    a, b = d(1, 3, 1) + d(2, 4, 1), d(1, 4, 1) + d(2, 3, 1)
    return a - b, d(1, 2, -1) + d(3, 4, -1) - a


def moments_from_moduli():
    """Large-L part of int dmu (-Y)^k delta(X - X0): it grows with the cutoff in L for k >= 2, and X derivatives do not help."""
    print('2. order 1,2,3,4, long strip: X = ac/L, -Y = bd/L. F_k(X0; Lmax), and with X^2 d^2/dX^2 (m = 2)')
    g, w = np.polynomial.legendre.leggauss(400)

    def F(X, Lmax, k):
        s, ws = (g + 1) / 2, w / 2
        lo = np.log(20.)
        lL = lo + (np.log(Lmax) - lo) * s
        tot = 0
        for l, wl in zip(np.exp(lL), ws * (np.log(Lmax) - lo)):
            # a = al, c = X/al (fractions times L), rest = 1 - a - c split as b, d
            q = X / l
            r = np.sqrt(max(1 - 4 * q, 0))
            u0, u1 = np.log((1 - r) / 2), np.log((1 + r) / 2)
            u = u0 + (u1 - u0) * s
            rest = 1 - np.exp(u) - q * np.exp(-u)
            beta = sp.gamma(k + 1) ** 2 / sp.gamma(2 * k + 2)
            tot += wl / l * (ws * (u1 - u0) / l * l ** k * rest ** (2 * k + 1)).sum() * float(beta)
        return tot
    for k in (1, 2, 3):
        f = [F(1., M, k) for M in (1e3, 1e4, 1e5)]
        h = .05
        d2 = [(F(1 + h, M, k) - 2 * F(1., M, k) + F(1 - h, M, k)) / h ** 2 for M in (1e3, 1e4, 1e5)]
        print('   k = %d  F' % k, np.round(f, 4), '  F\'\'', np.round(d2, 4))


def family():
    """Repair of Lemma A: 4 pi^2 tau int_{X>0} dmu X e^{-tau X} e^{P^2 Y} -> e^{-P^2 ln(tau)/2} at fixed s = P^2 ln tau, no moments."""
    from scipy.stats import qmc
    u = qmc.Sobol(4, seed=3).random_base2(19).clip(1e-9, 1 - 1e-9)
    x, c = u[:, 1:].T, lambda a: np.cos(2 * np.pi * a)
    f = 2 * (c(x[2]) + c(x[0] - x[1]) - c(x[1]) - c(x[0] - x[2]))
    y = np.log(4 * np.abs(np.sin(np.pi * x[0]) * np.sin(np.pi * (x[1] - x[2]))))
    print('3. closed end, ratio to e^{-s/2} for ln tau = 10, 30, 100, 300')
    for s in (.5, 2., 6.):
        r = []
        for lt in (10., 30., 100., 300.):
            P2, l0 = s / lt, 2 * np.pi ** 2 / 3
            l = l0 + (lt + 12 - l0) * u[:, 0]
            z = np.where(f > 0, f * np.exp(lt - l), 0)
            r.append(4 * np.pi ** 2 * (z * np.exp(-z + P2 * (y - l / 2))).mean() * (lt + 12 - l0) / (2 * np.pi ** 2) * np.exp(s / 2))
        print('   s = %.1f ' % s, np.round(r, 3))
        assert abs(r[-1] - 1) < .03


def deformation():
    """Finite deformation for the two kinds of order: Im X / (eps s), and the real part of the exponent at y eps = 4 P^2."""
    rng = np.random.default_rng(5)
    print('4. contour deformation at finite eps')
    for order, up in (((1, 3, 2, 4), (0, 2)), ((1, 2, 3, 4), (0, 2))):
        L = 10 ** rng.uniform(1.2, 3, 200000)
        g = rng.dirichlet(np.full(4, .35), L.size).T * L                # strongly peaked at small gaps
        s = g[up[0]] * g[up[1]] / L
        if order == (1, 3, 2, 4):
            s = s + g[1] * g[3] / L
        k = (s >= 4) & (g.min(0) > 1e-12)
        g, s = g[:, k], s[k]
        for eps in (.02, .1):
            ph = np.array([1 + 1j * eps if i in up else 1 - 1j * eps for i in range(4)])
            X, Y = XY(list(g * ph[:, None]), order)
            P2 = .05
            y = 4 * P2 / eps
            re = -y * X.imag + P2 * (Y + X / 2).real
            print('   order', order, 'eps %.2f: min Im X/(eps s) %.3f, max Re exponent %.3f, points %d'
                  % (eps, (X.imag / eps / s).min(), re.max(), s.size))
            assert (X.imag / eps / s).min() > .5 and re.max() < 1


def lemma_b():
    """The regulated sum rule on A = -(-z)^a, |A| ~ |t|^{2a} with a < 1, and why every eps > 0 is needed in L1."""
    import mpmath as mp
    a, z1, z2 = mp.mpf('.9'), mp.mpf(-1), mp.mpf(-2)
    A = lambda y2: -y2 ** a                                               # value at z = -y2
    print('5. Lemma B: regulated integral minus (value + residues); share of the residues')
    for eta in (.5, .1, .02):
        k = lambda x: 1 / ((1 + (eta * x) ** 2) * mp.cosh(eta * x))
        lhs = mp.quad(lambda x: 2 * x * k(x) * mp.sin(mp.pi * a) * x ** (2 * a) / ((x * x - z1) * (x * x - z2)), [0, 1, 5, 30, 200, 2000, mp.inf]) / mp.pi
        ker = lambda z: 1 / ((z - z1) * (z - z2))
        kk = lambda z: 1 / ((1 + eta ** 2 * z) * mp.cos(eta * mp.sqrt(-z)))
        rhs = (kk(z1) * A(-z1) - kk(z2) * A(-z2)) / (z1 - z2)
        res = A(1 / eta ** 2) * ker(-1 / eta ** 2) / eta ** 2 / mp.cos(1)
        for n in range(4000):
            yk = mp.pi * (n + mp.mpf(.5)) / eta
            res += A(yk ** 2) * ker(-yk ** 2) / (1 - (eta * yk) ** 2) * 2 * yk / eta * (-1) ** (n + 1) * (-1)
        # cos(eta y) near y_k: d/dz cos(eta sqrt(-z)) = eta sin(eta y)/(2 y), sin = (-1)^n
        best = min((abs(lhs - rhs - sg * r2) for sg, r2 in ((1, res), (-1, res))))
        print('   eta %.2f  lhs %s  rhs without residues %s  residues %s  mismatch %s' % (eta, mp.nstr(lhs, 8), mp.nstr(rhs, 8), mp.nstr(res, 5), mp.nstr(best, 3)))


def colour_and_anomaly():
    """trR^6 count with extra gravitino multiplets, and the (trF^3)^2 term for SU(4), SU(5), where trF^6 is not independent."""
    half, three, dual = 1, 495, -992                                      # trR^6 weights of spin 1/2, 3/2, self-dual tensor
    grav = three + half                                                   # gravitino and dilatino of opposite chirality
    iib = grav + dual                                                     # 8_s (8_v + 8_s): second gravitino, dilatino, self-dual form
    iia = -(three + half)                                                 # 8_c (8_v + 8_s)
    print('6. trR^6: gravity multiplet %d, extra gravitino multiplets %d and %d, vector multiplet -1' % (grav, iib, iia))
    assert grav == 496 and iib == iia == -496
    p2, p3, p4 = sp.symbols('p2 p3 p4')
    for n in (4, 5):
        x = sp.symbols('x1:%d' % n)
        xs = list(x) + [-sum(x)]
        p = lambda k: sum(t ** k for t in xs)
        assert sp.expand(p(6) - (sp.Rational(3, 4) * p(2) * p(4) + sp.Rational(1, 3) * p(3) ** 2 - sp.Rational(1, 8) * p(2) ** 3)) == 0
        adj = sum((s - t) ** 6 for s in xs for t in xs)
        assert sp.expand(adj - (2 * n * p(6) + 30 * p(2) * p(4) - 20 * p(3) ** 2)) == 0
        print('   SU(%d): coefficient of (trF^3)^2 in Tr_adj F^6 = %s, not divisible by trF^2' % (n, sp.Rational(2 * n, 3) - 20))


def dimension():
    """Gaussian e^{-P^2 tau/2}: -d/dP^2 of P_l(1 - 2P^2/t) at 0 is b^2/(2d) with b = 2l/sqrt t; SO(7) gives d = 6, not 7."""
    l, z, t = 40, sp.symbols('z'), 1
    C = sp.gegenbauer(l, sp.Rational(5, 2), z)
    slope = sp.diff(C, z).subs(z, 1) / C.subs(z, 1)
    print('7. SO(7) slope P_l\'(1)/(l(l+5)) =', sp.nsimplify(slope / (l * (l + 5))), ' -> impact parameter space has six dimensions')
    assert slope == sp.Rational(l * (l + 5), 6)


def runge():
    """Step of the counterexample to Lemma B: signed strength at t in [3, 4] hides unit strength at t = 1 on the whole line t = iy."""
    import mpmath as mp
    print('8. sup over y of |1/(1+y^2) + sum c_j/(t_j^2+y^2)| with t_j in [3,4], and sum |c_j|')
    mp.mp.dps = 60
    err = []
    for n in (2, 4, 8, 14):
        nod = [mp.mpf(7) / 2 + mp.cos(mp.pi * (j + mp.mpf(1) / 2) / n) / 2 for j in range(n)]
        zt = [t ** 2 for t in nod]
        v = [4 * mp.tan(mp.pi * (2 * i + 1) / 320) ** 2 for i in range(80)]
        c = mp.qr_solve(mp.matrix([[1 / (z + x) for z in zt] for x in v]), mp.matrix([-1 / (1 + x) for x in v]))[0]
        e = max(abs(1 / (1 + x) + sum(cj / (z + x) for cj, z in zip(c, zt))) for x in [4 * mp.tan(mp.pi * mp.mpf(i) / 1202) ** 2 for i in range(601)])
        err.append(e)
        print('   %2d sources: sup %s   sum|c| %s' % (n, mp.nstr(e, 3), mp.nstr(sum(abs(x) for x in c), 3)))
    assert err[-1] < err[0] / 10


if __name__ == '__main__':
    massless_moments()
    moments_from_moduli()
    family()
    deformation()
    lemma_b()
    colour_and_anomaly()
    dimension()
    runge()
