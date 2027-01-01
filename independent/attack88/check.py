"""Attack on the sharp Theorem OO of tendim/GAUSS.md. Usage: python -B -X utf8 check.py (under a minute)"""
from math import pi
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, linprog
from scipy.sparse import lil_matrix
from scipy.special import jv


def leaf_equations():
    """Lattice proof of both equations: a boost of rapidity rho turns (Q_i, p_R); the integrand is tau2^(k/2) P qbar^(p^2/2)."""
    q, j, t, s, k = sp.symbols('q j t s k', positive=True)      # s = p_R^2, t = tau2
    v = 1 / (4 * sp.pi * t)
    P = {'iiii': q**4 - 6 * v * q**2 + 3 * v**2, 'iijj': (q**2 - v) * (j**2 - v)}
    b = 2 * sp.pi * t                                           # weight exp(-b s) at fixed norm of the charge

    def lap(p):
        """Sum over the k directions of the second derivative of p(q) exp(-b s) under dq = p_a, dp_a = q."""
        # second derivative along a: p'' p_a^2 + p' q - 4 b q p_a^2 p' + p (4 b^2 q^2 p_a^2 - 2 b (q^2 + p_a^2))
        d1, d2 = sp.diff(p, q), sp.diff(p, q, 2)
        return d2 * s + k * d1 * q - 4 * b * q * s * d1 + p * (4 * b**2 * q**2 * s - 2 * b * (k * q**2 + s))

    # t^2 d/d(tau-bar) of t^(k/2) X qbar^(p^2/2) at fixed holomorphic part, up to a constant
    dbar = lambda X: t**2 * (sp.diff(X, t) + k / (2 * t) * X - 2 * sp.pi * s * X)
    for name, target in (('iijj', lambda m: 2 * m[0] * P['iiii'] + m[1] * P['iijj']), ('iiii', lambda m: m[1] * P['iiii'])):
        m = sp.symbols('m0:2')
        mon = [(a, c, n) for a in range(0, 8, 2) for c in ((0, 2) if name == 'iijj' else (0,)) for n in range(-1, 4)]
        x = sp.symbols('x0:%d' % len(mon))
        X = sum(xi * q**a * j**c * t**-n for xi, (a, c, n) in zip(x, mon))
        eq = sp.expand((lap(P[name]) - target(m) - dbar(X)) * t**4)
        sol = sp.solve(sp.Poly(eq, q, j, t, s).coeffs(), x + m, dict=True)[0]
        XX = sp.factor(X.subs(sol).subs({xi: 0 for xi in x}))
        print('  %s: a-coefficient %s, own coefficient %s, boundary term X = %s' % (
            name, sol.get(m[0], '-'), sp.expand(sol[m[1]]), XX))


def radial(k, nu, r1, n=4000):
    r = np.linspace(1e-6, r1, n)
    f = solve_ivp(lambda r, y: [y[1], nu * y[0] - (k - 1) / np.tanh(r) * y[1]], (1e-6, r1),
                  [1, nu * 1e-6 / k], rtol=1e-10, atol=1e-14, t_eval=r)
    return r, f.y[0]


def bounds(k, eta):
    mu, lam, e0 = 12 - 3 * k, 30 - 5 * k, 1 / (8 * (9 - k))
    top = 12 if eta > 1e-3 else 20 * eta**.5
    r, A = radial(k, mu - 1 / (4 * eta), min(top, 8))
    i = np.argmax(A < 0)
    r1 = np.interp(0, [A[i], A[i - 1]], [r[i], r[i - 1]])
    r, A = radial(k, mu, top)
    return r1, np.interp(eta / e0, 1 - A / radial(k, lam, top)[1], r)


def best_radius(k, eta, n=80):
    """Best radius as a radial linear program: averages about the ORIGINAL centre obey the same constraints. eta = None: small eta, units sqrt(eta)/kappa."""
    flat = eta is None
    mu, lam, et = (0, 0, 1) if flat else (12 - 3 * k, 30 - 5 * k, eta)
    w = (lambda r: r**(k - 1)) if flat else (lambda r: np.sinh(r)**(k - 1))

    def margin(R):
        """Smallest t with |F| <= eta a + t and a(R) = 1; the ball exists if t <= 0. Unknowns a_0..a_n, F_0..F_n, t."""
        h, m = R / n, n + 1
        E, U = lil_matrix((m, 2 * m + 1)), lil_matrix((n + 2 * m, 2 * m + 1))
        for i in range(n):
            wp, wm = w((i + .5) * h), w((i - .5) * h) if i else 0
            lo, hi = max(i - .5, 0) * h, (i + .5) * h
            vol = h * (hi - lo) * np.mean(w(lo + (hi - lo) * (np.arange(40) + .5) / 40)) / (wp + wm)
            for M, o, c in ((U, 0, lam), (E, m, mu)):           # Laplacian a <= lam a; Laplacian F = a/4 + mu F
                M[i, o + i + 1], M[i, o + i] = wp / (wp + wm), -1 - c * vol
                if i:
                    M[i, o + i - 1] = wm / (wp + wm)
            E[i, i] = -vol / 4
        for i in range(m):
            for row, sign in ((n + 2 * i, 1), (n + 2 * i + 1, -1)):
                U[row, m + i], U[row, i], U[row, 2 * m] = sign / et, -1, -1
        E[n, n] = 1
        cost = np.r_[np.zeros(2 * m), 1]
        sol = linprog(cost, U.tocsr(), np.zeros(n + 2 * m), E.tocsr(), np.r_[np.zeros(n), 1], [(0, None)] * m + [(None, None)] * (m + 1),
                      method='highs', options=dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10))
        assert sol.status == 0
        return sol.fun
    top = 2 * J(k) + (8 * k)**.5 if flat else sum(bounds(k, eta))
    return brentq(margin, .3 * top, top, xtol=1e-3)


def profile(k):
    """Small eta, explicit solution: F = -eta a inside r0 with Lap a = -a/4 (units sqrt(eta)/kappa), then Lap a = 0 until F = eta a."""
    nu, best = k / 2 - 1, 0
    for r0 in np.linspace(.01, 1.99 * J(k), 60):
        a, da = jv(nu, r0 / 2) * (r0 / 2)**-nu, -.5 * jv(nu + 1, r0 / 2) * (r0 / 2)**-nu
        end = lambda r, y: y[2] - y[0]
        end.terminal = True
        sol = solve_ivp(lambda r, y: [y[1], -(k - 1) / r * y[1], y[3], y[0] / 4 - (k - 1) / r * y[3]], (r0, 60), [a, da, -a, -da],
                        events=end, rtol=1e-8, atol=1e-10)
        best = max([best, *sol.t_events[0]])
    return best


def J(k):
    return pi / 2 if k == 1 else brentq(lambda z: jv(k / 2 - 1, z), 1.5, 1.6 + .75 * k)


def e8e8(k, R, A, rho):
    """F_iiii, F_iijj (common factor dropped); i in E8, j in E8', torus of radii R, Wilson line A of i on circle 1, boost rho."""
    n, w = np.arange(-int(4 * R) - 9, int(4 * R) + 10), np.arange(-2, 3)
    out = np.zeros(2)
    xs, ws = np.polynomial.legendre.leggauss(16)
    t1s = np.r_[(xs + 1) / 4 - .5, (xs + 1) / 4]
    pts = [(t1, np.sqrt(1 - t1**2), wt / 4) for t1, wt in zip(t1s, np.r_[ws, ws])]
    ug, uw = np.polynomial.legendre.leggauss(40)
    N, W = np.meshgrid(n, w, indexing='ij')
    Q = np.arange(-4, 4.5, .5)
    qq, NN, WW = Q[:, None, None], N[None], W[None]
    c = NN - qq * A - WW * A**2 / 2
    pl, pr = (c + WW * R**2) / (2**.5 * R), (c - WW * R**2) / (2**.5 * R)
    qi = qq + WW * A
    Qi, pR = np.cosh(rho) * qi - np.sinh(rho) * pr, np.cosh(rho) * pr - np.sinh(rho) * qi
    lat = (qq**2 / 2 + NN * WW)                                  # holomorphic weight; the rest is |q|^(p_R^2)
    lat = lat * np.ones_like(pR)
    pr2 = pR**2
    ns, nh = np.arange(-7, 8), np.arange(-7, 7) + .5
    for t1, b, wt in pts:
        for y, wy in zip((ug + 1) / 2, uw / 2):                  # t = b * exp(L y), up to t = 3
            L = np.log(3 / b)
            t = b * np.exp(L * y)
            tau = t1 + 1j * t
            q = np.exp(2j * pi * tau)
            v = 1 / (4 * pi * t)
            th3, th4, th2 = (q**(ns**2 / 2)).sum(), ((-1.)**ns * q**(ns**2 / 2)).sum(), np.exp(1j * pi * tau * nh**2).sum()
            d3, d4, d2 = (ns**2 * q**(ns**2 / 2)).sum(), ((-1.)**ns * ns**2 * q**(ns**2 / 2)).sum(), (nh**2 * np.exp(1j * pi * tau * nh**2)).sum()
            integer = Q == np.round(Q)
            rest = np.where(integer, (th3**7 + np.cos(pi * Q) * th4**7) / 2, th2**7 / 2)[:, None, None]
            z = rest * np.exp(2j * pi * tau * lat - 2 * pi * t * pr2)
            S0, S2, S4 = z.sum(), (Qi**2 * z).sum(), (Qi**4 * z).sum()
            E0, E2 = (th3**8 + th4**8 + th2**8) / 2, (d3 * th3**7 + d4 * th4**7 + d2 * th2**7) / 2
            g = np.exp(2j * pi * tau * N * W - pi * t * (N / R - W * R)**2).sum()
            eta24 = q * np.prod([(1 - q**m)**24 for m in range(1, 20)])
            f = t**(k / 2) * g**(k - 1) / eta24 * np.array([(S4 - 6 * v * S2 + 3 * v**2 * S0) * E0, (S2 - v * S0) * (E2 - v * E0)])
            out += wt * wy * L / t * f.real
    # t > 3: level matching leaves w = 0 and Q^2 = 2 (E8 roots, once) or Q = 0 (24 times)
    n = np.arange(-int(3 * R) - 9, int(3 * R) + 10)
    for y, wy in zip((ug + 1) / 2, uw / 2):
        L = np.log(1000)
        t = 3 * np.exp(L * y)
        v, g, f = 1 / (4 * pi * t), np.exp(-pi * t * n**2 / R**2).sum(), np.zeros(2)
        for q0, mult, ej in ((0, 24 + 84 + 240, 60 - v * (24 + 84 + 240)), (1, 14, -14 * v), (-1, 14, -14 * v), (.5, 64, -64 * v), (-.5, 64, -64 * v)):
            p = (n - q0 * A) / (2**.5 * R)
            x, p = np.cosh(rho) * q0 - np.sinh(rho) * p, np.cosh(rho) * p - np.sinh(rho) * q0
            z = np.exp(-2 * pi * t * p**2)
            f += np.array([mult * ((x**4 - 6 * v * x**2 + 3 * v**2) * z).sum(), ej * ((x**2 - v) * z).sum()])
        out += wy * L / t * t**(k / 2) * g**(k - 1) * f
    return out


print('1. Leaf equations from the lattice (rapidity rho = kappa phi)')
leaf_equations()

print('  At a root (t -> infinity) X = -8 pi q^4 j^2; for the 24 neutral states X = +3/(8 pi^2 t^3): in d = 4 (k = 6) this leaves constant sources')
print('  of the opposite sign, S in the F_iijj equation and 8 * 5 S = 40 S in the one for a')

print('2. Constants: mu against -(k-1)^2/4, positivity of A_mu, end of the ratio')
for k in range(1, 7):
    mu, lam = 12 - 3 * k, 30 - 5 * k
    A, B = radial(k, mu, 12)[1], radial(k, lam, 12)[1]
    assert A.min() > 0 and np.all(np.diff(A / B) < 1e-12) and 6 + k > (k - 1)**2 / 4 and mu >= -(k - 1)**2 / 4
    print('  k = %d: mu %d >= %.2f, A_mu/A_lam(12) = %.1e' % (k, mu, -(k - 1)**2 / 4, A[-1] / B[-1]))

print('3. Best possible radius (linear program) against R1 + R2')
for k in range(1, 7):
    e = 1 / (16 * (9 - k))
    print('  k = %d: small eta, units sqrt(eta)/kappa: best %.2f, explicit solution %.2f, 4 sqrt k = %.2f, R1 + R2 = %.2f; half the threshold: best %.3f, R1 + R2 = %.3f' % (
        k, best_radius(k, None), profile(k), 4 * k**.5, 2 * J(k) + (8 * k)**.5, best_radius(k, e), sum(bounds(k, e))))

print('4. SO(32) on a circle, A_i = 1/2, A_j = 0: L = distance to the meeting, eta = L^2/12 from F ~ B_2')
for R in (3, 100):
    best = 9
    for qi in (-1, 0, 1):
        for qj in (-1, 1):
            for n in range(-3, 4):
                for w in (-1, 0, 1):
                    c = n - qi / 2 - w / 8
                    p, Q = abs(c - w * R * R) / (2**.5 * R), abs(qi + w / 2)
                    if qi * qi + 1 + 2 * n * w == 2 and Q > p:
                        best = min(best, np.arctanh(p / Q))
    print('  R = %3d: L = %.5f, eta = %.3g, (R1 + R2)/L = %.3f' % (R, best, best**2 / 12, sum(bounds(1, best**2 / 12)) / best))

print('5. E8 x E8, i and j in different factors, no Wilson line for j: no root is reachable (q_j-part has norm 2)')
r, h = sp.symbols('r h', positive=True)
k = sp.symbols('k')
a, F = sp.cosh(r)**-5, -sp.cosh(r)**-3 / 48
lap = lambda f, k: sp.diff(f, r, 2) + (k - 1) * sp.coth(r) * sp.diff(f, r)
assert sp.simplify((lap(F, k) - a / 4 - (12 - 3 * k) * F).rewrite(sp.exp)) == 0
print('  large torus: a ~ cosh^-5, F_iijj = -a cosh^2/48 solves the first equation; Lap a - lam a =',
      sp.factor(sp.simplify((lap(a, k) - (30 - 5 * k) * a) * sp.cosh(r)**7)), '/ cosh^7')
for kk in (4, 5, 6):
    e0 = 1 / (8 * (9 - kk))
    for e in (1.0001 / 48, (1 / 48 + e0) / 2):
        print('  k = %d, eta = %.5f (threshold %.5f): |F| > eta a at kappa r = %.3f; R1 + R2 = %.3f + %.3f' % (
            kk, e, e0, np.arccosh((48 * e)**.5), *bounds(kk, e)))
rho = np.arctanh(2**.5 / 3)                                      # shifts the Wilson line by the even integer 2R/3, so W masses return
print('  lattice integral, k = 4, same distance to the roots, kappa r = 0 and %.3f; large-torus limit of 48 F/a: -1 and %.4f' % (rho, -np.cosh(rho)**2))
for R in (3, 6, 12):
    x, y = e8e8(4, R, 2 / 3, 0), e8e8(4, R, 2 / 3, rho)
    print('    R = %2d: 48 F/a = %.4f, %.4f; F(r)/F(0) = %.4f (cosh^-3 = %.4f)' % (R, 6 * x[1] / x[0], 6 * y[1] / y[0], y[1] / x[1], np.cosh(rho)**-3))

for R in (3, 12):
    for Aj in (0, .05):
        best = []
        for w in (-3, -2, -1, 1, 2, 3):
            for qi in range(-60, 61, 2):                         # charges (qi, 0, ..., 0) in E8, none in E8'
                if (2 - qi**2) % (2 * w) == 0:
                    c = (2 - qi**2) // (2 * w) - qi * 2 / 3 - w * (4 / 9 + Aj**2) / 2
                    p, Q = abs(c - w * R * R) / (2**.5 * R), abs(qi + w * 2 / 3)
                    if Q > p and w * Aj:
                        best.append(np.arctanh(p / Q))
        print('  winding roots charged under j, R = %d, A_j = %.2f: %s' % (R, Aj, 'reached at kappa r = %.2f' % min(best) if best else 'none'))

print('6. Positivity: forward amplitude of (1,x)(1,-x) is F_iiii - 2 F_iijj x^2 + F_jjjj x^4 >= 0, so 0 <= F_iijj <= sqrt(F_iiii F_jjjj)')
for kk in range(1, 7):                                          # tensor on the extremal leaf: F_iijj = 1
    Fi, Fj = sp.Integer(9 - kk), sp.Rational(3, 7 - kk)
    lam = 30 - 5 * kk
    assert lam * Fj == (2 - kk) * Fj + 12 and lam == 2 * Fi + 12 - 3 * kk
    assert Fi * Fj >= 1
print('  the extremal solution F_iiii : F_iijj : F_jjjj = 9-k : 1 : 3/(7-k) satisfies it for all k, so it cannot give closure')
