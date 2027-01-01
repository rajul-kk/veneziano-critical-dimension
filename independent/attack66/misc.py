"""Small checks for REPORT.md. Usage: python -X utf8 misc.py"""
import numpy as np
from math import gamma, pi, sqrt
from scipy.special import eval_gegenbauer


def massless():
    """Order q^0 of nu = 3, 4, 2 by hand expansion in q; averages of trigonometric polynomials, exact on the grid. Against the note's formulas."""
    I = lambda y: gamma((y + 1) / 2) / (sqrt(pi) * gamma(y / 2 + 1))
    g = (np.arange(32) + .5) / 32
    x, y, r = np.meshgrid(g, g + .01, g + .02, indexing='ij')
    s1, s2, c = np.sin(pi * x), np.sin(pi * y), lambda u: np.cos(2 * pi * u)
    for a, a13 in ((4, .7), (6, -1.3), (8, 2.1)):
        a14, u13, u14, u23, u24 = -a - a13, r + x - y, r + x, r - y, r
        kn1 = -2 * (a13 * (c(u13) + c(u24)) + a14 * (c(u14) + c(u23)))           # theta_4 to first order in q
        out = []
        for e, f in ((1, lambda u: -4j * np.cos(pi * u)), (-1, lambda u: 4 * np.sin(pi * u))):
            d1, d2 = 2 * e * (c(x) - 1), 2 * e * (c(y) - 1)                      # S = (1 + q d)/sin, theta^4/eta^12 = (1 + 8 e q)/q
            b0 = (1 - a) ** 2 / (s1 * s2) ** 2
            b1 = (-2 * a * (1 - a) * (d1 + d2) + a14 ** 2 * f(u14) * f(u23) * s1 * s2 - a13 ** 2 * f(u13) * f(u24) * s1 * s2) / (s1 * s2) ** 2
            out.append(((b1 + b0 * (8 * e + kn1)) * np.abs(s1 * s2) ** a).mean().real)
        t1, t2 = 1 / np.tan(pi * x) ** 2, 1 / np.tan(pi * y) ** 2                # nu = 2: S^2 = cot^2
        out.append((16 * (1 / s1 ** 2 - a * t1) * (1 / s2 ** 2 - a * t2) * np.abs(s1 * s2) ** a).mean())
        note = 8 * (((1 - a) * I(a - 2)) ** 2 + 2 * a * (1 - a) * I(a - 2) * I(a) + (a13 ** 2 + a14 ** 2) * I(a) ** 2)
        two = 16 * ((1 - a) * I(a - 2) + a * I(a)) ** 2
        print('   a = %d: nu = 3, 4, 2: %.8f %.8f %.8f   note: %.8f %.8f %.8f' % (a, *out, note, -note, two))


def functional():
    """Repair of Theorem I: a compactly supported weight in P^2 (support P < 1) under which every partial wave of SO(7)
    (scattering directions orthogonal to the two fixed polarisations in D = 10) is non-negative, including the P^2 dependence of measure and dispersive kernel. Usage of 'natural decay': (1 + 2l/sqrt(t))^-12."""
    x, w = np.polynomial.legendre.leggauss(1200)
    p, w = (x + 1) / 2, w / 2
    f = (1 - p) ** 7 * (7 * p + 1)                                 # Wendland function, positive definite in R^9
    for mu2 in (25., 400.):
        for t in (1.5, 2., 5., 20., 100., 1e3, 1e4):
            z = 1 - 2 * p * p / t
            kern = (t - p * p / 2) / (((t - p * p / 2) ** 2 + mu2) * ((t - p * p / 2) ** 2 + 2 * mu2))
            ls = np.unique(np.linspace(0, 12 * sqrt(t), 80).astype(int))   # impact parameter 2l/sqrt(t) up to 24; beyond that round-off
            val = np.array([(w * p ** 5 * f * kern * eval_gegenbauer(l, 2.5, z) / eval_gegenbauer(l, 2.5, 1.)).sum() for l in ls])
            scale = val[0] / (1 + ls * 2 / sqrt(t)) ** 12          # decay of the transform
            print('   mu^2 %4.0f  t %7.1f  lowest and last weight / l = 0 weight %.1e %.1e, lowest weight / natural decay %.2f' % (mu2, t, val.min() / val[0], val[-1] / val[0], (val / scale).min()))


def brackets():
    """TWOLEGS step 3: matrix form of the step-2 formula against the quoted coefficients (random labels)."""
    rng = np.random.default_rng(3)
    worst = 0
    for _ in range(200):
        m, n = rng.choice([-5, -3, -2, 1, 4, 6], 2)
        M = m + n
        if M == 0:
            continue
        A, B, C = rng.normal(size=(3, 8, 8))
        T, S, U = A - A.T, B + B.T, C + C.T
        S, U = (k - np.trace(k) / 8 * np.eye(8) for k in (S, U))
        lab = lambda a, b: (m * n / M * (b @ a - a @ b) + m * n / M ** 2 * (n * a.T @ b - m * b.T @ a)
                            + m * m / M * np.trace(b) * a - n * n / M * np.trace(a) * b)
        sym = lambda k: (k + k.T) / 2 - np.trace(k) / 8 * np.eye(8)
        Z, G = T @ S - S @ T, sym(S @ U)
        # R_M(sym X) = M^2 s_M(X): s enters with M^2 times the label
        worst = max(worst, np.abs(M * M * sym(lab(T, S)) + m * n * (m + 3 * n) / 2 * Z).max(),
                    np.abs(M * M * sym(lab(S, U)) + m * n * (m - n) * G).max(),
                    np.abs((lab(S, U) - lab(S, U).T) / 2 + m * n / M / 2 * (S @ U - U @ S)).max())
    return worst


if __name__ == '__main__':
    print('1. massless coefficients')
    massless()
    print('2. positive functional')
    functional()
    print('3. brackets of TWOLEGS step 3, largest error %.0e' % brackets())
    print('4. kappa^2 alpha^2/g^4, n = 2: own normalisation 1/(2^10 pi^7) = %.6e; D-brane 1/(8 (2 pi)^7) = %.6e'
          % (1 / (2 ** 10 * pi ** 7), 1 / (8 * (2 * pi) ** 7)))
