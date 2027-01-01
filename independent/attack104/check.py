"""Checks for report.md: five-gluon step (D = 4), growth without the slope, growth clause near P = 0. Usage: python -B -X utf8 check.py"""
import itertools
import numpy as np
from scipy.special import eval_gegenbauer, gammaln, roots_jacobi

rng = np.random.default_rng(4)
rnd = lambda *s: rng.normal(size=s) + 1j * rng.normal(size=s)
br = lambda x, y: x[0] * y[1] - x[1] * y[0]


def jac(L, T):
    """Rank of d(sum lam_i ltil_i) at a point (n x 2 arrays)."""
    rows = []
    for i in range(len(L)):
        for a in range(2):
            m = np.zeros((2, 2), complex); m[a] = T[i]; rows.append(m.ravel())
            m = np.zeros((2, 2), complex); m[:, a] = L[i]; rows.append(m.ravel())
    return np.linalg.matrix_rank(np.array(rows), tol=1e-8)


def solve(L, T):
    """Fix the last two rows of T by momentum conservation."""
    T = T.copy()
    T[-2:] = np.linalg.solve(L[-2:].T, -L[:-2].T @ T[:-2])
    return T


def locus(eps, seed):
    """Five-point spinors with [12] = 0 and lam_P, 3, 4, 5 parallel up to eps; tilde spinors stay finite."""
    g = np.random.default_rng(seed)
    r = lambda *s: g.normal(size=s) + 1j * g.normal(size=s)
    q, q2, c, tr, a, b, l1, tP, t3 = r(2), r(2), r(4), r(4), *r(2), r(2), r(2), r(2)
    lam = np.outer(c, q) + eps * np.outer(tr, q2)               # P, 3, 4, 5
    # momentum conservation: sum c_i t_i = 0 and sum tr_i t_i = 0
    M = np.array([[c[2], c[3]], [tr[2], tr[3]]])
    t45 = np.linalg.solve(M, -np.array([c[0] * tP + c[1] * t3, tr[0] * tP + tr[1] * t3]))
    l2 = (lam[0] - a * l1) / b
    L = np.array([l1, l2, *lam[1:]]); T = np.array([a * tP, b * tP, t3, *t45])
    return L, T, lam[0], tP, a, b


def part_a():
    # singular set: generic smooth point, all lam parallel (smooth), both parallel (singular)
    L = rnd(5, 2); T = solve(L, rnd(5, 2))
    c = rnd(5); Lp = np.outer(c, rnd(2)); Tp = rnd(5, 2); Tp[4] = -(c[:4] @ Tp[:4]) / c[4]
    d = rnd(5); d[4] = -(c[:4] @ d[:4]) / c[4]
    ranks = jac(L, T), jac(Lp, Tp), jac(Lp, np.outer(d, rnd(2)))
    print('  Jacobian rank: generic %d, all lam parallel %d, both parallel %d' % ranks)
    for n in (4, 5):
        X, par, sing = 4 * n - 4, (n + 1) + (2 * n - 2), 2 * (n + 1) - 1
        print('  n = %d: codimension of lam-parallel %d, of the singular set %d' % (n, X - par, X - sing))
    assert ranks[:2] == (4, 4) and ranks[2] < 4
    # allowed poles of B_5(-++++): Delta_4 only for equal helicities, A_3 Yang-Mills
    h, found = (-1, 1, 1, 1, 1), []
    for i, j in itertools.combinations(range(5), 2):
        rest = [h[k] for k in range(5) if k not in (i, j)]
        for hP in (1, -1):
            for kind, total in (('[ ]', -1), ('< >', 1)):       # [ij] = 0 leaves the holomorphic vertex, helicity sum -1
                if h[i] + h[j] + hP == total and len({-hP, *rest}) == 1:
                    found.append('%s%d%d' % (kind, i + 1, j + 1))
    print('  poles left for (-++++), every pair, planar or not:', found)
    assert found == ['[ ]12', '[ ]13', '[ ]14', '[ ]15']         # 13 and 14 belong to other orderings
    # residue function on [12] = 0 near the parallel locus
    vals = []
    for eps in (1e-2, 1e-3, 1e-4, 1e-5):
        L, T, lP, tP, a, b = locus(eps, 11)
        assert abs(L.T @ T).max() < 1e-9 and jac(L, T) == 4
        D4 = br(lP, L[3]) * br(tP, T[3]) * br(tP, T[2]) * br(T[3], T[4]) / br(lP, L[2]) / br(L[3], L[4])
        A3 = br(L[0], lP) ** 4 / (br(L[0], L[1]) * br(L[1], lP) * br(lP, L[0]))
        vals.append([abs(x) for x in (br(T[4], T[0]), A3 / br(L[0], L[1]), D4, br(T[4], T[0]) * A3 / br(L[0], L[1]) * D4)])
    v = np.array(vals)
    print('  eps -> eps/10 factors: [51] %.4f  A_3/<12> %.4f  Delta_4 %.4f  product %.4f' % tuple(v[-1] / v[-2]))
    assert abs(v[-1, 3] / v[-2, 3] - 10) < .01 and v[-1, 0] > .01 and v[-1, 1] > .01
    # orbit of the rotations of (1,3) and (1,4): does it contain the scaling of leg 1?
    L = rnd(5, 2); T = solve(L, rnd(5, 2))
    def field(p, i, j, X):
        L, T = p[:10].reshape(5, 2), p[10:].reshape(5, 2)
        P = np.outer(L[i], T[i]) + np.outer(L[j], T[j])
        Y = -(np.linalg.inv(P) @ X @ P).T                        # dP = X P + P Y^T = 0
        dL, dT = np.zeros((5, 2), complex), np.zeros((5, 2), complex)
        for k in (i, j):
            dL[k], dT[k] = X @ L[k], Y @ T[k]
        return np.concatenate([dL.ravel(), dT.ravel()])
    basis = [np.array(m, complex) for m in ([[1, 0], [0, -1]], [[0, 1], [0, 0]], [[0, 0], [1, 0]])]
    # the fields and their first brackets (finite differences) span the tangent space of the orbit
    pt = np.concatenate([L.ravel(), T.ravel()])
    F = [(lambda p, i=i, j=j, X=X: field(p, i, j, X)) for i, j in ((0, 2), (0, 3)) for X in basis]
    def bracket(f, g, h=1e-5):
        return lambda p: (g(p + h * f(p)) - g(p - h * f(p)) - f(p + h * g(p)) + f(p - h * g(p))) / (2 * h)
    vecs = [f(pt) for f in F] + [bracket(f, g)(pt) for f, g in itertools.combinations(F, 2)]
    scale = np.zeros(20, complex); scale[:2], scale[10:12] = L[0], -T[0]
    s = np.linalg.svd(np.array(vecs), compute_uv=False)
    r0 = (s > 1e-4 * s[0]).sum()
    s1 = np.linalg.svd(np.array(vecs + [scale]), compute_uv=False)
    print('  orbit dimension %d, with the scaling of leg 1 added %d' % (r0, (s1 > 1e-4 * s1[0]).sum()))
    assert r0 == 8 and (s1 > 1e-4 * s1[0]).sum() == 8


def disk(s12, s34, s45, s23, s24):
    """(F^(23), F^(32)): A(12345) = F^(23) A_YM(12345) + F^(32) A_YM(13245), for large s23, s24 with positive real part."""
    R, s13 = abs(s23) + abs(s24), s45 - s12 - s23
    def yint(px, py, p24):                                      # int x^s45 (1-x)^px y^py (1-y)^s23 (1-xy)^(s24-p24)
        x, wx = roots_jacobi(60, px, s45); x, wx = (x + 1) / 2, wx / 2 ** (px + s45 + 1)
        ends, tot = [0, .5, 2, 5, 10, 20, 40, 80, 160], 0
        for k, (a, b) in enumerate(zip(ends, ends[1:])):
            a, b = a / R, b / R
            t, wt = roots_jacobi(40, 0, py) if k == 0 else np.polynomial.legendre.leggauss(40)
            y = a + (b - a) * (t + 1) / 2
            wt = wt * ((b / 2) ** (py + 1) if k == 0 else (b - a) / 2 * y ** py)
            tot += (wt * (1 - y) ** s23) @ (1 - np.outer(y, x)) ** (s24 - p24) @ wx
        return tot
    return s12 * s34 * yint(s34 - 1, s12 - 1, 0), s13 * s24 * yint(s34, s12, 1)


def part_b():
    s34, s35, s45, c3, c4 = .013, .021, .017, .7, 1.1
    s12 = s34 + s35 + s45
    def Fmat(z):
        rows = []
        for a, b, sa5, sb5, ca, cb in ((3, 4, s35, s45, c3, c4), (4, 3, s45, s35, c4, c3)):
            s2a, s2b = ca * z, cb * z                           # row (1,2,a,b,5)
            s1a = -s34 - sa5 - s2a
            f, g = disk(s12, s34, sb5, s2a, s2b)
            # BCJ: s1a A(1a2b5) + (s1a+s2a) A(12ab5) + (s1a+s2a+s34) A(12ba5) = 0
            x, y = f - g * (s1a + s2a) / s1a, -g * (s1a + s2a + s34) / s1a
            rows.append([x, y] if a == 3 else [y, x])
        return np.array(rows)
    for arg in (0, 1.2, 1.5):
        out = []
        for r in (300, 3000):
            F = Fmat(np.exp(1j * arg) * r); D = np.linalg.det(F)
            out.append((abs(np.linalg.inv(F)).max(), abs(D)))
        p = np.log(out[1][0] / out[0][0]) / np.log(10)
        print('  n = 5, arg z = %.1f: |F^-1| grows as z^%.4f (s12 = %.4f), |det F| as z^%.4f (expected %.4f)' % (
            arg, p, s12, np.log(out[1][1] / out[0][1]) / np.log(10), -2 * s12))
        assert abs(p - s12) < .01
    # four points: string * (1 + c stu), with A_YM ~ z; excluded only if the bound is asked at small s12
    for a in (.05, 1.5):
        f = lambda z: gammaln(1 + a) + gammaln(1 + z) - gammaln(1 + a + z) + np.log(z * (1 + a * z * (a + z)))
        p = (f(1e6) - f(1e5)) / np.log(10)
        print('  n = 4, s12 = %.2f: string(1 + stu) grows as z^%.3f; O(z^b), b < 2 is %s' % (a, p, 'violated' if p >= 2 else 'obeyed'))


def part_c():
    x, w = np.polynomial.legendre.leggauss(600)
    r, w = (x + 1) / 2, w / 2 * ((x + 1) / 2) ** 5 * (1 - (x + 1) / 2) ** 7 * (1 + 7 * (x + 1) / 2)
    low = np.inf
    for z0 in (1e-8, 1., 1e8):                                  # |z_1|, |z_2| from far below to far above t'^2, in units lam = 1
        for ratio in (1., 1.001, 1.1, 1.5, 2, 4, 10, 50, 300, 3000):
            P2 = r * r
            v = ratio - P2 / 2
            ker = v / ((v * v + z0) * (v * v + 2 * z0)); ker /= ker.mean()
            l = np.unique(np.linspace(0, 25 * ratio ** .5 + 8, 150).astype(int))[:, None]
            wave = eval_gegenbauer(l, 2.5, 1 - 2 * P2 / ratio) / np.exp(gammaln(l + 5) - gammaln(l + 1) - gammaln(5))
            val = (w * ker * wave).sum(1) * (1 + 2 * (l[:, 0] + 2.5) / ratio ** .5) ** 9
            low = min(low, val.min())
    print('  smallest scaled weight of a partial wave, t\' >= lam^2: %.2e' % low)
    assert low > 0
    # strength lost at P = 0: t^2 L^a E(L), growth constant C ~ P^-2a against the weight P^5
    print('  averaged leftover at the upper end, L from 1e4 to 1e6 (lam = 1); C(P) ~ P^-2a')
    for a in (0, 1, 2, 2.5, 3):
        J = [np.trapezoid(L ** a * np.exp(-L * p * p / 2) * p ** 5 * (1 - p) ** 7 * (1 + 7 * p), p)
             for L in (1e4, 1e5, 1e6) for p in [np.linspace(0, min(1, 12 / L ** .5), 20001)]]
        print('    a = %.1f: %s  int C P^5 dP %s' % (a, ' '.join('%.2e' % j for j in J), 'finite' if a < 3 else 'infinite'))
        assert (J[2] < J[0] / 5) == (a < 3)


if __name__ == '__main__':
    print('A. Theorem 35, D = 4'); part_a()
    print('B. Theorem 43'); part_b()
    print('C. Theorem I'); part_c()
