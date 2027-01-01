"""Numerical attack on Theorems 35 and 43. Usage: python check.py (one core, small RAM)."""
from itertools import permutations
from functools import lru_cache
import numpy as np
import mpmath as mp

rng = np.random.default_rng(100)
mp.mp.dps = 25


def mandelstams(n, z, seed):
    """Random s_ij with s_2j = c_j z + b_j + d_j/z and s_1j = P_j - s_2j, all c, d > 0 and s_ij > 0 for i, j > 2."""
    r = np.random.default_rng(seed)
    s = np.zeros((n, n), complex)
    for i in range(2, n):
        for j in range(i + 1, n):
            s[i, j] = s[j, i] = r.uniform(0.05, 0.15)
    total = -s.sum(1)
    c, d, b = r.uniform(0.5, 1.5, (3, n))
    c[-1], d[-1] = -c[2:-1].sum(), -d[2:-1].sum()
    s12 = s[2:, 2:].sum().real / 2
    b[-1] = -s12 - b[2:-1].sum()
    for j in range(2, n):
        s[1, j] = s[j, 1] = c[j] * z + b[j] + d[j] / z
        s[0, j] = s[j, 0] = total[j] - s[1, j]
    s[0, 1] = s[1, 0] = s12
    assert abs(s.sum(1)).max() < 1e-8 * max(1, abs(z))
    return s


def biadjoint(s, alpha, beta):
    """m(alpha|beta) up to an overall sign, by Berends-Giele double currents."""
    n = len(alpha)
    turn = lambda w: w[w.index(n - 1) + 1:] + w[:w.index(n - 1)]
    a, b = turn(tuple(alpha)), turn(tuple(beta))

    @lru_cache(None)
    def current(p, q, amputate=False):
        if len(p) == 1:
            return 1.0 if p == q else 0.0
        if set(p) != set(q):
            return 0.0
        tot = sum(current(p[:i], q[:j]) * current(p[i:], q[j:]) - current(p[i:], q[:j]) * current(p[:i], q[j:])
                  for i in range(1, len(p)) for j in range(1, len(q)))
        return tot if amputate else tot / sum(s[x, y] for k, x in enumerate(p) for y in p[k + 1:])

    return current(a, b, True)


def change(s, target, basis):
    """C with A(target) = C A(basis) for every solution of KK and BCJ."""
    m = lambda rows: np.array([[biadjoint(s, r, b) for b in basis] for r in rows])
    return m(target) @ np.linalg.inv(m(basis))


def lemma_c():
    for n in (4, 5, 6):
        basis = [(0, 1) + p + (n - 1,) for p in permutations(range(2, n - 1))]
        far = [(0,) + p for p in permutations(range(1, n)) if 1 not in (p[0], p[-1])]
        size = [abs(change(mandelstams(n, z, n), far, basis)).max() for z in (1e3, 1e4)]
        power = np.log10(size[1] / size[0])
        assert abs(power + 1) < 0.02
        print(f"Lemma C, n={n}: non-adjacent coefficients scale as z^{power:.3f}")


def f32(a1, a2, a3, b1, b2):
    """3F2 at 1: direct sum, tail N^-excess (c0 + c1/N + ...) removed by Richardson extrapolation."""
    j = np.arange(1 << 17)
    partial = np.cumsum(np.append(1, np.cumprod((a1 + j) * (a2 + j) * (a3 + j) / ((b1 + j) * (b2 + j) * (1 + j)))))
    sums, power = [partial[(1 << m) - 1] for m in range(11, 18)], b1 + b2 - a1 - a2 - a3
    while len(sums) > 2:
        sums, power = [(2 ** power * b - a) / (2 ** power - 1) for a, b in zip(sums, sums[1:])], power + 1
    return sums[-1]


def disk5(s, order):
    """The two functions f1, f2 of A(1 2 3 4 5) = f1 A_YM(12345) + f2 A_YM(13245), legs relabelled by order."""
    t = lambda i, j: complex(s[order[i - 1], order[j - 1]])

    def integral(a, b, c, e, d):  # z2^(a-1) z3^(b-1) (z3-z2)^(c-1) (1-z2)^e (1-z3)^(d-1), 0<z2<z3<1
        w = a + b + c - 1
        return complex(mp.beta(a, c) * mp.beta(w, d)) * f32(a, -e, w, a + c, w + d)

    f1 = t(1, 2) * t(3, 4) * integral(t(1, 2), t(1, 3) + 1, t(2, 3) + 1, t(2, 4), t(3, 4))
    f2 = t(1, 3) * t(2, 4) * integral(t(1, 2) + 1, t(1, 3), t(2, 3) + 1, t(2, 4) - 1, t(3, 4) + 1)
    return f1, f2


def string5(s):
    """F with rows and columns 12345, 12435."""
    basis, rows = [(0, 1, 2, 3, 4), (0, 1, 3, 2, 4)], []
    for a, b, c, d, e in basis:
        rows.append(np.array(disk5(s, (a, b, c, d, e))) @ change(s, [(a, b, c, d, e), (a, c, b, d, e)], basis))
    return np.array(rows)


def five_points():
    g = lambda x: complex(mp.gamma(1 + complex(x)))
    for z in (0.3, 0.7 + 0.4j):
        s = mandelstams(5, z, 5)
        det = np.prod([g(s[i, j]) for i, j in ((0, 1), (1, 2), (2, 3), (3, 4), (0, 4), (1, 3), (2, 4))])
        det /= np.prod([g(-s[i, j]) for i, j in ((0, 2), (0, 3), (1, 4))])
        assert abs(np.linalg.det(string5(s)) / det - 1) < 1e-8
    print("n=5: det F equals the Gamma-function product of L1, real and complex kinematics")
    for arg in (0, 1.2, 1.5):
        lim = []
        for r in (20, 40):
            z = r * np.exp(1j * arg)
            s = mandelstams(5, z, 5)
            lim.append(z ** s[0, 1] * string5(s))
        drift, cond = abs(lim[1] - lim[0]).max(), abs(np.linalg.det(lim[1]))
        assert drift < 0.1 and cond > 0.05
        print(f"n=5: z^s12 F at arg z={arg}: change from |z|=20 to 40 is {drift:.3f}, |det| = {cond:.3f}")


def common_invariants():
    """Tensors on eps1 x eps3 x eps4 fixed by SO(D-2) of (k1,k3) and of (k1,k4): legs 1, 3, 4 of any n."""
    for D in range(4, 11):
        m, one = D - 2, np.eye(D - 2)
        turn = lambda: np.linalg.qr(rng.normal(size=(m, m)))[0]
        frames = {(1, 1): one, (1, 3): turn(), (2, 1): one, (2, 4): turn()}
        # invariant bilinear forms of SO(m): from the generators, parity-odd ones included
        gens = []
        for i in range(m):
            for j in range(i):
                x = np.zeros((m, m)); x[i, j], x[j, i] = 1, -1
                gens.append(np.kron(x, one) + np.kron(one, x))
        gram = sum(g.T @ g for g in gens)
        val, vec = np.linalg.eigh(gram)
        forms = [vec[:, k].reshape(m, m) for k in range(m * m) if val[k] < 1e-9]
        A = np.array([np.einsum("ab,c->abc", f @ frames[1, 3], e).ravel() for f in forms for e in one])
        B = np.array([np.einsum("ac,b->abc", f @ frames[2, 4], e).ravel() for f in forms for e in one])
        both = len(A) + len(B) - np.linalg.matrix_rank(np.vstack([A, B]), tol=1e-9)
        assert (both == 0) == (D > 4)
        print(f"D={D}: {len(forms)} invariant pairing(s), common invariants of the pairs (1,3) and (1,4): {both}")


def four_dimensions():
    # SL(3) on the spinors of legs 1, 3, 4 contains the little-group scaling of leg 1
    lam, til = rng.normal(size=(2, 2, 3))
    tangent = lambda x: np.concatenate([(lam @ x).ravel(), (-til @ x.T).ravel()])
    span = []
    for i in range(3):
        for j in range(3):
            x = np.zeros((3, 3)); x[i, j] = 1
            span.append(tangent(x - (np.eye(3) / 3 if i == j else 0)))
    scale = tangent(np.diag([1.0, 0, 0]))
    r = np.linalg.matrix_rank(span, tol=1e-9)
    assert r == np.linalg.matrix_rank(span + [scale], tol=1e-9) == 8
    print("D=4, n>=5: orbit dimension 8, and it contains the helicity scaling of leg 1 alone")
    # equal-helicity four-gluon term at a five-point pole [12]=0 of (-++++)
    ang = lambda a, b: a[0] * b[1] - a[1] * b[0]
    l1, l2, x = rng.normal(size=2), rng.normal(size=2), 0.7
    lp, shifts, mix, out = l1 + x * l2, rng.normal(size=(3, 2)), rng.normal(size=(2, 2)), []
    for eps in (1e-5, 1e-6):
        l3, l4, l5 = [f * lp + eps * v for f, v in zip((0.6, 1.3, -0.8), shifts)]
        L = np.array([l3, l4, l5, lp]).T
        # a basis of the kernel that stays finite as all four spinors become parallel
        k1 = np.array([ang(l4, l5), ang(l5, l3), ang(l3, l4), 0]) / eps
        k2 = np.array([0, ang(l5, lp), ang(lp, l4), ang(l4, l5)]) / eps
        T = np.array([k1, k2]).T @ mix
        assert abs(L @ T).max() < 1e-9
        t3, t4, t5, t1 = T
        assert abs(ang(t1, t5)) > 1e-2
        delta4 = ang(t3, t4) ** 2 / ang(l5, lp) ** 2 * ang(l4, lp) * ang(t4, t1)
        cubic = ang(l1, lp) ** 3 / (ang(l1, l2) * ang(l2, lp))
        out.append(abs(delta4 * cubic * ang(t1, t5)))
    assert abs(np.log10(out[1] / out[0]) - 1) < 0.02
    print(f"D=4: residue at [12]=0 of the (-++++) amplitude, times [15], grows as eps^-{np.log10(out[1] / out[0]):.3f}"
          " where the lambdas align: no five-gluon amplitude has it")


def contact_weights():
    """Boost weight of gauge-invariant, fully symmetric Y; the ambiguity is Delta = s_13 Y (D = 8)."""
    D = 8
    r = np.random.default_rng(3)
    c = lambda: r.normal(size=D) + 1j * r.normal(size=D)
    unit = np.linalg.qr(r.normal(size=(D, D)))[0]
    P, q, qb = 2.0 * unit[0], unit[1] + 1j * unit[2], unit[1] - 1j * unit[2]
    v0 = 0.5 * q + 0.3 * qb
    v0 = v0 + 1j * np.sqrt(v0 @ v0 + P @ P / 4) * unit[3]
    w = c(); w -= (w @ P) / (P @ P) * P; w *= 1j * np.sqrt(P @ P / 4) / np.sqrt(w @ w)
    k = [P / 2 + v0, P / 2 - v0, -P / 2 + w, -P / 2 - w]
    e = []
    for p in k:
        y = c(); ref = c(); e.append(y - (y @ p) / (ref @ p) * ref)
    boost = lambda z: np.eye(D) + (z - 1) * np.outer(q, qb) / 2 + (1 / z - 1) * np.outer(qb, q) / 2

    def values(z):
        B = boost(z)
        kk, ee = [B @ k[0], B @ k[1], k[2], k[3]], [B @ e[0], B @ e[1], e[2], e[3]]
        F = [np.outer(a, b) - np.outer(b, a) for a, b in zip(kk, ee)]
        tr = lambda *i: np.trace(np.linalg.multi_dot([F[j] for j in i]))
        single = tr(0, 1, 2, 3) + tr(0, 1, 3, 2) + tr(0, 2, 1, 3)
        double = tr(0, 1) * tr(2, 3) + tr(0, 2) * tr(1, 3) + tr(0, 3) * tr(1, 2)
        s, t, u = 2 * kk[0] @ kk[1], 2 * kk[1] @ kk[2], 2 * kk[0] @ kk[2]
        t8 = single - double / 4
        return dict(YM=t8 / (s * t), t8F4=u * t8, single=u * single, double=u * double)

    lo, hi = values(1e3), values(1e4)
    w = {n: np.log10(abs(hi[n] / lo[n])) for n in lo}
    assert abs(w["YM"] - 1) < 0.02 and abs(w["t8F4"] - 3) < 0.02 and min(w["single"], w["double"]) > 2.98
    print("n=4 weights in z: Yang-Mills %.2f; s_13 times t8F4 %.2f, single traces %.2f, double traces %.2f" % tuple(w.values()))


def softness():
    f = lambda s, t: mp.gamma(1 + s) * mp.gamma(1 + t) / mp.gamma(1 + s + t)
    power = lambda g, z: float(mp.log(abs(g(10 * z) / g(z)), 10))
    for s12 in (0.05, 3.0):
        g = lambda z: z * f(s12, z) * (1 + s12 * z * (-s12 - z))
        p = power(g, mp.mpf(10) ** 6)
        assert abs(p - (3 - s12)) < 1e-3
        print(f"A_string (1+c stu) at s12={s12}: power {p:.3f}; wrong-sign bound with beta=1.99 allows {1.99 + s12:.3f}")
    bad = lambda z: abs(mp.sin(mp.pi * .3) * mp.sin(mp.pi * z) * mp.sin(mp.pi * (.3 + z)))
    assert bad(mp.mpf(50)) < 1 and bad(mp.mpc(1, 5)) > 1e10
    print("factor 1 + c sin sin sin: bounded on the real axis, exponential off it, so only complex growth removes it")


def counting_rule():
    """u = x1/x3 at four points must factorise as phi(b)/phi(a) (Theorem 39, step 5)."""
    f = lambda a: (lambda s, t: mp.gamma(1 + a * s) * mp.gamma(1 + a * t) / mp.gamma(1 + a * (s + t)))

    def coon(s, t, q=mp.mpf("0.6")):
        x, y = 1 + (1 - q) * s, 1 + (1 - q) * t  # poles at x = q^n
        return mp.nprod(lambda n: (x * y - q ** n) * (1 - q ** n) / ((x - q ** n) * (y - q ** n)), [1, 80])

    het = lambda s, t: mp.gammaprod([1 + s, 1 + t, 1 - s - t], [1 - s, 1 - t, 1 + s + t])
    cases = dict(string=f(1), mixture=lambda s, t: (f(1)(s, t) + f(.5)(s, t)) / 2, coon=coon, heterotic=het)
    for name, g in cases.items():
        u = lambda a, b: g(a, -a - b) * b / (g(b, -a - b) * a)
        a, b, c, d = map(mp.mpf, (".31", ".17", ".43", ".22"))
        gap = abs(u(a, b) * u(c, d) / (u(a, d) * u(c, b)) - 1)
        assert (gap < 1e-12) == (name in ("string", "heterotic"))
        print(f"counting rule at n=4, {name}: failure {float(gap):.1e}")
    res = [abs(het(mp.mpf(".3"), mp.mpf(".7") + h)) for h in (1e-4, 1e-5)]
    assert abs(res[1] / res[0] - 10) < .1
    assert abs(het(mp.mpf(".3"), mp.mpf("19.7") + mp.mpf(10) ** -9)) > 1e3
    print("heterotic single trace A(1234): poles at s13 = -1, ..., -20, ..., non-planar and on the positive z axis")


for test in (lemma_c, five_points, common_invariants, four_dimensions, contact_weights, softness, counting_rule):
    test()
print("all checks passed")
