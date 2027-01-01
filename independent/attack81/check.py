"""Independent checks for d = 4 (n = 2, k = 6) in Theorem II. Usage: python -B -X utf8 check.py"""
import itertools
from collections import defaultdict
from fractions import Fraction as Fr

import numpy as np
import scipy.sparse as sp
from numpy.polynomial import polynomial as P
from scipy.sparse.csgraph import connected_components

rng = np.random.default_rng(81)
I8, EPS = np.eye(8), np.zeros((8, 8))
EPS[0, 1], EPS[1, 0] = 1, -1
ONE2, TS = np.diag([1., 1, 0, 0, 0, 0, 0, 0]), np.diag([1., -1, 0, 0, 0, 0, 0, 0])
TX = np.outer(I8[0], I8[1]) + np.outer(I8[1], I8[0])


def merged(m, n, T, U):
    """Labels in [R_m(T), R_n(U)], order v w without v.w, from the Yang-Mills vertex; m + n != 0."""
    M, out = m + n, np.zeros((8, 8))

    def lab(e, v, f, w):
        x = n * (e @ (w - v)) * f - m * (f @ (v - w)) * e + (e @ f) * m * n / M * (v - w)
        return np.outer(x, (m * v + n * w) / M)
    for i, j in itertools.product(range(8), repeat=2):
        out += lab(I8[i], T[i], I8[j], U[j]) - lab(I8[i], T[i], I8[j], 0 * U[j]) - lab(I8[i], 0 * T[i], I8[j], U[j])
    return out


def step3():
    """n^3 coefficients at fixed M of [R_m(eps), R_n(T')] and [R_m(1), R_n(T')] on (s_M, D_M), with R_M = M^2 s_M and the contact term."""
    out = {}
    for name, T, target in (('eps', EPS, TX), ('1', ONE2, TS)):
        for M in (1, 3, -4):
            ns = [x for x in range(-6, 7) if x not in (0, M)]
            sym = lambda k: (k + k.T) / 2
            s = [M * M * np.sum(sym(merged(M - x, x, T, TS)) * target) / 2 for x in ns]
            TU = T @ TS.T
            D = [(M - x) * x * (M - 2 * x) / 2 * np.sum(sym(TU) * target) / 2 for x in ns]
            out[name, M] = P.polyfit(ns, s, 3)[3].round(8) + 0., P.polyfit(ns, D, 3)[3].round(8) + 0.
    return out


def R1(m, T, r):
    """R_m(T) on one fermion psi_r."""
    return -m * (T - T.T) - np.trace(T) * (r + m / 2) * I8


def bracket_n2():
    """All 256 pairs of 8 x 2 labels, contact term included, M = 0 through the so(8) currents: largest error."""
    worst, J = [0, 0], lambda a, b: np.outer(b, a) - np.outer(a, b)
    for m, n, r in ((1, 2, .5), (3, -1, 1.5), (-2, 5, -.5), (4, 3, 2.5), (2, -2, .5), (-3, 3, 1.5)):
        for i, a, j, b in itertools.product(range(8), range(2), range(8), range(2)):
            e, v, f, w = I8[i], I8[a], I8[j], I8[b]
            A, B, M = np.outer(e, v), np.outer(f, w), m + n
            lhs = R1(m, A, r + n) @ R1(n, B, r) - R1(n, B, r + m) @ R1(m, A, r)
            if M:
                rhs = R1(M, merged(m, n, A, B), r) + (v @ w) * m * n / M * (
                    R1(M, (np.outer(e, f) - np.outer(f, e)) / 2, r) + (m - n) / M * (e @ f) * R1(M, I8 / 8, r))
            else:
                rhs = m * n * ((e @ w) * J(f, v) - (f @ v) * J(e, w) + (e @ f) * J(v, w) + (v @ w) * J(e, f)) \
                    + m * m * (f @ w) * J(e, v) - n * n * (e @ v) * J(f, w) - (m - n) * (e @ v) * (f @ w) * r * I8
            worst[M == 0] = max(worst[M == 0], np.abs(lhs - rhs).max())
    return worst


class Fock:
    """nf fermions and nb bosons (integer A_m); index pairing bar; a state is (sorted fermions, sorted bosons)."""

    def __init__(self, nf, bar, nb=0, a0=()):
        self.nf, self.bar, self.nb, self.a0 = nf, bar, nb, a0

    def psi(self, r, c, vec):
        out = defaultdict(complex)
        key = (-abs(r), c if r < 0 else self.bar(c))
        for (f, b), x in vec.items():
            k = sum(g < key for g in f)
            if r < 0 and key not in f:
                out[tuple(sorted(f + (key,))), b] += (-1) ** k * x
            elif r > 0 and key in f:
                out[tuple(g for g in f if g != key), b] += (-1) ** k * x
        return out

    def A(self, m, i, vec):
        out = defaultdict(complex)
        for (f, b), x in vec.items():
            if m == 0:
                out[f, b] += x * self.a0[i]
            elif m < 0:
                out[f, tuple(sorted(b + ((m, i),)))] += x
            elif (-m, i) in b:
                rest = list(b)
                rest.remove((-m, i))
                out[f, tuple(rest)] += x * m * b.count((-m, i))
        return out

    def add(self, out, vec, c=1):
        for k, x in vec.items():
            out[k] += c * x

    def cur(self, c, d, m, vec, weight=lambda r: 1, cut=Fr(9, 2)):
        """Sum over r of weight(r) psi^c_{m-r} psi^d_r."""
        out = defaultdict(complex)
        r = -cut
        while r <= cut:
            first, second = ((m - r, c), (r, d))
            sign = 1
            if first[0] > 0 > second[0]:                      # normal order; only used where the two anticommute
                first, second, sign = second, first, -1
            self.add(out, self.psi(*first, self.psi(*second, vec)), sign * float(weight(r)))
            r += 1
        return out

    def L(self, m, vec):
        out = defaultdict(complex)
        for c in range(self.nf):
            self.add(out, self.cur(self.bar(c), c, m, vec, lambda r: r / 2))
        for i in range(self.nb):
            for j in range(-5, 6):
                x, y = sorted((m - j, j))
                self.add(out, self.A(x, i, self.A(y, i, vec)), .5)
        return out

    def states(self, N):
        """All states of level N."""
        modes = [(-Fr(2 * j + 1, 2), c) for j in range(5) for c in range(self.nf)]
        bos = [(-j, i) for j in range(1, 4) for i in range(self.nb)]
        fer = lambda E, start: [()] * (E == 0) + [(modes[i],) + t for i in range(start, len(modes)) if -modes[i][0] <= E for t in fer(E + modes[i][0], i + 1)]
        bo = lambda E, start: [()] * (E == 0) + [(bos[i],) + t for i in range(start, len(bos)) if -bos[i][0] <= E for t in bo(E + bos[i][0], i)]
        return [(tuple(sorted(f)), tuple(sorted(b))) for h in range(int(2 * N) + 1) for f in fer(Fr(h, 2), 0) for b in bo(N - Fr(h, 2), 0)]


def norm(v):
    return max([abs(x) for x in v.values()] + [0])


def closure(q, keep_zero_mode, N):
    """Ratio c in [Lambda_1, Lambda_2] = c alpha'M^2 S_12 and largest error, on NS states of level N with internal momentum q."""
    F = Fock(8, lambda c: c, 8, np.r_[0, 0, np.sqrt(2) * np.array(q)])

    def Lam(u, v):
        out = defaultdict(complex)
        for m in range(1, int(N) + 1):
            F.add(out, F.A(-m, u, F.L(m, v)), 1 / m)
            F.add(out, F.L(-m, F.A(m, u, v)), -1 / m)
        for m in range(-int(N), int(N) + 1):
            for I in range(8):
                if I != u and (m or (keep_zero_mode and F.a0[I])):
                    x = F.cur(I, u, m, v)
                    F.add(out, F.A(-m, I, x), -1)
        return out

    def spin(v):
        out = F.cur(0, 1, 0, v)
        for m in range(1, int(N) + 1):
            F.add(out, F.A(-m, 0, F.A(m, 1, v)), 1 / m)
            F.add(out, F.A(-m, 1, F.A(m, 0, v)), -1 / m)
        return out
    M2, num, den, pairs = float(N) - .5 + np.dot(q, q), 0, 0, []
    sts = F.states(N)
    for s in [sts[i] for i in rng.choice(len(sts), min(10, len(sts)), replace=False)]:
        v = {s: 1}
        c = Lam(0, Lam(1, v))
        F.add(c, Lam(1, Lam(0, v)), -1)
        t = spin(v)
        pairs.append((c, t))
        num += sum(np.conj(t[k]) * c[k] for k in t)
        den += sum(abs(x) ** 2 for x in t.values())
    c0, worst = num / den, 0
    for c, t in pairs:
        F.add(c, t, -c0)
        worst = max(worst, norm(c))
    return (c0 / M2).real if M2 else None, worst


def twisted():
    """On all six fields X_l^{a,-} (one fermion): weight 2 under R_m(p x pbar)/2, and the difference from the conjugate operator over m J_m."""
    p, q = I8[0] + 1j * I8[1], I8[0] - 1j * I8[1]
    worst = 0
    for m, l, r in itertools.product((-3, -1, 1, 2, 4), (-2, 0, 1, 3), (.5, -1.5)):
        for a in range(2, 8):
            X = lambda r: -(np.outer(I8[a], q) - np.outer(q, I8[a])).astype(complex)
            tw = lambda T, r: R1(m, T, r) / 2
            com = lambda T: tw(T, r + l) @ X(r) - X(r + m) @ tw(T, r)
            worst = max(worst, np.abs(com(np.outer(p, q)) - (m - l) * X(r)).max(), np.abs(com(np.outer(q, p)) + (m + l) * X(r)).max())
    return worst


def brute(k, tops, cap=1300):
    """so(2+k) fermions, NS odd sector: solutions of [L(p), R_m(I x pbar)] = [L(pbar), R_m(I x p)], m != 0, on the lowest levels;
    returns levels' dimensions, number of solutions, and how many remain when restricted to levels 0, 0..1, ...,
    and the size of the largest charge sector; sectors above cap are left out and counted"""
    bar = lambda c: c ^ 1                                      # c = 0: p/sqrt2, c = 1: conjugate, ...
    F = Fock(2 + k, bar)
    lev = [[s for s in F.states(Fr(2 * j + 1, 2))] for j in range(tops)]
    dims, idx = [len(x) for x in lev], [{s: i for i, s in enumerate(x)} for x in lev]

    def R(c, d, m, a):
        out = np.zeros((dims[a - m], dims[a]))
        for i, s in enumerate(lev[a]):
            v = F.cur(c, d, m, {s: 1}, lambda r: -m)
            if c == bar(d):
                F.add(v, F.L(m, {s: 1}))
            for t, x in v.items():
                out[idx[a - m][t], i] = x.real
        return out
    off, size = [], 0
    for _ in range(2):
        for d in dims:
            off.append(size)
            size += d * d
    G = sp.csr_matrix((size, size))
    for a, b in itertools.permutations(range(tops), 2):
        for c in range(2 + k):
            row = sp.csr_matrix((dims[b] * dims[a], size))
            for h, (d, sg) in enumerate(((1, 1), (0, -1))):
                X = sp.csr_matrix(R(c, d, a - b, a))
                for lv, part in ((b, sp.kron(sp.identity(dims[b]), X.T)), (a, -sp.kron(X, sp.identity(dims[a])))):
                    o = off[h * tops + lv]
                    left, right = (sp.csr_matrix((row.shape[0], w)) for w in (o, size - o - dims[lv] ** 2))
                    row = row + sg * sp.hstack([left, part, right], format='csr')
            G = G + row.T @ row
    G.eliminate_zeros()
    count, seen, left_out = 0, [0] * tops, 0
    comp, lab = connected_components(G)
    order = np.split(np.argsort(lab, kind='stable'), np.cumsum(np.bincount(lab))[:-1])
    ends = lambda j, ix: [any(off[h * tops] <= i < off[h * tops + j] + dims[j] ** 2 for h in range(2)) for i in ix]
    for ix in order:                                           # one charge sector at a time
        if len(ix) > cap:
            left_out += 1
            continue
        w, V = np.linalg.eigh(G[ix][:, ix].toarray())
        null = V[:, w < 1e-9]
        count += null.shape[1]
        for j in range(tops):
            low = null[ends(j, ix)]
            seen[j] += int(np.linalg.matrix_rank(low, tol=1e-7)) if low.size else 0
    return dims, count, seen, max(map(len, order)), left_out


def spinor_solutions():
    """The zero-mode solutions L_u = eta_u.F_0, F a spinor field: number, error in the m = 0 relation, eta_1.eta_2 and |eta_1|/|eta_2|."""
    e, s1, s3, i = np.array([[0, 1], [-1, 0]]), np.array([[0, 1], [1, 0]]), np.diag([1, -1]), np.eye(2)
    k = lambda a, b, c: np.kron(np.kron(a, b), c)
    g = [k(i, i, i), k(e, e, e), k(i, s1, e), k(i, s3, e), k(s1, e, i), k(s3, e, i), k(e, i, s1), k(e, i, s3)]
    act = lambda I, w, m, r: m * -(g[I] @ g[w].T - g[w] @ g[I].T) / 4 - (I == w) * (r + m / 2) * np.eye(8)
    rows = np.vstack([np.hstack([act(I, 1, m, 0), -act(I, 0, m, 0)]) for I in range(8) for m in (1, -2)])
    _, s, V = np.linalg.svd(rows)
    null = V[(s > 1e-9).sum():].T
    zero = [np.hstack([act(I, 1, 1, 0), -act(I, 0, 1, 0)]) for I in range(2, 8)]
    a, b = null[:8], null[8:]
    return null.shape[1], max(np.abs(z @ null).max() for z in zero), np.abs(np.diag(a.T @ b)).max(), (np.linalg.norm(a, axis=0) / np.linalg.norm(b, axis=0)).round(6)


if __name__ == '__main__':
    print('step 3, n^3 coefficient on (s, D):')
    for key, val in step3().items():
        print('  [R_m(%s), R_n(sym)], M = %d:' % key, *map(float, val))
    print('steps 2-6, all 8 x 2 labels on the string: errors %.0e (M != 0), %.0e (M = 0)' % tuple(bracket_n2()))
    print('step 8, weights 2 and 0 of X under the two twisted Virasoro operators: error %.0e' % twisted())
    print('step 8, spinor zero-mode solutions: number, m = 0 error, eta1.eta2, |eta1|/|eta2|:', *spinor_solutions())
    for tops in (3, 4, 5):
        print('step 8, brute force so(4), odd sector, dims, solutions, solutions seen on levels 0, 0..1, ..., largest sector, sectors left out:', *brute(2, tops))
    q = [.3, -.2, .5, 0, .1, .4]
    for N in (Fr(1, 2), Fr(1), Fr(3, 2), Fr(2)):
        for qq, z, name in ((np.zeros(6), 1, 'q = 0'), (q, 1, 'q'), (q, 0, 'q, no X_0 term')):
            print('  Lorentz closure at level %s, %s: ratio, error' % (N, name), *closure(qq, z, N))
