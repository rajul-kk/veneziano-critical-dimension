"""Independent checks of Theorem ZZ (tendim/EQUATION.md). Usage: python -B -X utf8 check.py (under a minute, one core)"""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
from itertools import combinations, combinations_with_replacement, permutations, product
from math import pi
import numpy as np

rng = np.random.default_rng(5)
PR = 1000003


# 1. Local vertices with 16 supercharges in four dimensions, from superamplitudes delta^8(Q) P(m).
# m^A_alpha = sum_i c_alpha,i eta_i^A, alpha = 1..n-4, are the invariants of Qbar. A component with sum |2h| > 8 needs
# more than 8 spinors, that is more than 4 derivatives, so a local vertex with 4 derivatives must not contain it.
def row_reduce(M):
    M = M.copy() % PR
    r = 0
    for c in range(M.shape[1]):
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0:
            continue
        M[[r, r + nz[0]]] = M[[r + nz[0], r]]
        M[r] = M[r] * pow(int(M[r, c]), -1, PR) % PR
        M[r + 1:] = (M[r + 1:] - np.outer(M[r + 1:, c], M[r]) % PR) % PR
        r += 1
        if r == M.shape[0]:
            break
    return M[:r]


def null(M):
    """Basis of the kernel modulo PR."""
    R = row_reduce(M)
    piv = [int(np.nonzero(r)[0][0]) for r in R]
    for i in range(len(R) - 1, -1, -1):
        for j in range(i):
            R[j] = (R[j] - R[j, piv[i]] * R[i]) % PR
    out = []
    for f in [c for c in range(M.shape[1]) if c not in piv]:
        v = np.zeros(M.shape[1], dtype=np.int64)
        v[f] = 1
        for i, p in enumerate(piv):
            v[p] = -R[i, f] % PR
        out.append(v)
    return np.array(out)


def det(M):
    if len(M) == 0:
        return 1
    return sum((-1) ** j * int(M[0][j]) * det([r[:j] + r[j + 1:] for r in M[1:]]) for j in range(len(M))) % PR


def local_dim(tops, deg):
    """Upper bound on the number of P of degree deg - 8 whose forbidden components vanish; tops = 2h of the eta^0 state."""
    n = len(tops)
    lam = rng.integers(1, PR, (2, n))
    lamt = null(lam)[:2] if n == 4 else rng.integers(1, PR, (2, n - 2)) @ null(lam) % PR
    sol = null(lamt)                                        # contains lam, take a complement
    basis = [r for r in lam]
    for s in sol:
        if len(row_reduce(np.array(basis + [s]))) > len(basis):
            basis.append(s)
    c = np.array(basis[2:]).reshape(n - 4, n)
    S = [(A, al) for A in range(4) for al in range(n - 4)]
    monos = list(combinations(range(len(S)), deg - 8))
    rows = []
    for i, j in list(combinations(range(n), 2))[:4 if n > 6 else None]:
        D = pow(int(lam[0, i] * lam[1, j] - lam[0, j] * lam[1, i]) % PR, -1, PR)
        cc = c.copy()                                       # remove legs i, j by adding multiples of lambda
        for r in cc:
            x = (int(r[i]) * int(lam[1, j]) - int(r[j]) * int(lam[1, i])) * D % PR
            y = (int(lam[0, i]) * int(r[j]) - int(lam[0, j]) * int(r[i])) * D % PR
            r[:] = (r - x * lam[0] - y * lam[1]) % PR
        rest = [l for l in range(n) if l not in (i, j)]
        subsets = [s for d in range(n - 3) for s in combinations(rest, d)]
        minors = {(s, t): det([[int(cc[al, l]) for l in s] for al in t]) for s in subsets for t in subsets_al(n - 4) if len(s) == len(t)}
        for T in product(subsets, repeat=4):
            if sum(map(len, T)) != deg - 8:
                continue
            d = [4 if l in (i, j) else sum(l in t for t in T) for l in range(n)]
            if sum(abs(t - x) for t, x in zip(tops, d)) <= 8:
                continue
            row = []
            for m in monos:
                al = [tuple(S[q][1] for q in m if S[q][0] == A) for A in range(4)]
                v = 1
                for A in range(4):
                    v = v * minors.get((T[A], al[A]), 0) % PR
                row.append(v)
            rows.append(row)
    rows = np.array(rows, dtype=np.int64).reshape(-1, len(monos))
    return len(monos) - (len(row_reduce(rows)) if len(rows) else 0)


def subsets_al(m):
    return [s for d in range(m + 1) for s in combinations(range(m), d)]


v, Hp, Hm = 2, 4, 0                                         # vector multiplet, the two halves of the gravity multiplet
assert [local_dim((v,) * n, 2 * n) for n in (4, 5, 6)] == [1, 6, 20]
print('vertices of 4, 5, 6 vector multiplets with 4 derivatives: SO(6) representations 1, 6, 20 (traceless), so no singlet for n = 6')
for legs in ((v, v, v, Hp), (v, v, v, Hm), (v, v, Hp, Hp), (v, v, Hp, Hm), (v, v, Hm, Hm), (v, Hp, Hp, Hp), (v, Hp, Hp, Hm),
             (v, Hp, Hm, Hm), (v, Hm, Hm, Hm), (v, v, v, v, Hp), (v, v, v, v, Hm)):
    assert all(local_dim(legs, d) == 0 for d in range(8, 4 * len(legs) - 7, 2))
print('no local 4-derivative vertices: vvvg, vvgg, vggg, vvvvg')


# 2. Integrability with all terms SO(N) allows: traces of F, and a second tensor (the derivative in the dilaton).
def sym(T, axes):
    out = np.zeros_like(T)
    rest = [i for i in range(T.ndim) if i not in axes]
    ps = list(permutations(axes))
    for p in ps:
        order = list(range(T.ndim))
        for a, b in zip(axes, p):
            order[a] = b
        out += np.transpose(T, order)
    return out / len(ps)


def symgen(N, r):
    vals = {i: rng.normal() for i in combinations_with_replacement(range(N), r)}
    return np.array([vals[tuple(sorted(i))] for i in product(range(N), repeat=r)]).reshape((N,) * r)


def terms(H, I):
    """The six terms of D_e.D_f F, for H with 4 symmetric indices and spectators behind. Order of indices: e f a b c d ..."""
    s = ''.join(chr(ord('p') + i) for i in range(H.ndim - 4))
    t1, t2 = np.einsum('abcc%s->ab%s' % (s, s), H), np.einsum('aabb%s->%s' % (s, s), H)
    al = np.einsum('ef,abcd%s->efabcd%s' % (s, s), I, H)
    be = sym(sym(np.einsum('ea,bcdf%s->efabcd%s' % (s, s), I, H), (2, 3, 4, 5)), (0, 1))
    ga = sym(np.einsum('ab,cdef%s->efabcd%s' % (s, s), I, H), (2, 3, 4, 5))
    k1 = sym(np.einsum('ab,cd,ef%s->efabcd%s' % (s, s), I, I, t1), (0, 1, 2, 3, 4, 5))
    k2 = sym(np.multiply.outer(np.einsum('ab,cd,ef->efabcd', I, I, I), t2), (0, 1, 2, 3, 4, 5))
    return [al, be, ga, k1, k2, sym(al, (0, 1, 2, 3, 4, 5))]


def J(H, I, slots):
    """(J_ef H) on the given slots, with e, f as new first indices."""
    out = 0
    for n in slots:
        M = np.moveaxis(H, n, 0)
        out = out + np.moveaxis(np.einsum('fg,e...->efg...', I, M) - np.einsum('eg,f...->efg...', I, M), 2, n + 2)
    return out


for N, k in ((2, 1), (2, 2), (3, 1), (3, 2), (3, 6)):
    I = np.eye(N)
    F, G = symgen(N, 4), symgen(N, 5)
    # D_e.D_f F symmetric in f, a: R + (k/8) J F
    sw = lambda T: T - np.swapaxes(T, 1, 2)
    A1 = [sw(t).ravel() for t in terms(F, I)[:5]]
    b1 = -sw(k / 8 * J(F, I, range(4))).ravel()
    # D_g^b (D_e.D_f F) - D_e^b (D_g.D_f F) = (k - 2)/4 J_eg G; indices e f a b c d g
    sg = lambda T: T - np.swapaxes(T, 0, 6)
    A2 = [sg(t).ravel() for t in terms(G, I)[:5]]
    b2 = -(sg(k / 8 * J(G, I, range(4))) - (k - 2) / 4 * np.moveaxis(J(G, I, range(5)), 1, 6)).ravel()
    A, b = np.array([np.concatenate(x) for x in zip(A1, A2)]).T, np.concatenate([b1, b2])
    x, _, rank, _ = np.linalg.lstsq(A, b, rcond=1e-9)
    assert rank == 5 and np.allclose(A @ x, b) and np.allclose(x, [(2 - k) / 4, 4 - k, 3, 0, 0])
    cols = []                                               # the second tensor L (symmetric, five indices): must vanish
    for i in combinations_with_replacement(range(N), 5):
        L = np.zeros((N,) * 5)
        for p in set(permutations(i)):
            L[p] = 1
        cols.append(sg(terms(L, I)[5]).ravel())
    assert np.linalg.matrix_rank(np.array(cols), tol=1e-9) == len(cols)
print('integrability alone: (2-k)/4, 4-k, 3, no traces of F, and no independent dilaton derivative')


# 3. The heterotic loop integral on T^k at a generic metric and B-field, without Wilson lines (no equation used)
y4 = lambda t2: 1 / (4 * pi * t2)


def forms(q):
    n = np.arange(1, 40)[:, None]
    qn = q[None, :] ** n
    lam = qn / (1 - qn)
    E2, E4, E6 = (1 + c * (n ** p * lam).sum(0) for c, p in ((-24, 1), (240, 3), (-504, 5)))
    return E2, E4, E6, q * np.prod(1 - qn, axis=0) ** 24


def series(top=8):
    """q-coefficients, from q^-1 on, of the E8 x E8 factors over Delta, as polynomials in y = 1/(4 pi tau_2)."""
    sig = lambda n, p: sum(d ** p for d in range(1, n + 1) if n % d == 0)
    e4 = np.array([1] + [240 * sig(n, 3) for n in range(1, top)], float)
    de4 = e4 * np.arange(top) / 4
    inv = np.zeros(top)
    inv[0] = 1
    for n in range(1, top):
        for _ in range(24):
            for i in range(n, top):
                inv[i] += inv[i - n]
    mul = lambda u, w: np.convolve(u, w)[:top]
    return {4: [mul(mul(e4, e4), inv)], 2: [mul(mul(de4, e4), inv), -mul(mul(e4, e4), inv)],
            0: [mul(mul(de4, de4), inv), -2 * mul(mul(de4, e4), inv), mul(mul(e4, e4), inv)]}


def tau_grids(L):
    """Points below tau_2 = 1, and values of tau_2 above, where the integral over tau_1 is done exactly."""
    x, w = np.polynomial.legendre.leggauss(16)
    t, W, u, U = [], [], [], []
    for a, wa in zip(x / 2, w / 2):
        lo = np.sqrt(1 - a * a)
        h = (1 - lo) / 2
        t += list(a + 1j * (lo + h * (x + 1)))
        W += list(wa * w * h)
    edges = [1, 1.5, 2.5, 5, 10, L]
    for lo, hi in zip(edges, edges[1:]):
        u += list((hi - lo) / 2 * (x + 1) + lo)
        U += list(w * (hi - lo) / 2)
    return np.array(t), np.array(W), np.array(u), np.array(U)


def loop_integral(k, seed, h=0.04, L=16.):
    r = np.random.default_rng(seed)
    E = np.eye(k) * 1.25 + r.uniform(-.2, .2, (k, k))       # vielbein
    B = r.uniform(-.4, .4, (k, k))
    B = B - B.T
    Ei = np.linalg.inv(E)
    G = E.T @ E
    R = np.arange(-5, 6) if k < 3 else np.arange(-4, 5)
    m = np.array(list(product(R, repeat=k)))
    vec = []
    for n in product(R, repeat=k):
        n = np.array(n)
        p, P = (m + (G - B) @ n) @ Ei / 2 ** .5, (m - (G + B) @ n) @ Ei / 2 ** .5
        keep = (p ** 2).sum(1) + (P ** 2).sum(1) < 11.5
        vec.append(np.hstack([p, P])[keep])
    vec = np.vstack(vec)
    norm = (vec[:, :k] ** 2).sum(1) - (vec[:, k:] ** 2).sum(1)
    assert np.allclose(norm, 2 * np.round(norm / 2))
    P2 = (vec[:, k:] ** 2).sum(1)[np.round(norm) == 2].min()
    assert np.exp(-2 * pi * L * P2) < 1e-7, P2
    tau, W, up, Wup = tau_grids(L)
    level = np.round(1 - norm / 2).astype(int)              # norm above 2 has no partner after the integral over tau_1
    cs = {s: [np.where(level < 0, 0, c[level]) for c in v] for s, v in series(14).items()}
    yup = y4(up)
    t2 = tau.imag
    y = y4(t2)
    E2, E4, E6, De = forms(np.exp(2j * pi * tau))
    e4 = (E2 * E4 - E6) / 12                                # sum of Q_i^2 over E8
    g = {4: E4 ** 2, 2: (e4 - y * E4) * E4, 0: (e4 - y * E4) ** 2}
    meas = {s: W * t2 ** (k / 2 - 2) * g[s] / De for s in g}
    ph = np.exp(1j * pi * np.outer(tau.real, norm))
    comps = [c for s in (4, 2, 0) for c in combinations_with_replacement(range(k), s)]
    dl = lambda a, b: float(a == b)

    def F(M):
        w = vec @ M.T
        p = w[:, :k]
        ex = ph * np.exp(-pi * np.outer(t2, (w ** 2).sum(1)))
        dec = np.exp(-2 * pi * np.outer(up, (w[:, k:] ** 2).sum(1)))
        exs = {}
        for s in (4, 2, 0):
            hi = [sum(((Wup * up ** (k / 2 - 2) * yup ** (i + j)) @ dec) * c for j, c in enumerate(cs[s])) for i in range(3)]
            exs[s] = [((meas[s] * y ** i) @ ex).real + hi[i] for i in range(3)]
        out = {}
        T = lambda pw: (4 * pi) ** -pw * L ** (k / 2 - 1 - pw) / (pw + 1 - k / 2)
        for c in comps:                                     # exp(-Laplacian/(8 pi tau_2)) on the polynomial, plus the tail from L on
            s = len(c)
            if s == 4:
                a, b, d, e = c
                q = p[:, a] * p[:, b] * p[:, d] * p[:, e]
                pr = [(a, b, d, e), (a, d, b, e), (a, e, b, d)]
                l1 = sum(dl(i, j) * p[:, u] * p[:, z] + dl(u, z) * p[:, i] * p[:, j] for i, j, u, z in pr)
                l2 = sum(dl(i, j) * dl(u, z) for i, j, u, z in pr)
                val = q @ exs[4][0] - l1 @ exs[4][1] + l2 * exs[4][2].sum() + l2 * 504 * T(2)
            elif s == 2:
                a, b = c
                val = (p[:, a] * p[:, b]) @ exs[2][0] - dl(a, b) * exs[2][1].sum() + dl(a, b) * (504 * T(2) - 60 * T(1))
            else:
                val = exs[0][0].sum() + 504 * T(2) - 120 * T(1)
            out[c] = val
        return out

    def boost(e, f, a, th):                                 # exp(th (K_ea + K_fa)), one K if e = f
        u = np.zeros((2 * k, 2 * k))
        for i in {e, f}:
            u[i, k + a] = u[k + a, i] = 1
        ew, U = np.linalg.eigh(u)
        return U @ np.diag(np.exp(th * ew)) @ U.T

    F0 = F(np.eye(2 * k))

    def second(e, f, a):                                    # (X_ea + X_fa)^2 with X = (1/2) d/dtheta
        v2 = {s: F(boost(e, f, a, s * h)) for s in (-2, -1, 1, 2)}
        return {c: (-v2[-2][c] + 16 * v2[-1][c] - 30 * F0[c] + 16 * v2[1][c] - v2[2][c]) / (48 * h * h) for c in comps}

    S = {}
    for e in range(k):
        S[e, e] = {c: 0 for c in comps}
        for a in range(k):
            z = second(e, e, a)
            S[e, e] = {c: S[e, e][c] + z[c] for c in comps}
    if k > 1:
        S[0, 1] = {c: 0 for c in comps}
        for a in range(k):
            z = second(0, 1, a)
            S[0, 1] = {c: S[0, 1][c] + z[c] for c in comps}
        S[0, 1] = {c: (S[0, 1][c] - S[0, 0][c] - S[1, 1][c]) / 2 for c in comps}

    def get(idx):                                           # 100 and 101 are one direction in each E8
        g_ = [i for i in idx if i >= 100]
        if any(g_.count(i) % 2 for i in (100, 101)):
            return 0.
        assert not g_.count(100) == 4
        return F0[tuple(sorted(i for i in idx if i < 100))]

    A, b = [], []
    for (e, f), s in S.items():
        for c in comps:
            r4 = c + {4: (), 2: (100, 100), 0: (100, 100, 101, 101)}[len(c)]
            be = ga = 0
            for q in permutations(r4):
                be += (dl(e, q[0]) * get(q[1:] + (f,)) + dl(f, q[0]) * get(q[1:] + (e,))) / 48
                ga += dl(q[0], q[1]) * get(q[2:] + (e, f)) / 24
            A.append([dl(e, f) * get(r4), be, ga])
            b.append(s[c])
    x, _, rank, _ = np.linalg.lstsq(np.array(A), np.array(b), rcond=None)
    res = np.abs(np.array(A) @ x - b).max() / np.abs(b).max()
    return x, rank, res, len(b), len(vec)


for k, seed in ((1, 82), (2, 82), (3, 257)):              # points far from massless W bosons
    x, rank, res, eqs, nv = loop_integral(k, seed)
    print('k = %d heterotic integral: alpha, beta, gamma = %s, expected %s; %d equations, residual %.0e' % (
        k, np.round(x, 5), ((2 - k) / 4, 4 - k, 3), eqs, res))
    assert rank == 3 and np.allclose(x, [(2 - k) / 4, 4 - k, 3], atol=2e-3) and res < 1e-3
