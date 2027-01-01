"""Count the bosonic strings two gluons can make, from the four-gluon residue and SO(9) group theory only. Usage: python -X utf8 counts.py [highest level for the brute-force rank]

Residue at level n = t8F^4 x (t+1)...(t+n-1); t8F^4 is the level-1 residue (44 + 84), the polynomial is a sum of SO(9) scalars c_l Y_l.Y_l.
So S2(n) = span of v(n^,e1,e2) x Y_l(n^), l <= n-1, l = n-1 mod 2, c_l > 0. Irreps by Frobenius: 8 x 8 = 1 + 28 + 35 of SO(8)."""
import sys
from fractions import Fraction as Q
import numpy as np
from numpy.polynomial import polynomial as Po


def dim(*lam):                                        # Weyl dimension of SO(9)
    lam = list(lam) + [0] * (4 - len(lam)); r = [Q(7, 2), Q(5, 2), Q(3, 2), Q(1, 2)]; l = [a + b for a, b in zip(lam, r)]; d = Q(1)
    for i in range(4):
        d *= l[i] / r[i]
        for j in range(i): d *= (l[j] ** 2 - l[i] ** 2) / (r[j] ** 2 - r[i] ** 2)
    return int(d)


def geg(l, nu=Q(7, 2)):
    a, b = [Q(1)], [Q(0), 2 * nu]
    if l == 0: return a
    for k in range(2, l + 1):
        c = [Q(0)] * (k + 1)
        for i, x in enumerate(b): c[i + 1] += 2 * (k + nu - 1) * x / k
        for i, x in enumerate(a): c[i] -= (k + 2 * nu - 2) * x / k
        a, b = b, c
    return b


def spins(n):                                         # c_l of prod (t+i), t = -n(1-x)/2
    p = [Q(1)]
    for i in range(1, n):
        q = [Q(0)] * (len(p) + 1)
        for k, x in enumerate(p): q[k] += x * (i - Q(n, 2)); q[k + 1] += x * Q(n, 2)
        p = q
    c = {}
    for l in range(n - 1, -1, -1):
        g = geg(l); c[l] = p[l] / g[l]; p = [x - c[l] * (g[k] if k < len(g) else 0) for k, x in enumerate(p[:l + 1])]
    return c


def sym_rank(ls, rng):
    """Sum of multiplicities of the [j]: number of SO(8)-invariant vectors in S2, as the rank of invariant harmonic functions."""
    rows = []
    for _ in range(60):
        n = rng.normal(size=9); n /= np.linalg.norm(n); e = rng.normal(size=(2, 9)); e -= np.outer(e @ n, n)
        ee = e[0] @ e[1]; M = (np.outer(e[0], e[1]) + np.outer(e[1], e[0])) / 2 - ee * (np.eye(9) - np.outer(n, n)) / 8   # the 35
        for V in (M, np.outer(n, n) - np.eye(9) / 9):
            z = np.eye(9)[0]; c = n[0]; r = []
            for l in ls:
                def ders(L):                          # Z = |x|^L C_L(x.z/|x|) : first and second derivatives by polynomial algebra
                    g = [float(x) for x in geg(L)]; G = np.zeros(9); H = np.zeros((9, 9))
                    for k, a in enumerate(g):         # a c^k rho^s, s = (L-k)/2, rho = x.x
                        if a == 0: continue
                        s = (L - k) // 2
                        G += a * ((k * c ** (k - 1) if k else 0) * z + 2 * s * c ** k * n)
                        H += a * ((k * (k - 1) * c ** (k - 2) if k > 1 else 0) * np.outer(z, z) + (k * c ** (k - 1) if k else 0) * 2 * s * (np.outer(z, n) + np.outer(n, z)) + c ** k * (2 * s * np.eye(9) + 4 * s * (s - 1) * np.outer(n, n)))
                    return G, H
                r += [V[0, 0] * Po.polyval(c, [float(x) for x in geg(l)]), V[0] @ ders(l + 1)[0], (V * ders(l + 2)[1]).sum()]
            rows.append(r)
    A = np.array(rows); s = np.linalg.svd(A / np.abs(A).max(0).clip(1e-300), compute_uv=False)
    return int((s > 1e-9 * s[0]).sum()), s


def irreps(n):
    ls = [l for l, c in spins(n).items() if c > 0]; assert all(c >= 0 for c in spins(n).values()); has = lambda *x: any(l in ls for l in x); o = {}
    for j in range(0, n + 2):
        if (j - n - 1) % 2 == 0 and has(j - 2, j, j + 2): o[j,] = 0   # multiplicity from sym_rank
        if j >= 2 and (j - n) % 2 == 0 and has(j - 1, j + 1): o[j, 1] = 1        # 35
        if j >= 1 and (j - n + 1) % 2 == 0 and has(j): o[j, 1] = 1               # 28
        if j >= 2 and (j - n + 1) % 2 == 0 and has(j): o[j, 2] = 1
        if j >= 1 and (j - n) % 2 == 0 and has(j - 1, j + 1): o[j, 1, 1] = 1
    return ls, o


def tr(*F): return np.einsum('...ii', F[0] @ F[1] @ F[2] @ F[3]) if len(F) == 4 else np.einsum('...ij,...ji', F[0], F[1])


def gram(n, M, rng):
    """Four-gluon residue matrix with real kinematics in the rest frame, Lorentz indices lowered by hand; t8F^4 explicit."""
    eta = np.diag([-1.] + [1.] * 9); E = np.sqrt(n) / 2
    v = rng.normal(size=(M, 9)); v /= np.linalg.norm(v, axis=1)[:, None]; e = rng.normal(size=(M, 2, 9)); e -= np.einsum('mai,mi,mj->maj', e, v, v)
    pad = lambda x, t: np.concatenate([np.full(x.shape[:-1] + (1,), t), x], -1)
    F = []
    for k, ep in ((pad(v, 1.) * E, pad(e[:, 0], 0.)), (pad(-v, 1.) * E, pad(e[:, 1], 0.))):
        T = np.einsum('mi,mj->mij', k, ep); F.append((T - T.transpose(0, 2, 1)) @ eta)          # F^mu_nu
    A, B = F; f = lambda X: X.reshape(M, 100); t_ = lambda X: f(X.transpose(0, 2, 1))
    AB, BA = A @ B, B @ A; two = lambda X, Y: f(X) @ t_(Y).T                                  # tr(X_i Y_j)
    s4 = two(AB, AB) + two(AB, BA) + sum(0 for _ in ())                                        # tr(1 2 3 4), tr(1 2 4 3)
    # tr(1 3 2 4) = A^a_b A'^b_c B^c_d B'^d_a
    X = np.einsum('mab,mcd->mbcda', A, B).reshape(M, -1); Y = np.einsum('mbc,mda->mbcda', A, B).reshape(M, -1)
    s4 = s4 + X @ Y.T
    dd = np.einsum('mij,mji->m', A, B); s2 = np.outer(dd, dd) + two(A, A) * two(B, B) + two(A, B) * two(B, A)
    t8 = 8 * s4 - 2 * s2
    x = v @ v.T; p = np.ones_like(x)
    for i in range(1, n): p = p * (i - n * (1 - x) / 2)                                       # outgoing pair = same momenta, sign even in F
    return t8 * p


if __name__ == '__main__':
    rng = np.random.default_rng(1); top = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    for n in range(1, 6):
        ls, o = irreps(n); r, s = sym_rank(ls, rng); js = [k for k in o if len(k) == 1]; bound = {k: (1 if k[0] in (0, 1) else 2) for k in js}
        rest = sum(dim(*k) * m for k, m in o.items() if len(k) > 1)
        nl = {k: sum(l in ls for l in (k[0] - 2, k[0], k[0] + 2) if l + k[0] >= 2) for k in js}       # copies offered by 44 x [l]
        mult = {k: min(bound[k], nl[k]) for k in js}
        print('level', n, 'spins of scalar factor', {l: str(c) for l, c in spins(n).items() if (l - n + 1) % 2 == 0}, '\n  irreps', {**mult, **{k: m for k, m in o.items() if len(k) > 1}},
              '\n  sum of [j] multiplicities: rank', r, 'table', sum(mult.values()), ' S2 =', rest + sum(dim(*k) * m for k, m in mult.items()), flush=True)
    for n in range(1, top + 1):
        M = {1: 300, 2: 1300, 3: 5000}[n]; w = np.linalg.eigvalsh(gram(n, M, rng)); w = w[::-1] / abs(w).max(); r = int((w > 1e-10).sum())
        print('level', n, 'brute-force rank of the residue', r, 'of', M, 'gap %.1e -> %.1e, most negative %.1e' % (w[r - 1], abs(w[r:]).max(), w.min()), flush=True)
