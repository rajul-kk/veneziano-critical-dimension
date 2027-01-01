"""Vertices on R x S^3 with inhomogeneous modes: python -X utf8 vertex_s3.py quadT2|quadV1|...|bach0/3|einstein|w3

Fields live in a ring with e1^2=e2^2=e3^2=0, so the multilinear part of an action is exact. Left-invariant orthonormal
frame, [e_a,e_b] = -2 eps_abc e_c. Modes (z, x random spinors, g in SU(2), w = x.g.z, m(z)_a = z.eps.sigma_a.z null):
helicity + : m_a(z) m_b(z) w^(L-2);  helicity - : the same with m(g^-1 eps x). Vectors: one factor m, power L-1.
"""
import itertools
import sys
import numpy as np

S = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)
E2 = np.array([[0, 1], [-1, 0]], complex)
eps = np.zeros((3, 3, 3))
for i, j, k in itertools.permutations(range(3)):
    eps[i, j, k] = np.linalg.det(np.eye(3)[[i, j, k]])
C4 = np.zeros((4, 4, 4)); C4[1:, 1:, 1:] = -2 * eps
TOP = 4 if sys.argv[1].startswith('quad') else 8        # ring dimension: two or three generators
PAIRS = [(a, b) for a in range(TOP) for b in range(TOP) if a & b == 0]


def points(d):
    """Quadrature on S^3, exact for polynomials of degree d in the entries of g; total weight 1."""
    n = d + 1
    x, wx = np.polynomial.legendre.leggauss(d // 4 + 2)
    x, wx = (x + 1) / 2, wx / 2
    f = 2 * np.pi * np.arange(n) / n
    X, P, Q = np.meshgrid(x, f, f, indexing='ij')
    a, b = np.sqrt(1 - X) * np.exp(1j * P), np.sqrt(X) * np.exp(1j * Q)
    W = np.broadcast_to(wx[:, None, None], X.shape) / n ** 2
    return np.moveaxis(np.array([[a, -b.conj()], [b, a.conj()]]).reshape(2, 2, -1), -1, 0), W.ravel()


def jet_mul(A, B):
    """Product of scalar jets (f, e_a f, e_a e_b f)."""
    f, d, h = A; F, D, H = B
    return f * F, d * F[:, None] + f[:, None] * D, \
        h * F[:, None, None] + f[:, None, None] * H + d[:, :, None] * D[:, None] + D[:, :, None] * d[:, None]


def harmonic(g, L, hel, spin, rng):
    """Random TT (spin 2) or divergence-free vector (spin 1) harmonic: jets with tensor indices last."""
    n = len(g)
    z, x = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    z, x = z / np.linalg.norm(z), x / np.linalg.norm(x)
    xg = x @ g
    w = (xg @ z, np.stack([xg @ (1j * S[a] @ z) for a in range(3)], 1),
         np.stack([np.stack([-xg @ (S[a] @ S[b] @ z) for b in range(3)], 1) for a in range(3)], 1))
    eta = np.linalg.inv(g) @ (E2 @ x)                    # e_a eta = -i s_a eta, e_a e_b eta = -s_b s_a eta
    comp = [(eta[:, i], np.stack([(-1j * eta @ S[a].T)[:, i] for a in range(3)], 1),
             np.stack([np.stack([(-eta @ S[a].T @ S[b].T)[:, i] for b in range(3)], 1) for a in range(3)], 1))
            for i in range(2)]
    one = (np.ones(n, complex), np.zeros((n, 3), complex), np.zeros((n, 3, 3), complex))
    m = []
    for a in range(3):
        B = E2 @ S[a]
        if hel > 0:
            m.append((z @ B @ z * one[0], one[1], one[2]))
        else:
            t = [[B[i, j] * u for u in jet_mul(comp[i], comp[j])] for i in range(2) for j in range(2)]
            m.append(tuple(sum(q) for q in zip(*t)))
    base = one
    for _ in range(L - spin):
        base = jet_mul(base, w)
    if spin == 1:
        c = [jet_mul(m[a], base) for a in range(3)]
        return [np.stack([c[a][k] for a in range(3)], -1) for k in range(3)]
    c = [[jet_mul(jet_mul(m[a], m[b]), base) for b in range(3)] for a in range(3)]
    return [np.stack([np.stack([c[a][b][k] for b in range(3)], -1) for a in range(3)], -2) for k in range(3)]


def rmul(sub, A, B):
    out = None
    for a, b in PAIRS:
        t = np.einsum(sub, A[a], B[b])
        if out is None:
            out = np.zeros((TOP,) + t.shape, complex)
        out[a | b] += t
    return out


def curvature(G, dG, ddG, c):
    """Ricci, R, sqrt|det| ratio, inverse; frame metric G, its frame derivatives, c[a,b,d] = coefficient of e_d in [e_a,e_b]."""
    n = G.shape[-1]
    low = lambda H: np.einsum('abd,...dc->...abc', c, H)

    def gam(d, C):                                     # d[..., k, i, j] = e_k G_ij ; result [..., C, A, B] = g(D_A e_B, e_C)
        return .5 * (np.einsum('...abc->...cab', d) + np.einsum('...bac->...cab', d) - d
                     + np.einsum('...abc->...cab', C) - np.einsum('...acb->...cab', C) - np.einsum('...bca->...cab', C))
    Ga, dGa = gam(dG, low(G)), gam(ddG, low(dG))
    G0, X = np.linalg.inv(G[0]), np.zeros_like(G)
    for s in range(1, TOP):
        X[s] = G0 @ G[s]
    X2 = rmul('pij,pjk->pik', X, X); X3 = rmul('pij,pjk->pik', X2, X)
    one = np.zeros_like(X); one[0] = np.eye(n)
    Gi = np.einsum('spij,pjk->spik', one - X + X2 - X3, G0)
    tr = lambda M: np.einsum('spii->sp', M)
    l = .5 * (tr(X) - tr(X2) / 2 + tr(X3) / 3)
    l2 = rmul('p,p->p', l, l)
    vol = l + l2 / 2 + rmul('p,p->p', l2, l) / 6; vol[0] += 1
    up = rmul('pef,pfab->peab', Gi, Ga)
    V = rmul('pcd,pedc->pe', Gi, Ga)
    mix = rmul('pcd,peac->pead', Gi, Ga)
    Ric = rmul('pcd,pdcab->pba', Gi, dGa) - rmul('pcd,pacdb->pba', Gi, dGa) - rmul('pe,peab->pba', V, up) \
        + rmul('pead,pedb->pba', mix, up) - rmul('pcd,pcdab->pba', Gi, np.einsum('dae,spceb->spcdab', c, Ga))
    return Ric, rmul('pba,pba->p', Gi, Ric), vol, Gi


def field4(g, modes, rng):
    """Frame metric jets on R x S^3 at t=0 for modes (kind, L, hel, omega); kind T: h_ab, V: h_0a."""
    n = len(g)
    G = np.zeros((TOP, n, 4, 4), complex); dG = np.zeros((TOP, n, 4, 4, 4), complex)
    dd = np.zeros((TOP, n, 4, 4, 4, 4), complex)
    G[0] = np.diag([-1, 1, 1, 1])
    for i, (kind, L, hel, w) in enumerate(modes):
        h, d, hh = harmonic(g, L, hel, 2 if kind == 'T' else 1, rng)
        H, D, DD = (np.zeros((n,) + (4,) * k, complex) for k in (2, 3, 4))

        def put(T, v):
            if kind == 'T':
                T[..., 1:, 1:] = v
            else:
                T[..., 0, 1:] = v; T[..., 1:, 0] = v
        put(H, h); put(D[:, 1:], d); D[:, 0] = 1j * w * H
        put(DD[:, 1:, 1:], hh); DD[:, 0] = 1j * w * D; DD[:, 1:, 0] = 1j * w * D[:, 1:]
        G[1 << i], dG[1 << i], dd[1 << i] = H, D, DD
    return G, dG, dd


def weyl2(modes, seed=11):
    """Coefficient of the product of all modes in the S^3 average of sqrt(g) Weyl^2 (Gauss-Bonnet dropped), unit-norm modes."""
    g, W = points(2 + sum(L + (4 if h < 0 else 0) for _, L, h, _ in modes))
    G, dG, dd = field4(g, modes, np.random.default_rng(seed))
    Ric, R, vol, Gi = curvature(G, dG, dd, C4)
    M = rmul('pab,pbc->pac', Gi, Ric)
    lag = 2 * rmul('pab,pba->p', M, M) - 2 / 3 * rmul('p,p->p', R, R)
    norm = np.prod([np.sqrt((abs(G[1 << i]) ** 2).sum((1, 2)) @ W) for i in range(len(modes))])
    return (rmul('p,p->p', lag, vol)[-1] @ W) / norm


def quad(kind, L):
    """Quadratic Weyl action of a mode exp(iwt) against exp(-iwt) as a function of w: its zeros are the spectrum."""
    f = (lambda w: (w * w - L * L) * (w * w - (L + 2) ** 2)) if kind == 'T' else (lambda w: w * w - (L + 1) ** 2)
    for hel in (1, -1):
        vals = {w: weyl2([(kind, L, hel, w), (kind, L, hel, -w)]) for w in (0, .5, 1.7, L, L + 1, L + 2)}
        ref = vals[.5] / f(.5)
        err = max(abs(vals[w] - ref * f(w)) for w in vals)
        print(f"quadratic action, {kind} L={L} hel={hel:+d}: c*{'(w^2-L^2)(w^2-(L+2)^2)' if kind == 'T' else '(w^2-(L+1)^2)'}"
              f" with |c|={abs(ref):.4f}, fit error {err:.1e}")
        assert err < 1e-9


ENERGY = {'l': 0, 'u': 2, 'V': 1}


def resonant(top):
    """Triples a+b -> c of K-types with E(c)=E(a)+E(b) allowed by SU(2)xSU(2); l,u: TT with energy L, L+2; V: vector, L+1."""
    E = lambda m: m[1] + ENERGY[m[0]]
    states = [(k, L, h) for L in range(2, top + 1) for k in 'luV' for h in (1, -1)]

    def spins(m):
        s = 1 if m[0] == 'V' else 2
        return ((m[1] + s) / 2, (m[1] - s) / 2)[::m[2]]
    tri = lambda a, b, c: abs(a - b) <= c <= a + b and (a + b + c) % 1 == 0
    return [(a, b, c) for i, a in enumerate(states) for b in states[i:] for c in states
            if E(c) == E(a) + E(b) and a[2] > 0 and all(tri(*s) for s in zip(spins(a), spins(b), spins(c)))]


def bach(part, of, top):
    md = lambda m, s, x=0.: ('V' if m[0] == 'V' else 'T', m[1], m[2], s * (m[1] + ENERGY[m[0]]) + x)
    res = []
    for a, b, c in resonant(top)[part::of]:
        on, off = weyl2([md(a, 1), md(b, 1), md(c, -1)]), weyl2([md(a, 1, .3), md(b, 1, .4), md(c, -1, -.7)])
        res.append((abs(on), abs(off), a, b, c))
    inh = sum(max(m[1] for m in r[2:]) > 2 for r in res)
    print(f"cubic Weyl^2 vertex, part {part}: {len(res)} resonant triples ({inh} beyond L=2): max on-shell |T| "
          f"{max(r[0] for r in res):.1e}; same modes off shell: median {np.median([r[1] for r in res]):.1e}, min {min(r[1] for r in res):.1e}")
    for r in sorted(res, key=lambda r: -r[1])[:2]:
        print(f"    on {r[0]:.1e} off {r[1]:.1e}", *r[2:])


def einstein():
    print("S^3 overlap G of the cubic part of sqrt(g) R[g exp(gamma)], unit-norm TT modes:")
    for Ls, hs in (((2, 2, 2), (1, 1, 1)), ((3, 3, 2), (1, 1, 1)), ((4, 3, 3), (1, 1, 1)), ((5, 4, 3), (1, 1, 1)),
                   ((4, 5, 3), (1, 1, -1)), ((5, 5, 4), (1, 1, -1))):
        g, W = points(2 + sum(L + (4 if h < 0 else 0) for L, h in zip(Ls, hs)))
        n, rng = len(g), np.random.default_rng(3)
        X, d, dd = (np.zeros((8, n) + (3,) * k, complex) for k in (2, 3, 4))
        for i, (L, h) in enumerate(zip(Ls, hs)):
            X[1 << i], d[1 << i], dd[1 << i] = harmonic(g, L, h, 2, rng)
        mm = lambda A, B: rmul('pij,pjk->pik', A, B)
        l1, r1 = lambda A, B: rmul('paij,pjk->paik', A, B), lambda A, B: rmul('pij,pajk->paik', A, B)
        l2, r2 = lambda A, B: rmul('pabij,pjk->pabik', A, B), lambda A, B: rmul('pij,pabjk->pabik', A, B)
        cr = lambda A, B: rmul('paij,pbjk->pabik', A, B) + rmul('pbij,pajk->pabik', A, B)
        X2, dX2, ddX2 = mm(X, X), l1(d, X) + r1(X, d), l2(dd, X) + r2(X, dd) + cr(d, d)
        G = X + X2 / 2 + mm(X2, X) / 6; G[0] += np.eye(3)
        dG = d + dX2 / 2 + (l1(dX2, X) + r1(X2, d)) / 6
        ddG = dd + ddX2 / 2 + (l2(ddX2, X) + r2(X2, dd) + cr(dX2, d)) / 6
        _, R, vol, _ = curvature(G, dG, ddG, -2 * eps)
        norm = np.prod([np.sqrt((abs(X[1 << i]) ** 2).sum((1, 2)) @ W) for i in range(3)])
        print(f"  L {Ls} helicities {hs}: |G| = {abs(rmul('p,p->p', R, vol)[7] @ W) / norm:.1e}, det exp(gamma)-1 = {abs(vol[7]).max():.0e}")


def w3():
    print("Weyl^3 vertex, not conformally invariant: int cos^5 t exp(iKt) dt, K=n1+n2-n3, n=L+1, times S^3 overlap tr(psi^3), types ++-:")
    t, wt = np.polynomial.legendre.leggauss(60); t, wt = t * np.pi / 2, wt * np.pi / 2
    for Ls in itertools.product(range(2, 7), repeat=3):
        if Ls[0] > Ls[1] or sum(Ls) % 2:
            continue
        g, W = points(sum(Ls) + 4); rng = np.random.default_rng(3)
        h = [harmonic(g, L, s, 2, rng)[0] for L, s in zip(Ls, (1, 1, -1))]
        ov = abs(np.einsum('pab,pbc,pca->p', *h) @ W) / np.prod([np.sqrt((abs(x) ** 2).sum((1, 2)) @ W) for x in h])
        K = Ls[0] + Ls[1] - Ls[2] + 1
        J3 = abs(np.cos(t) ** 5 * np.cos(K * t) @ wt)
        assert ov * J3 < 1e-12
        if ov > 1e-9:
            print(f"  L {Ls}: overlap {ov:.1e}, K={K}, time integral {J3:.1e}")


if __name__ == '__main__':
    what = sys.argv[1]
    if what.startswith('quad'):
        quad(what[4], int(what[5]))
    elif what.startswith('bach'):
        bach(*(int(x) for x in what[4:].split('/')), top=int(sys.argv[2]))
    else:
        {'einstein': einstein, 'w3': w3}[what]()
