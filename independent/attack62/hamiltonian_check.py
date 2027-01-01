"""Second-order perturbation theory from the energy functional itself (all time orderings, SU(2) colour, Coulomb term) against ym_pairs.block: python hamiltonian_check.py E  (E = 5 or 6)"""
import sys, itertools
E = int(sys.argv[1]) if len(sys.argv) > 1 else 5
sys.argv = ['x', str(E)]
import numpy as np, ym_pairs as y
rng = np.random.default_rng(1); eps = y.eps; W = y.W
# a field is (A, curl A, Pi), each (batch, colour, 3, grid); H as a functional, g = 1
cross = lambda P, Q: np.stack([P[:, :, (i + 1) % 3] * Q[:, :, (i + 2) % 3] - P[:, :, (i + 2) % 3] * Q[:, :, (i + 1) % 3] for i in range(3)], 2)
def AA(A):                                                   # f^{abc} A^b x A^c
    return np.stack([2 * cross(A[:, [(a + 1) % 3]], A[:, [(a + 2) % 3]])[:, 0] for a in range(3)], 1)
def H3(F): return (F[1] * AA(F[0]) * W).sum((1, 2, 3)) / 2
def H4(F): return ((AA(F[0]) ** 2) * W).sum((1, 2, 3)) / 8
def HC(F):                                                   # (1/2) rho (-Laplace)^-1 rho, rho^a = f^{abc} A^b.Pi^c, constant mode dropped
    rho = np.einsum('abc,zbig,zcig->zag', eps, F[0], F[2])
    up, dn = (rho * W) @ y.scal.conj().T, (rho * W) @ y.scal.T
    return (up * dn * np.where(y.sk == 0, 0, 1 / np.where(y.sk == 0, 1, y.sk))).sum((1, 2)) / 2
def multi(H, Fs):
    """Coefficient of c1 c2 ... in H(sum c_i F_i)."""
    tot = 0
    for r in range(1, len(Fs) + 1):
        for S in itertools.combinations(Fs, r): tot = tot + (-1) ** (len(Fs) - r) * H([sum(f[q] for f in S) for q in range(3)])
    return tot
def ext(h, k):
    ix = y.ext[h * k]; v = rng.normal(size=len(ix)) + 1j * rng.normal(size=len(ix)); c = rng.normal(size=3)
    A = np.einsum('a,ig->aig', c, np.einsum('m,mig->ig', v, y.modes[ix]))[None] / np.sqrt(2 * k)
    return dict(k=k, v=v, c=c, i=[A, h * k * A, -1j * k * A], o=[A.conj(), h * k * A.conj(), 1j * k * A.conj()])
keep = np.where(abs(y.lab) <= E)[0]; ka = abs(y.lab[keep])
def alpha(q, c, out):
    m = y.modes[keep[q]] / np.sqrt(2 * ka[q]); m = m.conj() if out else m; A = np.zeros((1, 3) + m.shape, complex); A[0, c] = m
    return [A, y.lab[keep[q]] * A, (1j if out else -1j) * ka[q] * A]
kk = np.tile(ka, 3)
def vertex(p, q, out):
    """multi(H3, [p, q, alpha]) for every intermediate alpha: H3 is linear in alpha, so project its source."""
    AA2 = AA(p[0] + q[0]) - AA(p[0]) - AA(q[0])
    src = np.zeros_like(AA2)
    for u, w in ((p, q), (q, p)):
        for a, b, c in itertools.permutations(range(3)): src[:, c] += 2 * eps[a, b, c] * cross(u[1][:, [a]], w[0][:, [b]])[:, 0]
    m = y.modes[keep]; m = m.conj() if out else m; m = (m * W).reshape(len(keep), -1).T / np.sqrt(2 * ka)
    pr = lambda X: X[0].reshape(3, -1) @ m
    num = (pr(AA2) * y.lab[keep] + pr(src)) / 2
    for _ in range(2):                                       # spot check against the functional itself
        i, c = rng.integers(len(keep)), rng.integers(3)
        assert abs(multi(H3, [p, q, alpha(i, c, out)])[0] - num[c, i]) < 1e-10
    return num.ravel()
def second(p1, p2, p3, p4):
    e = p1['k'] + p2['k']; tot = 0
    def add(emit, absorb, En):
        num = vertex(*emit, True) * vertex(*absorb, False); d = e - En
        assert abs(num[d == 0]).max(initial=0) < 1e-9; return (num[d != 0] / d[d != 0]).sum()
    tot += add([p1['i'], p2['i']], [p3['o'], p4['o']], kk) + add([p3['o'], p4['o']], [p1['i'], p2['i']], kk + 2 * e)
    for a, b in ((p3, p4), (p4, p3)):                        # 1 -> a, 2 -> b
        tot += add([p1['i'], a['o']], [p2['i'], b['o']], a['k'] + kk + p2['k']) + add([p2['i'], b['o']], [p1['i'], a['o']], b['k'] + kk + p1['k'])
    return tot
def vec(h, p, q): return np.concatenate([np.kron(p['v'], q['v']) if k == p['k'] else np.zeros((k * k - 1) * ((E - k) ** 2 - 1)) for k in range(2, E - 1)])
for hin, hout, k1, k3 in (((1, -1), (1, -1), 2, 3), ((1, -1), (1, -1), 2, 2), ((1, -1), (-1, 1), 2, E - 2), ((1, 1), (1, 1), 2, 3)):
    p1, p2, p3, p4 = ext(hin[0], k1), ext(hin[1], E - k1), ext(hout[0], k3), ext(hout[1], E - k3)
    F4 = [p1['i'], p2['i'], p3['o'], p4['o']]
    ex, ct, cb = second(p1, p2, p3, p4), multi(H4, F4)[0], multi(HC, F4)[0]
    K1, K2 = y.block(E, hin, hout)[0], y.block(E, hin, hout[::-1])[0]; i = vec(hin, p1, p2)
    ff = lambda a, b, c, d: np.einsum('eab,ecd,a,b,c,d->', eps, eps, a['c'], b['c'], c['c'], d['c'])
    want = (ff(p1, p3, p2, p4) * (vec(hout, p3, p4).conj() @ K1 @ i) + ff(p1, p4, p2, p3) * (vec(hout, p4, p3).conj() @ K2 @ i)) / (4 * np.pi ** 2)
    print(f"E={E} {hin}->{hout} k=({k1},{E-k1})->({k3},{E-k3}): exchange {ex:.5f} contact {ct:.5f} Coulomb {cb:.5f} | sum {ex+ct+cb:.7f} block {want:.7f} diff {abs(ex+ct+cb-want):.1e}")
