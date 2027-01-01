"""Ratios (n,0) at higher level, d = 25: explicit Fock states against the averaged Gram matrix (own code) and shortcut.py. Usage: python -X utf8 high.py"""
import sys
sys.argv = ['x', '25', '2', '28']
from fock import *
from scipy.special import eval_gegenbauer
def avg_two(n, c):
    """projection of the plane state (Y = ground) on two-tachyon states: Gram matrix averaged over rotations around the plane"""
    p1, p4, KX, KY, k = sc.kin(S, n, 0, c)
    al = 2 * (p4 * eta3 * KX).sum()
    M = math.sqrt(n - 1 + M2); E = (n - 1) / (2 * M); q2 = E * E + 1; q = math.sqrt(q2)
    R = (n + 1) * (n + 2) // 2 + 6
    v = rng.normal(size=(R, d - 1)); v /= np.linalg.norm(v, axis=1)[:, None]
    a, rho = v[:, :2], np.sqrt(1 - (v[:, :2] ** 2).sum(1))
    x, w = roots_jacobi(n + 2, (d - 6) / 2, (d - 6) / 2); w = w / w.sum()         # sphere in d-3 dims
    G = sum(wi * bin_(2 * (q2 * (a @ a.T + np.outer(rho, rho) * xi) - E * E) + n - 1, n)[n] for xi, wi in zip(x, w))
    ev, U = np.linalg.eigh(G); keep = ev > 1e-13 * ev[-1]
    g, b = KX[0] / -M, KX[1:] / KX[0]
    k0 = -E * np.ones(R); kk = q * a; bk = kk @ b
    out = np.column_stack([g * (k0 + bk), kk + np.outer((g - 1) * bk / (b @ b) + g * k0, b)])
    a1, a4 = bin_(2 * out @ (eta3 * p1), n), bin_(2 * out @ (eta3 * p4), n)
    V = sum(beta(al - i + 1, S + 1 - al + i) * (-1.) ** (n - i) * a1[n - i] * a4[i] for i in range(n + 1))
    return ((U[:, keep].T @ V) ** 2 / ev[keep]).sum(), keep.sum()
for na in (8, 24, 40):
    x, w = roots_jacobi(na, (d - 4) / 2, (d - 4) / 2); x, w = x[na // 2:], w[na // 2:]
    out = []
    for n in (3, 4, 6):
        T = np.array([(every(n, 0, c), avg_two(n, c)[0]) for c in x]); I = w @ T
        out.append('(%d,0) %.6f' % (n, I[1] / I[0]))
    print('own ratios, angular nodes', na, *out, flush=True)
H = {q: sc.harmonics(q, d) for q in (0, 6, 8)}
grid = sc.nodes(40); tr = sc.trace(S, 8, 0, grid)
for n in (6, 8):
    t, r = avg_two(n, .5)
    print(n, 'two own/author-1 %.1e (rank %d of %d)' % (t / sc.two(S, n, 0, .5, d, H) - 1, r, (n + 1) * (n + 2) // 2), ' every own/author-1 %.1e' % (every(n, 0, .5) / sc.every(S, n, 0, .5, tr, grid) - 1))
