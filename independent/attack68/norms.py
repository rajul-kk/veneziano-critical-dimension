"""Spin norms c_l^2 of the two-tachyon states in high precision: does the 1e-10 cutoff or rounding of shortcut.two drop genuine states? Usage: python -X utf8 norms.py"""
import sys
import numpy as np, mpmath as mp
sys.path.insert(0, '../../tendim')
import shortcut as sc
mp.mp.dps = 60
def exact(N, d, M2):
    """g_l = int [r^N](1-r)^(-2k.k') P_l, by moments of the polynomial in x with exact beta moments"""
    M2 = mp.mpf(M2); E2 = mp.mpf(N - 1) ** 2 / (4 * (N - 1 + M2)); q2 = E2 + 1
    p = [mp.mpf(1)]                                   # prod_{i<N} (2(q2 x - E2) + i)/(i+1)
    for i in range(N):
        a, b = (i - 2 * E2) / (i + 1), 2 * q2 / (i + 1)
        p = [(p[j] * a if j < len(p) else 0) + (p[j - 1] * b if j else 0) for j in range(len(p) + 1)]
    n = d - 1
    mom = [mp.mpf(0) if k % 2 else mp.beta(mp.mpf(k + 1) / 2, mp.mpf(n - 1) / 2) / mp.beta(mp.mpf(1) / 2, mp.mpf(n - 1) / 2) for k in range(2 * N + 2)]
    lam = mp.mpf(n) / 2 - 1
    P = [[mp.mpf(1)], [mp.mpf(0), mp.mpf(1)]]         # normalised Gegenbauer: (l+2lam) P_{l+1} = 2(l+lam) x P_l - l P_{l-1}
    for l in range(1, N + 1):
        q = [mp.mpf(0)] + [2 * (l + lam) * c for c in P[l]]
        for j, c in enumerate(P[l - 1]): q[j] -= l * c
        P.append([c / (l + 2 * lam) for c in q])
    return [mp.fsum(a * c * mom[i + j] for i, a in enumerate(p) for j, c in enumerate(P[l])) for l in range(N + 1)]
for d, M2 in ((25, 2), (10, 2), (10, '1.2')):
    sc.M2 = float(M2)
    for N in (1, 4, 8, 12, 16, 20, 26, 34):
        g = exact(N, d, M2)
        E = (N - 1) / (2 * float(mp.sqrt(N - 1 + mp.mpf(M2))))
        f = sc.norms(N, d, E, float(np.sqrt(E * E + 1)))
        top = max(g)
        drop = [l for l in range(N + 1) if f[l] <= 1e-10 * f.max()]
        kept = [l for l in range(N + 1) if l not in drop]
        print('d', d, 'M2', M2, 'N', N, 'min g/max %.1e' % (min(g) / top), 'dropped l:', drop, 'true g/max there:', ['%.0e' % (g[l] / top) for l in drop][:6],
              'worst rel err of kept %.0e' % max(abs(f[l] / float(g[l]) - 1) for l in kept))
