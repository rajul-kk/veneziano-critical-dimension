"""Real Lorentzian momenta with the signs of Theorem AB, massive legs, chosen P^2. Usage: python region.py"""
import numpy as np
rng = np.random.default_rng(3)
eta = np.array([-1.] + [1.] * 9)
dot = lambda a, b: float(np.sum(eta * a * b))
for n, N in ((4, (0, 2, 1, 3)), (5, (0, 1, 0, 2, 1)), (6, (0, 3, 1, 0, 2, 2))):          # N_1..N_n
    for P2 in (.5, 20.):
        q, qt = np.zeros(10), np.zeros(10)
        q[:2], qt[:2] = (1, 1), (1, -1)
        p = {}
        for j in range(3, n):
            v = rng.normal(size=9) * 6
            p[j] = np.concatenate([[np.sqrt(v @ v + N[j - 1])], v])
        ch, sh = np.cosh(6.), np.sinh(6.)                                               # boost along a transverse axis: K_perp large at fixed K^2
        for v in p.values(): v[0], v[2] = ch * v[0] + sh * v[2], sh * v[0] + ch * v[2]
        K = sum(p.values())
        KK = K[0] ** 2 - K[1] ** 2                                                      # K+K-
        e = np.zeros(10); u = rng.normal(size=8); e[2:] = u - (u @ K[2:]) / (K[2:] @ K[2:]) * K[2:]; e /= np.linalg.norm(e)
        kt = K[2:]; k2 = kt @ kt
        # |P + kt|^2 = K+K- - N_n and |P|^2 = P2 fix P = a kt + b e
        a = (KK - N[n - 1] - P2 - k2) / (2 * k2); b2 = P2 - a * a * k2
        assert b2 > 0
        P = b2 ** .5 * e; P[2:] += a * kt
        p[n] = -K - P
        al = (1 + N[1] / P2) / 2
        bg = al * al * P2 / (2 * abs(dot(q, qt)))
        p1 = al * P + bg ** .5 * (q + qt); p2 = P - p1
        ok = abs(dot(p1, p1)) < 1e-4 and abs(dot(p2, p2) + N[1]) < 1e-4 and abs(dot(p[n], p[n]) + N[n - 1]) < 1e-4
        c = [-2 * bg ** .5 * dot(q, p[j]) for j in range(3, n)]; d = [-2 * bg ** .5 * dot(qt, p[j]) for j in range(3, n)]
        print('n=%d P^2=%.1f s12=%.1f on shell %s, all c,d>0 %s' % (n, P2, 2 * dot(p1, p2), ok, min(c + d) > 0))
