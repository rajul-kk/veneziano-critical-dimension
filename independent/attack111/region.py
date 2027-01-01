"""Real two-time momenta with p_1 and P=p_2+p_3 fixed under the boost, any masses, n=5..8. Usage: python region.py"""
import numpy as np
rng = np.random.default_rng(3)
eta = np.diag([-1., -1.] + [1.] * 8)                 # times 0,1; boost plane (0,2); rest R^{1,7} = (1,3..9)
dot = lambda a, b: a @ eta @ b
R = [1, 3, 4, 5, 6, 7, 8, 9]


def vec(al, be, k):                                  # al, be light-cone components: boost al->z al, be->be/z
    v = np.zeros(10, complex); v[0], v[2] = (al + be) / 2, (al - be) / 2; v[R] = k; return v


def on_shell(k, m2):                                 # rescale the spatial part so that k^2 = m2 >= -k0^2
    k = k.copy(); k[1:] *= np.sqrt((m2 + k[0] ** 2) / (k[1:] @ k[1:])); return k


def build(n, N, L):
    """legs 1 (gluon), 2, 3 boosted, 4..n spectators; N = levels; L = size of P^2"""
    for _ in range(1000):
        al, be = rng.uniform(3, 5, n - 3), rng.uniform(3, 5, n - 3)
        al[-1], be[-1] = -al[:-1].sum(), -be[:-1].sum()
        sp = []
        for j in range(n - 3):                       # p^2 = -al be + k^2 = -N
            m2 = al[j] * be[j] - N[j + 4]
            k = rng.normal(size=8); k[1] += L
            sp.append(on_shell(k, m2))
        if len(sp) < n - 3: continue
        k1 = on_shell(rng.normal(size=8) * .3, 0.)
        K = -k1 - sum(sp)
        M = np.diag([-1.] + [1.] * 7)
        a, b = rng.uniform(1, 2, 2) * np.sqrt(abs(K @ M @ K))   # p_2 = (a,b,x), p_3 = (-a,-b,K-x)
        K2 = K @ M @ K
        if K2 < 5: continue
        c = (K2 + (a * b - N[2]) - (a * b - N[3])) / 2   # K.x
        x0 = c / K2 * K
        r = a * b - N[2] - x0 @ M @ x0               # transverse part: y^2 = r, y.K = 0
        y = rng.normal(size=8); y -= (y @ M @ K) / K2 * K
        if r * (y @ M @ y) <= 0: continue
        x = x0 + y * np.sqrt(r / (y @ M @ y))
        f = lambda z: [None, vec(0, 0, k1), vec(a * z, b / z, x), vec(-a * z, -b / z, K - x)] + [vec(al[j], be[j], sp[j]) for j in range(n - 3)]
        return f
    raise RuntimeError('no sample')


for n in (5, 6, 7, 8):
    for massive in (0, 1):
        ok = 0
        for t in range(50):
            N = {j: int(rng.integers(0, 4)) * massive for j in range(2, n + 1)}
            f = build(n, N, 3.)
            z0 = 1.7 * np.exp(.9j)
            p, w = f(1.), f(z0)
            sq = max(abs(dot(w[j], w[j]) + N.get(j, 0)) for j in range(1, n + 1))
            mom = abs(sum(w[1:])).max()
            s1 = max(abs(dot(w[1], w[j]) - dot(p[1], p[j])) for j in range(2, n + 1))
            real = max(abs(v.imag).max() for v in p[1:])
            s23 = (dot(p[2] + p[3], p[2] + p[3])).real; s123 = dot(p[1] + p[2] + p[3], p[1] + p[2] + p[3]).real
            # slopes of X[3..b] at z->inf and z->0
            big = 1e6
            A = [sum(p[4:b + 1]) for b in range(4, n)]
            Cinf = [(2 * dot(f(big)[3], q)).real / big for q in A]; C0 = [(2 * dot(f(1 / big)[3], q)).real / big for q in A]
            ok += sq < 1e-9 and mom < 1e-9 and s1 < 1e-9 and real == 0 and s23 > 5 and s123 > 5 and min(Cinf) > 0 and min(C0) > 0
        print('n=%d massive=%d: %d/50 samples pass; last s23=%.1f s123=%.1f slopes inf %s zero %s' % (n, massive, ok, s23, s123, np.round(Cinf, 2), np.round(C0, 2)))
