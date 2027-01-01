"""Open-channel mode-sum check of the non-planar four-gluon loop, no theta functions. Usage: python loop_open.py"""
import itertools, math
import numpy as np
TWO_PI = 2 * math.pi


def props(u, other_edge, t, M=400):
    """Contractions <aX' aX'>, <psi psi> (NS, NS with sign, R) and ln of the scalar factor; u = -ln rho in (0, 2 pi t)."""
    lw = TWO_PI * t
    n = np.arange(1, M)
    r = n - .5
    s = -1. if other_edge else 1.
    cos_n = s ** n
    a, b = np.exp(-n * u), np.exp(-n * (lw - u))
    den = 1 - np.exp(-n * lw)
    P = (n * cos_n * (a + b) / den).sum() + 1 / lw
    g = -(cos_n * (a + b) / n / den).sum() - u * u / (2 * lw) + u / 2
    ph = np.exp(1j * math.pi * r) if other_edge else np.ones(M - 1)
    wr = np.exp(-r * lw)
    # <psi_r psi_-r> = 1/(1 +- w^r), <psi_-r psi_r> = +- w^r/(1 +- w^r)
    fwd, bwd = ph * np.exp(-r * u), np.conj(ph) * np.exp(-r * (lw - u))
    G = {'ns': (fwd / (1 + wr) + bwd / (1 + wr)).sum(), 'nsm': (fwd / (1 - wr) - bwd / (1 - wr)).sum(),
         'r': .5 + (cos_n * (np.exp(-n * u) + np.exp(-n * (lw - u))) / (1 + np.exp(-n * lw))).sum()}
    return P, G, g


def pfaffian(A):
    if len(A) == 0:
        return 1
    tot = 0
    for j in range(1, len(A)):
        if A[0, j] != 0:
            k = [x for x in range(1, len(A)) if x != j]
            tot += (-1) ** (j - 1) * A[0, j] * pfaffian(A[np.ix_(k, k)])
    return tot


def wick(vec_k, vec_e, P, G):
    """< prod_i (e_i.dX + k_i.psi e_i.psi) >, momenta in units 2 alpha' = 1."""
    tot = 0
    for m in range(5):
        for S in itertools.combinations(range(4), m):
            rest = [i for i in range(4) if i not in S]
            if len(rest) % 2:
                continue
            if not rest:
                bos = 1
            else:
                pair = lambda i, j: P[i, j] * (vec_e[i] @ vec_e[j])
                if len(rest) == 2:
                    bos = pair(*rest)
                else:
                    a, b, c, d = rest
                    bos = pair(a, b) * pair(c, d) + pair(a, c) * pair(b, d) + pair(a, d) * pair(b, c)
            f = [(i, v) for i in S for v in (vec_k[i], vec_e[i])]
            A = np.zeros((len(f), len(f)), complex)
            for x in range(len(f)):
                for y in range(x + 1, len(f)):
                    if f[x][0] != f[y][0]:
                        A[x, y] = G[f[x][0], f[y][0]] * (f[x][1] @ f[y][1])
            tot += bos * pfaffian(A)
    return tot


def kinematics(a12, a13):
    """Null complex vectors with sum zero, k_i.k_j = a_ij, in the first six directions."""
    a14 = -a12 - a13
    G = np.array([[0, a12, a13], [a12, 0, a14], [a13, a14, 0]], complex)
    w, U = np.linalg.eigh(G.real)
    K = U * np.sqrt(w.astype(complex))
    k = np.zeros((4, 10), complex)
    k[:3, :3] = K
    k[3] = -k[:3].sum(0)
    return k, a14


def loop(t, x, k, e, M=400):
    """NS, NS(-)^F, one MW tower contributions, without and with the scalar factor."""
    edge = (0, 0, 1, 1)
    P, G, g = {}, {n: {} for n in ('ns', 'nsm', 'r')}, 0
    for i, j in itertools.combinations(range(4), 2):
        du = TWO_PI * t * (x[j] - x[i])
        swap = du < 0
        p, f, sc = props(abs(du), edge[i] != edge[j], t, M)
        P[i, j] = P[j, i] = p
        for n in f:
            val = -f[n] if swap else f[n]
            if edge[i] != edge[j] and swap:
                val = -np.conj(f[n]) if n != 'r' else -f[n]
            G[n][i, j] = val
        g += (k[i] @ k[j]).real * sc
    n = np.arange(1, M)
    r = n - .5
    wn, wr = np.exp(-TWO_PI * t * n), np.exp(-TWO_PI * t * r)
    lb = -8 * np.log1p(-wn).sum()
    h = math.pi * t
    Z = {'ns': math.exp(h + lb + 8 * np.log1p(wr).sum()), 'nsm': math.exp(h + lb + 8 * np.log1p(-wr).sum()),
         'r': 16 * math.exp(lb + 8 * np.log1p(wn).sum())}
    br = {s: wick(k, e, P, G[s]) for s in Z}
    boson = .5 * (Z['ns'] * br['ns'] - Z['nsm'] * br['nsm'])
    return boson, -.5 * Z['r'] * br['r'], g


def main():
    e = np.zeros((4, 10))
    e[0, 6] = e[1, 6] = e[2, 7] = e[3, 7] = 1
    a12, a13 = .37, -.91
    k, a14 = kinematics(a12, a13)
    print('null, momentum:', abs(np.einsum('ij,ij->i', k, k)).max(), abs(k.sum(0)).max(), ' a13*a14 =', a13 * a14)
    print('t, positions: boson tower, fermion tower, sum')
    for t in (2., 1., .5, .25):
        for x in ((.1, .43, .7, .95), (.2, .33, .15, .8), (0., .5, .3, .41)):
            b, f, _ = loop(t, x, k, e)
            print('  ', t, x, np.round(b, 8), np.round(f, 8), np.round(b + f, 8))
    print('t -> 0: (boson + n * fermion) / [ 1/2 e^{pi/t} (1-a12)^2 pi^4/(sin^2 sin^2)/(2 pi)^4 ]')
    x = (.1, .43, .7, .95)
    base = .5 * (1 - a12) ** 2 / 16 / (math.sin(math.pi * .33) * math.sin(math.pi * .25)) ** 2
    for t in (.4, .3, .25):
        b, f, _ = loop(t, x, k, e)
        print('  t =', t, [(n, round(((b + n * f) / base * math.exp(-math.pi / t)).real, 6)) for n in (0, 1, 2)])
    print('scalar factor: slope of g in pi/t (pole where 1 - slope*... = 0), expected -a12/2')
    g1, g2 = loop(.05, x, k, e, 1500)[2], loop(.04, x, k, e, 1500)[2]
    print('  ', (g2 - g1) / (math.pi / .04 - math.pi / .05), -a12 / 2)


if __name__ == '__main__':
    main()
