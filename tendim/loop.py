"""Checks for LOOP.md: emission algebra, sectors and the one-loop four-gluon amplitude. Usage: python -X utf8 loop.py"""
from itertools import combinations
import numpy as np
from mpmath import mp, mpf, mpc, jtheta, exp, pi, sin, quad, gamma, sqrt, nstr

mp.dps = 25
rng = np.random.default_rng(5)
L = 9


def series_mul(a, b):
    c = [0] * L
    for i, x in enumerate(a):
        for j, y in enumerate(b[:L - i]):
            c[i + j] += x * y
    return c


def power(a, k):
    r = [1] + [0] * (L - 1)
    for _ in range(k):
        r = series_mul(r, a)
    return r


def characters():
    """Levels of Heisenberg^8 x so(8)_1 modules, in half-integer steps from their lowest state."""
    fock, half, whole = ([1] + [0] * (L - 1) for _ in range(3))
    for e in range(2, L, 2):
        fock = series_mul(fock, [int(i % e == 0) for i in range(L)])
        whole = series_mul(whole, [int(i in (0, e)) for i in range(L)])
    for e in range(1, L, 2):
        half = series_mul(half, [int(i in (0, e)) for i in range(L)])
    fock, half, whole = power(fock, 8), power(half, 8), power(whole, 8)
    even = [x if i % 2 == 0 else 0 for i, x in enumerate(half)]
    odd = [x if i % 2 else 0 for i, x in enumerate(half)]
    return series_mul(fock, even)[::2], series_mul(fock, odd)[1::2], [8 * x for x in series_mul(fock, whole)[::2]]


def current_rank(level):
    """Rank of J_{-m}^{ij} products on the 8 states b^k_{-1/2}|0>, against all odd fermion states of that level."""
    modes = [(r, i) for r in range(1, 2 * level + 2, 2) for i in range(8)]

    def basis(E, start=0):
        if E == 0:
            yield ()
        for a in range(start, len(modes)):
            if modes[a][0] <= E:
                for rest in basis(E - modes[a][0], a + 1):
                    yield (modes[a],) + rest

    def create(state, op):
        out = {}
        for s, c in state.items():
            if op not in s:
                k = sum(x < op for x in s)
                out[tuple(sorted(s + (op,)))] = c * (-1) ** k
        return out

    def destroy(state, op):
        return {tuple(x for x in s if x != op): c * (-1) ** s.index(op) for s, c in state.items() if op in s}

    def J(m, i, j, state):
        """Mode -m of psi^i psi^j, i != j, on a state."""
        out = {}
        top = 2 * level + 1
        for r in range(-top, top + 2 * m + 1, 2):
            x = 2 * m - r
            t = create(state, (x, j)) if x > 0 else destroy(state, (-x, j))
            t = create(t, (r, i)) if r > 0 else destroy(t, (-r, i))
            for s, c in t.items():
                out[s] = out.get(s, 0) + c
        return out
    layers = {0: [{((1, k),): 1} for k in range(8)]}
    for l in range(1, level + 1):
        layers[l] = [J(m, i, j, s) for m in range(1, l + 1) for i, j in combinations(range(8), 2) for s in layers[l - m]]
        index = {s: n for n, s in enumerate(basis(2 * l + 1))}
        M = np.zeros((len(layers[l]), len(index)))
        for row, s in enumerate(layers[l]):
            for key, c in s.items():
                M[row, index[key]] = c
        w = np.linalg.eigvalsh(M.T @ M)
        rank = int((w > 1e-9 * w.max()).sum())
        # keep a spanning set only
        keep, Q = [], np.zeros((0, len(index)))
        for row in rng.permutation(len(M)):
            v = M[row] - Q.T @ (Q @ M[row])
            v -= Q.T @ (Q @ v)
            if np.linalg.norm(v) > 1e-7:
                keep.append(layers[l][row])
                Q = np.vstack([Q, v / np.linalg.norm(v)])
            if len(keep) == rank:
                break
        layers[l] = keep
    return rank, len(index)


def kernels(q, x1, x2, x3, x4):
    """Closed-channel strip: gluons 1, 2 on one edge, 3, 4 on the other; returns P and S_nu."""
    lnq = mp.log(q)
    tau = lnq / (1j * pi)
    w = {(1, 2): x1 - x2, (3, 4): x3 - x4}
    for i, a in ((1, x1), (2, x2)):
        for j, b in ((3, x3), (4, x4)):
            w[i, j] = a - b - tau / 2
    t1 = lambda z, d=0: jtheta(1, pi * z, q, d) * pi ** d
    P = {p: -(t1(z, 2) / t1(z) - (t1(z, 1) / t1(z)) ** 2) for p, z in w.items()}
    S = {n: {p: jtheta(n, pi * z, q) * t1(0, 1) / (jtheta(n, 0, q) * t1(z)) for p, z in w.items()} for n in (2, 3, 4)}
    return P, S


def bracket(P, S, a):
    """Contractions for polarisations e1 = e2, e3 = e4, orthogonal to each other and to all momenta."""
    return (P[1, 2] * P[3, 4] - a[3, 4] * S[3, 4] ** 2 * P[1, 2] - a[1, 2] * S[1, 2] ** 2 * P[3, 4]
            + S[1, 2] * S[3, 4] * (a[1, 2] * a[3, 4] * S[1, 2] * S[3, 4]
                                   - a[1, 3] * a[2, 4] * S[1, 3] * S[2, 4] + a[1, 4] * a[2, 3] * S[1, 4] * S[2, 3]))


def main():
    o, v, s = characters()
    print('1. so(8)_1 x oscillators, states per level: o', o, '\n   v', v, '\n   s = c', s)
    print('2. currents on the 8 gluon states: (rank, all fermion states)', [current_rank(l) for l in (1, 2)])
    A, B = mpf('.37'), mpf('-.91')
    a = {(1, 2): A, (3, 4): A, (1, 3): B, (2, 4): B, (1, 4): -A - B, (2, 3): -A - B}
    sign = {3: 1, 4: -1, 2: -1}
    print('3. integrand: bosons + fermions, and bosons alone, at three sets of positions')
    for q in (mpf('.05'), mpf('.2')):
        for x in ((.1, .43, .7, .95), (.2, .33, .15, .8), (.0, .5, .3, .41)):
            P, S = kernels(q, *map(mpf, x))
            term = {n: sign[n] * jtheta(n, 0, q) ** 4 * bracket(P, S[n], a) for n in (2, 3, 4)}
            eta12 = (jtheta(1, 0, q, 1) / 2) ** 4
            print('   q =', q, nstr(sum(term.values()) / eta12 / pi ** 4, 10), nstr((term[3] + term[2]) / eta12 / pi ** 4, 10))
    print('   expected with fermions: -32 a13 a14 =', nstr(-32 * B * (-A - B), 10))
    print('4. leading term of the boson loop as q -> 0, over (1-a12)(1-a34) pi^4/(sin^2 sin^2)')
    for q in (mpf('1e-3'), mpf('1e-5'), mpf('1e-7')):
        P, S = kernels(q, mpf('.1'), mpf('.43'), mpf('.7'), mpf('.95'))
        lead = (1 - A) ** 2 * pi ** 4 / (sin(pi * mpf('.33')) * sin(pi * mpf('.25'))) ** 2
        print('   ', nstr(bracket(P, S[3], a) / lead, 12))
    print('5. edge integral: (1-a) int_0^1 sin^(a-2) against -2 Gamma((a+1)/2)/(sqrt(pi) Gamma(a/2)); tachyon at a = 2')
    for y in (mpf('1.5'), mpf(2), mpf(3)):
        print('   a =', y, nstr((1 - y) * quad(lambda x: sin(pi * x) ** (y - 2), [0, .5, 1]), 10),
              nstr(-2 * gamma((y + 1) / 2) / (sqrt(pi) * gamma(y / 2)), 10))


if __name__ == '__main__':
    main()
