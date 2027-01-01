"""Exact checks for the attack on Theorem XX: bad cusps, the lattices G, and phantoms. Usage: python -B -X utf8 check.py (under 1 minute, one core)"""
import random
from fractions import Fraction as Fr
from math import gcd, isqrt
import numpy as np

random.seed(1)
E8 = [[2 * (i == j) - ((i, j) in S) for j in range(8)] for S in [{e for a, b in
      [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (4, 7)] for e in [(a, b), (b, a)]}] for i in range(8)]
U = [[0, 1], [1, 0]]


def arr(M):
    return np.array(M, dtype=object)


def times(M, c):
    return arr(M) * c


def dsum(*Ms):
    n = sum(len(M) for M in Ms)
    out, i = arr([[0] * n for _ in range(n)]), 0
    for M in Ms:
        out[i:i + len(M), i:i + len(M)] = arr(M)
        i += len(M)
    return out


def reduce_vector(v):
    """Unimodular M with M v = (g, 0, ..., 0), and its inverse."""
    n, v = len(v), list(v)
    M, I = arr(np.eye(n, dtype=int).tolist()), arr(np.eye(n, dtype=int).tolist())
    while True:
        nz = [i for i in range(n) if v[i]]
        i = min(nz, key=lambda j: abs(v[j]))
        if len(nz) == 1:
            break
        for j in nz:
            if j != i:
                q = v[j] // v[i]
                v[j] -= q * v[i]
                M[j] = M[j] - q * M[i]
                I[:, i] = I[:, i] + q * I[:, j]
    M[[0, i]], I[:, [0, i]] = M[[i, 0]], I[:, [i, 0]]
    return M, I


def det(G):
    A, d = [[Fr(x) for x in r] for r in G], Fr(1)
    for i in range(len(A)):
        p = next((r for r in range(i, len(A)) if A[r][i]), None)
        if p is None:
            return Fr(0)
        if p != i:
            A[i], A[p], d = A[p], A[i], -d
        d *= A[i][i]
        for r in range(i + 1, len(A)):
            f = A[r][i] / A[i][i]
            A[r] = [a - f * b for a, b in zip(A[r], A[i])]
    return d


def lll(G):
    """LLL-reduced Gram matrix of a positive form; the transformations are integral and exact, floats only choose them."""
    G, n, k = arr(G).copy(), len(G), 1

    def gs(m):
        L = np.linalg.cholesky(G[:m, :m].astype(float))
        return L / np.diag(L), np.diag(L) ** 2

    while k < n:
        for j in range(k - 1, -1, -1):
            q = round(gs(k + 1)[0][k, j])
            if q:
                G[k] = G[k] - q * G[j]
                G[:, k] = G[:, k] - q * G[:, j]
        mu, B = gs(k + 1)
        if B[k] < (0.75 - mu[k, k - 1] ** 2) * B[k - 1]:
            G[[k, k - 1]] = G[[k - 1, k]]
            G[:, [k, k - 1]] = G[:, [k - 1, k]]
            k = max(k - 1, 1)
        else:
            k += 1
    return G


def short(G, norm):
    """All vectors of exactly this norm, up to sign."""
    n = len(G)
    L = np.linalg.cholesky(G.astype(float))
    d, mu, out, x = np.diag(L) ** 2, L / np.diag(L), [], [0] * n

    def rec(i, left):
        if i < 0:
            v = np.array(x)
            nz = v[v != 0]
            if len(nz) and nz[-1] > 0 and v @ G @ v == norm:
                out.append(v)
            return
        c = -sum(mu[j, i] * x[j] for j in range(i + 1, n))
        r = (max(left, 0) / d[i]) ** .5 + 1e-7
        for t in range(int(np.ceil(c - r)), int(np.floor(c + r)) + 1):
            x[i] = t
            rec(i - 1, left - d[i] * (t - c) ** 2)
        x[i] = 0
    rec(n - 1, norm + 1e-6)
    return out


def system(G, norm=2):
    """Components (rank, number of roots) of the vectors of this norm."""
    R = np.array(short(G, norm), dtype=int)
    if not len(R):
        return ()
    A = R @ G.astype(int) @ R.T != 0
    todo, comps = set(range(len(R))), []
    while todo:
        c, new = set(), {todo.pop()}
        while new:
            c |= new
            new = {j for i in new for j in np.flatnonzero(A[i])} - c
        todo -= c
        comps.append((int(np.linalg.matrix_rank(R[sorted(c)])), 2 * len(c)))
    return tuple(sorted(comps, reverse=True))


def cusp(L, z):
    """Reduced Gram matrix of z-perp / z for a primitive null vector z."""
    assert z @ L @ z == 0 and np.gcd.reduce(z) == 1
    M, I = reduce_vector(L @ z)
    B, c = M[1:], (z @ I)[1:]
    R = reduce_vector(c)[1].T[1:]
    B = R @ B
    return lll(B @ L @ B.T)


NAME = {(8, 240): 'E8', (7, 126): 'E7', (6, 72): 'E6', (16, 480): 'D16', (9, 144): 'D9', (8, 112): 'D8', (7, 84): 'D7',
        (6, 60): 'D6', (5, 40): 'D5', (4, 24): 'D4', **{(n, n * (n + 1)): f'A{n}' for n in range(1, 17)}}


def name(s):
    return ' + '.join(NAME.get(c, str(c)) for c in s) or 'no roots'


Q = arr([1] + [0] * 7)
assert det(E8) == 1 and system(arr(E8)) == ((8, 240),)

# 1. d = 9, N_V = 9: L = E8 + P with P not even unimodular has a cusp, orthogonal to the root Q, that is not E8
print('L = E8 + P: a null vector z orthogonal to Q and its quotient')
orth = [arr(v) for v in np.random.default_rng(1).integers(-2, 3, (60000, 8)) if v @ np.array(E8, dtype=int)[0] == 0]
by_norm = {}
for v in orth:
    if np.gcd.reduce(v) == 1:
        by_norm.setdefault(int(v @ arr(E8) @ v), v)
cases = {'U': U, 'U(2)': times(U, 2), 'U(3)': times(U, 3), 'U(4)': times(U, 4), 'I_{1,1}': [[1, 0], [0, -1]],
         '<2>+<-2>': [[2, 0], [0, -2]], '<4>+<-4>': [[4, 0], [0, -4]], '[0 3;3 2]': [[0, 3], [3, 2]], 'U(6)': times(U, 6)}
for lab, P in cases.items():
    L, P, bad = dsum(E8, P), arr(P), None
    for a in range(-4, 5):
        for b in range(1, 5):
            m = -(arr([a, b]) @ P @ arr([a, b]))
            if m > 0 and int(m) in by_norm and bad is None:
                z = arr(list(by_norm[int(m)]) + [a, b])
                K = cusp(L, z)
                if system(K) != ((8, 240),):
                    bad = z, K
    if lab == 'U':
        assert bad is None
        print(f'  {lab:10s} every cusp tried is E8')
    else:
        z, K = bad
        even = all(K[i][i] % 2 == 0 for i in range(8))
        assert det(K) != 1 or not even
        print(f'  {lab:10s} z = {[int(t) for t in z]}: det {det(K)}, {"even" if even else "odd"}, norm-2 system {name(system(K))}')


# 2. N = 16: G = {x in E8 : (x, u) = (x, v) = 0 mod l} is H^2 + H(l)^2 at the primes of l; G + G is in the genus of E8 + E8(l)
def smith(G):
    """Elementary divisors by repeated pivoting."""
    A, out = arr(G).copy(), []
    while len(A):
        while True:
            i, j = min(((i, j) for i in range(len(A)) for j in range(len(A)) if A[i, j]), key=lambda t: abs(A[t]))
            p = A[i, j]
            for r in range(len(A)):
                if r != i:
                    A[r] = A[r] - (A[r, j] // p) * A[i]
            for c in range(len(A)):
                if c != j:
                    A[:, c] = A[:, c] - (A[i, c] // p) * A[:, j]
            if not any(A[r, j] for r in range(len(A)) if r != i) and not any(A[i, c] for c in range(len(A)) if c != j):
                rest = [(r, c) for r in range(len(A)) for c in range(len(A)) if A[r, c] % p]
                if not rest:
                    break
                A[i] = A[i] + A[rest[0][0]]
        out.append(abs(int(p)))
        A = np.delete(np.delete(A, i, 0), j, 1)
    return sorted(out)


def isotropic_pair(l):
    """u, v in E8, orthogonal to Q, with norms 0 mod 2l and product 0 mod l, independent modulo every prime of l."""
    primes = [p for p in range(2, l + 1) if l % p == 0 and all(p % q for q in range(2, p))]
    good = [v for v in orth if (v @ arr(E8) @ v) % (2 * l) == 0]
    for i, u in enumerate(good[:300]):
        for v in good[i + 1:300]:
            if (u @ arr(E8) @ v) % l == 0 and all(any((u[a] * v[b] - u[b] * v[a]) % p for a in range(8) for b in range(a)) for p in primes):
                return u, v


def sub(B, w, l):
    """Basis of the vectors x in the row span of B with x.w = 0 mod l."""
    c = B @ w % l
    if not any(c):
        return B
    M, _ = reduce_vector(c)
    B, g = M @ B, (M @ c)[0]
    B[0] = B[0] * (l // gcd(l, g))
    return B


print('G of step 3, contains the root Q:')
for l in (2, 3, 4, 5, 6):
    u, v = isotropic_pair(l)
    B = sub(sub(arr(np.eye(8, dtype=int).tolist()), arr(E8) @ u, l), arr(E8) @ v, l)
    G = lll(B @ arr(E8) @ B.T)
    s = smith(G)
    assert s == [1] * 4 + [l] * 4 and system(G) != ((8, 240),)
    print(f'  l = {l}: elementary divisors {s}, norm-2 system of G: {name(system(G))}')

# 3. The same inside L = E8(a) + E8(b) + U: a null vector whose quotient has another system than E8(a) + E8(b)
print('L = E8(a) + E8(b) + U, l = b/a: a cusp orthogonal to Q with another system')
for a, b in ((1, 2), (1, 3), (1, 4), (2, 3)):
    L, found = dsum(times(E8, a), times(E8, b), U), None
    small = [w for m in (2, 4, 6) for w in [by_norm[m]]] + random.sample(orth, 40)
    while found is None:
        x, y = random.choice(small), arr([random.randint(-1, 1) for _ in range(8)])
        n, r = x @ arr(E8) @ x * a + y @ arr(E8) @ y * b, random.choice((3, 5, 7) if a * b % 2 == 0 else (2, 5, 7))
        if n and n % (2 * r) == 0 and gcd(r, a * b) == 1:
            z = arr(list(x) + list(y) + [r, -n // (2 * r)])
            if np.gcd.reduce(z) != 1:
                continue
            K = cusp(L, z)
            s = system(K, 2 * a)
            if s and s != ((8, 240),):
                found = z, K, s
    z, K, s = found
    assert det(K) == (a * b) ** 8
    print(f'  a, b = {a}, {b}: z = {[int(t) for t in z]}, norm-{2 * a} system {name(s)}')

# 4. D16+ and E8 + E8 are neighbouring cusps of II_{17,1} with a common root
L, seen = dsum(E8, E8, U), {}
while len(seen) < 2:
    x, y = random.choice(orth), arr([random.randint(-1, 1) for _ in range(8)])
    n = x @ arr(E8) @ x + y @ arr(E8) @ y
    for r in (2, 3):
        if n % (2 * r) == 0:
            z = arr(list(x) + list(y) + [r, -n // (2 * r)])
            if np.gcd.reduce(z) == 1:
                seen.setdefault(name(system(cusp(L, z))), z)
assert set(seen) == {'E8 + E8', 'D16'}
print('II_{17,1}: cusps orthogonal to Q:', sorted(seen))

# 5. d = 9, N_V = 10: K = E8 + <t>. Only t = 2 (or its dual 1/2) can have a single class
print('E8 + <t> + U: norm-2 system at another cusp')
for t in range(1, 13):
    L, other = dsum(E8, [[t]], U), set()
    for x in random.sample(orth, 150):
        for c in (1, 2, 3):
            for r in (2, 3, 5):
                n = x @ arr(E8) @ x + t * c * c
                if n % (2 * r) == 0 and len(other) < 1:
                    z = arr(list(x) + [c, r, -n // (2 * r)])
                    if np.gcd.reduce(z) == 1:
                        s = system(cusp(L, z))
                        if (8, 240) not in s:
                            other.add(name(s))
    assert bool(other) == (t != 2), (t, other)
    print(f'  t = {t}: {other or "always E8 + A1"}')

# 6. The remaining phantom L = II_{9,1} + A1: sixth moments, and the theta lift of E_{4,1}/Delta
roots = np.array(short(arr(E8), 2), dtype=int) @ np.array(E8, dtype=int)
y = arr([1, 2, -1, 3, 0, 1, 1, -2])
inv = 2 * sum(int(v @ y) ** 6 for v in roots), int((arr(E8) @ y) @ y)
q2 = Fr(inv[0], 1) / Fr(inv[1]) ** 3
assert q2 == 30                                               # sum over 240 roots of (q.x)^6 = 30 (x^2)^3
c = Fr(2 * 2 ** 3)                                             # A1: r and -r give 2 (r^2)^3 (x^2)^3
print('E8 + A1: density of A1 shifts / density of E8 shifts must be', q2 / c)
theta_E7_1 = len([v for v in roots if v[0] in (1, -1)])        # E8 -> E7 + A1: E_{4,1}/Delta has pole 1 at norm 2, this/2 at norm 1/2
print('E_{4,1}/Delta: coefficient 1 at norm 2 and', theta_E7_1, 'at norm 1/2, together', 1 + Fr(theta_E7_1, 2 ** 6))
assert theta_E7_1 == 56 and 1 + Fr(56, 64) == q2 / c
