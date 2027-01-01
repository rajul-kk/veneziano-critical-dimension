"""Attack on Theorem RR (and revised PP, QQ) of tendim/RANK.md. Usage: python -B -X utf8 check.py (under a minute)"""
import os
import sys
import time
from itertools import combinations, product
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np
from scipy.linalg import expm, logm
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tendim'))
from partners import residual

start = time.time()


def setup(n, k, seed):
    rng = np.random.default_rng(seed)
    comb = rng.normal(size=(2 * k + 2, k))
    comb /= np.linalg.norm(comb, axis=1)[:, None]
    pairs = list(combinations(range(n), 2)) + [(n + a, n + b) for a, b in combinations(range(k), 2)]
    return rng, comb, pairs


def matrices(x, n, k, pairs):
    N = np.zeros((k, n + k, n + k))
    for a, row in enumerate(x.reshape(k, len(pairs))):
        for v, (p, q) in zip(row, pairs):
            N[a, p, q], N[a, q, p] = v, -v
        N[a, 0, n + a] = N[a, n + a, 0] = 1
    return N


def words(N):
    """Largest trace over all words up to length dim (or 4096 words)."""
    layer, worst = list(N), 0
    for _ in range(N.shape[1]):
        worst = max(worst, max(abs(np.trace(W)) for W in layer))
        layer = [W @ M for W in layer for M in N]
        if len(layer) > 4096:
            break
    return worst


print('1. Is the n = k minimum of partners.py non-zero? More starts, more steps.')
for k, starts, steps in ((2, 6, 150), (3, 8, 150)):
    rng, comb, pairs = setup(k, k, 7)
    runs = []
    for _ in range(starts):
        s = least_squares(residual, rng.normal(size=k * len(pairs)), args=(k, k, comb, pairs), max_nfev=steps)
        runs.append((s.cost, words(matrices(s.x, k, k, pairs)), abs(s.x).max()))
    runs.sort()
    print('  n = k = %d: lowest costs' % k, ', '.join('%.2e' % r[0] for r in runs[:5]), '| at the lowest: largest word trace %.2g, largest entry %.2g' % runs[0][1:], flush=True)

print('2. All jointly nilpotent spaces at once (Iwasawa): for which unit vectors i is i(x)R^k in the non-compact part of n_max?')


def sheet_space(n, k):
    """Dimension of the space of allowed i, and largest deviation of N from i^(phi + m_phi) for the first allowed i."""
    unit = np.eye(n + k)
    e = [unit[a] + unit[n + a] for a in range(k)]
    f = [unit[a] - unit[n + a] for a in range(k)]
    eta = np.diag([1.] * n + [-1.] * k)
    wedge = lambda u, v: (np.outer(u, v) - np.outer(v, u)) @ eta
    basis = [wedge(e[a], v[b]) for a, b in combinations(range(k), 2) for v in (e, f)]
    basis += [wedge(e[a], unit[s]) for a in range(k) for s in range(k, n)]
    if not basis:
        return 0, 0.
    P = np.array([N[:n, n:].ravel() for N in basis]).T
    assert np.linalg.matrix_rank(P) == len(basis)
    rest = np.eye(n * k) - P @ np.linalg.pinv(P)
    rows = np.vstack([rest @ np.array([np.outer(unit[p, :n], unit[a, :k]).ravel() for p in range(n)]).T for a in range(k)])
    sing, V = np.linalg.svd(rows)[1:]
    allowed = V[np.sum(sing > 1e-9):]
    worst = 0
    for i in allowed[:1]:
        for a in range(k):
            c = np.linalg.pinv(P) @ np.outer(i, unit[a, :k]).ravel()
            N = sum(x * M for x, M in zip(c, basis))
            worst = max(worst, abs(N - wedge(e[a], np.append(i, np.zeros(k)))).max())
    return len(allowed), worst


for k in range(1, 7):
    found = [sheet_space(n, k) for n in range(k, k + 5)]
    assert [x[0] for x in found] == list(range(5))
    print('  k = %d, n = k..k+4: dimension of allowed i' % k, [x[0] for x in found], 'error of the form %.0e' % max(x[1] for x in found))
print('3. Explicit torus: k = 2, two sheets, Wilson lines A, shift gamma_a of sheet 1 by one lattice unit')


def generators(sheets, k):
    """Lattice basis: sheets, momenta, windings; form diag(1), hyperbolic planes."""
    dim = sheets + 2 * k
    def wilson(I, a):
        N = np.zeros((dim, dim))
        N[I, sheets + k + a], N[sheets + a, I] = 1, -1
        return N
    def bfield(a, b):
        N = np.zeros((dim, dim))
        N[sheets + a, sheets + k + b], N[sheets + b, sheets + k + a] = 1, -1
        return N
    return wilson, bfield


def frame(A, b, radii):
    """Vielbein with rows: sheets, k left partners, k right directions."""
    s, k = A.shape
    wilson, bfield = generators(s, k)
    U = expm(sum(A[I, a] * wilson(I, a) for I in range(s) for a in range(k)) + b * bfield(0, 1))
    scale = np.diag(np.concatenate([np.ones(s), 1 / radii, radii]))
    mix = np.eye(s + 2 * k)
    h = np.eye(k) / np.sqrt(2)
    mix[s:, s:] = np.block([[h, h], [h, -h]])
    return mix @ scale @ U


A = np.array([[.31, .17], [.23, -.41]])
wilson, _ = generators(2, 2)
for radii in ([10, 10], [100, 100], [10, 1000]):
    radii = np.array(radii, float)
    E, logs = frame(A, .2, radii), []
    for a in range(2):
        gamma = np.round(expm(wilson(0, a)) * 2) / 2
        g = E @ np.linalg.inv(gamma) @ np.linalg.inv(E)
        shifted = A.copy()
        shifted[0, a] -= 1
        end = frame(shifted, .2, radii) @ np.linalg.inv(E)
        miss = np.linalg.norm(logm(g @ np.linalg.inv(end)))
        L = logm(g).real
        N = L / L[0, 4 + a]
        want = np.zeros((6, 6))
        want[0, 4 + a] = want[4 + a, 0] = 1
        want[0, 2 + a], want[2 + a, 0] = N[0, 2 + a], -N[0, 2 + a]
        logs.append(N)
        print('  radii %5d %5d, direction %d: step %.1e, end of path misses the closed point by %.1e of the step, error of i^(a + m_a) %.1e'
              % (*radii, a + 1, np.linalg.norm(L) / 2, miss / np.linalg.norm(L) * 2, abs(N - want).max()))
    print('     normalised commutator %.2f (never 0: exactly closed abelian loops are impossible)' % np.linalg.norm(logs[0] @ logs[1] - logs[1] @ logs[0]))

print('4. Sums of root systems: sum over roots of (Q.x)^6 = c (x^2)^3')
e8 = [np.array(v) for v in product((-1, 0, 1), repeat=8) if np.dot(v, v) == 2]
e8 += [np.array(v) / 2 for v in product((-1, 1), repeat=8) if np.prod(v) == 1]
rng = np.random.default_rng(2)
values = [sum((q @ x)**6 for q in e8) / (x @ x)**3 for x in rng.normal(size=(5, 8))]
print('  E8: c = %.4f to %.4f; A1: c = %.1f. A1 + E8 passes only if the densities differ by 15/8' % (min(values), max(values), 2 * 2**3))
print('time %.0f s' % (time.time() - start))
