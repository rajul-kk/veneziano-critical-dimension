"""Checks behind Proposition 49: the residue kernel of the satellite term on three-particle states has zero diagonal and both signs. Usage: satpos.py [seed]"""
import sys

import numpy as np

rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
SPACE = 5
DIM = SPACE + 3
g = np.array([1.0] + [-1.0] * (DIM - 1))
X = np.zeros(DIM, complex)
X[-2:] = 0.5 ** 0.5, 1j * 0.5 ** 0.5


def dot(a, b):
    return (a * g * b).sum()


def tree(p, e):
    """Colour-ordered Yang-Mills tree by Berends-Giele recursion; polarisations X, X* in two extra dimensions are scalars."""
    n = len(p)
    J = {(i, i + 1): e[i].astype(complex) for i in range(n - 1)}
    K = lambda i, j: sum(p[i:j])
    for L in range(2, n):
        for i in range(n - L):
            j, c = i + L, 0
            for k in range(i + 1, j):
                P, A, Q, B = K(i, k), J[i, k], K(k, j), J[k, j]
                c = c + 2 * dot(Q, A) * B - 2 * dot(P, B) * A + dot(A, B) * (P - Q)
                for l in range(k + 1, j):
                    A, B, C = J[i, k], J[k, l], J[l, j]
                    c = c + 2 * dot(A, C) * B - dot(A, B) * C - dot(B, C) * A
            J[i, j] = c if L == n - 1 else c / dot(K(i, j), K(i, j))
    return dot(J[0, n - 1], e[-1])


def state():
    """Three massless momenta at rest with total energy 1."""
    v = rng.normal(size=(3, SPACE))
    v -= v.mean(0)
    v /= np.linalg.norm(v, axis=1).sum()
    return [np.concatenate([[np.linalg.norm(w)], w, [0, 0]]) for w in v]


def kernel(L, R):
    """s34 s61 s234 s345 A6(X X X X* X* X*) with legs 6, 5, 4 the conjugates of the state R."""
    p = [*L] + [-q for q in R[::-1]]
    s = lambda *I: dot(sum(p[i - 1] for i in I), sum(p[i - 1] for i in I))
    return tree(p, [X] * 3 + [X.conj()] * 3) * s(3, 4) * s(6, 1) * s(2, 3, 4) * s(3, 4, 5)


if __name__ == "__main__":
    A, B, C = [[state() for _ in range(45)] for _ in range(3)]
    mat = lambda U, V: np.array([[kernel(a, b) for b in V] for a in U])
    KCB = mat(C, B)
    sv = np.linalg.svd(KCB)[1]
    rank = int((sv > 1e-9 * sv[0]).sum())
    M = mat(A, B) @ np.linalg.pinv(KCB, rcond=1e-9) @ mat(C, A)
    w = np.linalg.eigvalsh((M + M.conj().T) / 2)
    top = abs(w).max()
    assert rank < 45 and abs(M - M.conj().T).max() < 1e-9 * top
    print("rank", rank, "| largest diagonal entry / top eigenvalue %.0e" % (abs(np.diag(M)).max() / top),
          "| eigenvalues > 0:", int((w > 1e-8 * top).sum()), " < 0:", int((w < -1e-8 * top).sum()))
