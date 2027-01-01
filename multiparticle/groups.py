"""Colour step of Theorem 56: T.T = Casimir(rep)/2 - C_A, in units C_A = 1, on the non-singlet part of Sym^2(adjoint) takes both signs for rank >= 2, and vanishes on Lambda^2 outside the adjoint. Usage: groups.py"""
import itertools
import numpy as np
from scipy.linalg import null_space


def unit(n, i, j):
    e = np.zeros((n, n), complex)
    e[i, j] = 1
    return e


def so(n):
    return [unit(n, i, j) - unit(n, j, i) for i, j in itertools.combinations(range(n), 2)]


def su(n):
    off = [f * (unit(n, i, j) + s * unit(n, j, i)) for i, j in itertools.combinations(range(n), 2) for f, s in ((1, -1), (1j, 1))]
    return off + [1j * (unit(n, i, i) - unit(n, i + 1, i + 1)) for i in range(n - 1)]


def g2():
    """so(7) elements that preserve the octonion three-form."""
    phi = np.zeros((7,) * 3)
    for a, b, c in [(0, 1, 2), (0, 3, 4), (0, 6, 5), (1, 3, 5), (1, 4, 6), (2, 3, 6), (2, 5, 4)]:
        for p in itertools.permutations(range(3)):
            phi[tuple((a, b, c)[i] for i in p)] = np.linalg.det(np.eye(3)[list(p)])
    basis = np.array(so(7)).real
    act = [(np.einsum("ia,ajk", X, phi) + np.einsum("ja,iak", X, phi) + np.einsum("ka,ija", X, phi)).ravel() for X in basis]
    return list(np.einsum("ax,aij->xij", null_space(np.array(act).T), basis))


def eigenvalues(gens):
    T = np.array([np.concatenate([g.real.ravel(), g.imag.ravel()]) for g in gens])
    q = np.linalg.qr(T.T)[0].T
    n = gens[0].shape[0]
    X = q[:, : n * n].reshape(-1, n, n) + 1j * q[:, n * n :].reshape(-1, n, n)
    d = len(X)
    com = np.einsum("aij,bjk->abik", X, X)
    com = com - com.transpose(1, 0, 2, 3)
    f = np.einsum("abij,cij->abc", com, X.conj()).real
    f /= np.sqrt(np.einsum("abc,abc", f, f) / d)
    op = -np.einsum("abc,ade->bdce", f, f).reshape(d * d, d * d)
    op = -op if np.vdot(np.eye(d).ravel(), op @ np.eye(d).ravel()) > 0 else op
    swap = np.eye(d * d).reshape(d, d, d, d).transpose(1, 0, 2, 3).reshape(d * d, d * d)
    out = []
    for sign in (1, -1):
        w, v = np.linalg.eigh((np.eye(d * d) + sign * swap) / 2)
        p = v[:, w > 0.5]
        x = np.round(np.linalg.eigvalsh(p.T @ op @ p), 6) + 0.0
        out.append({float(k): int(n) for k, n in zip(*np.unique(x, return_counts=True))})
    return d, out


for name, gens in [("SU(2)", su(2)), ("SU(3)", su(3)), ("SU(4)", su(4)), ("SO(5)", so(5)), ("SO(7)", so(7)), ("SO(8)", so(8)), ("G2", g2())]:
    d, (sym, anti) = eigenvalues(gens)
    print(f"{name}: dim {d}, Sym^2 {{T.T: dimension}} {sym}, Lambda^2 {anti}")
