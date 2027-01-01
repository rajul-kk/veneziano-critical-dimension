"""Marginal case L3 = L1+L2 in D >= 5: python -X utf8 formal_solvability.py quad D

h_ij = W_ikjl x^k x^l (W a Weyl-type tensor) is the regular L=2 TT mode in flat R^D. If the second-order Ricci-flat equation
has a polynomial solution, no r^4 log r appears, so the cubic overlap with the L=4 mode vanishes.
"""
import itertools
import sys
import numpy as np
from vertex_s3 import curvature                       # argv[1]='quad' selects the two-generator ring

D = int(sys.argv[2]); rng = np.random.default_rng(2); I = np.eye(D)


def weyl():
    a = rng.normal(size=(D,) * 4)
    a = a - a.transpose(1, 0, 2, 3); a = a - a.transpose(0, 1, 3, 2); a = a + a.transpose(2, 3, 0, 1)
    a = a - (a + a.transpose(0, 2, 3, 1) + a.transpose(0, 3, 1, 2)) / 3
    r = np.einsum('kikj->ij', a); s = np.trace(r); P = (r - s * I / (2 * (D - 1))) / (D - 2)
    kn = np.einsum('ik,jl->ijkl', P, I) + np.einsum('ik,jl->ijkl', I, P) - np.einsum('il,jk->ijkl', P, I) - np.einsum('il,jk->ijkl', I, P)
    return a - kn


x = rng.normal(size=(60, D)); n = len(x)
G, d, dd = (np.zeros((4, n) + (D,) * k, complex) for k in (2, 3, 4)); G[0] = I
for m in (1, 2):
    W = weyl(); K = np.einsum('ikjl->ijkl', W); K = K + K.transpose(0, 1, 3, 2)
    G[m] = np.einsum('ijkl,pk,pl->pij', K, x, x) / 2; d[m] = np.einsum('ijkl,pl->pkij', K, x); dd[m] = np.einsum('ijkl->klij', K)
Ric = curvature(G, d, dd, np.zeros((D,) * 3))[0]
print(f"D={D}: linear modes Ricci-flat to {max(abs(Ric[1]).max(), abs(Ric[2]).max()):.0e}, second-order source size {abs(Ric[3]).max():.1f}")
exps = [e for e in itertools.product(range(5), repeat=D) if sum(e) == 4]
hess = np.zeros((len(exps), n, D, D))                # second derivatives of the quartic monomials
for a, e in enumerate(exps):
    for k in range(D):
        for l in range(D):
            f = list(e); c = f[k]; f[k] -= 1
            if c:
                c *= f[l]; f[l] -= 1
                if c:
                    hess[a, :, k, l] = c * np.prod(x ** np.array(f), 1)
cols = []
for i, j in itertools.combinations_with_replacement(range(D), 2):
    E = np.zeros((D, D)); E[i, j] = E[j, i] = 1
    t = np.einsum('apki,jk->apij', hess, E)
    cols.append((t + t.transpose(0, 1, 3, 2) - np.einsum('apkk,ij->apij', hess, E) - np.trace(E) * hess).reshape(len(exps), -1) / 2)
A = np.concatenate(cols).T
for name, S in (("Einstein source", Ric[3].real), ("control: source violating Bianchi", Ric[3].real * (1 + I))):
    sol, *_ = np.linalg.lstsq(A, -S.ravel(), rcond=1e-10)
    print(f"   {name}: relative residual of a quartic polynomial solution {np.linalg.norm(A @ sol + S.ravel()) / np.linalg.norm(S):.1e}")
