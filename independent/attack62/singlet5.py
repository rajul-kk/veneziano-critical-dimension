"""2 -> 3 gluon element at order g^3 between colour singlets, SU(2), nine k=2 modes; exact evolution against -i pi [W1,Gamma2]: python singlet5.py"""
import itertools, sys
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import expm_multiply
from math import pi, sqrt

NQ = int(sys.argv[1]) if len(sys.argv) > 1 else 8
def build(N):
    st = [s for n in range(N + 1) for s in itertools.combinations_with_replacement(range(9), n)]
    ix = {s: i for i, s in enumerate(st)}
    return st, ix
def ann(st, ix, m):
    r, c, v = [], [], []
    for i, s in enumerate(st):
        n = s.count(m)
        if n: t = list(s); t.remove(m); r.append(ix[tuple(t)]); c.append(i); v.append(sqrt(n))
    return sp.csr_matrix((v, (r, c)), shape=(len(st),) * 2)
st, ix = build(NQ); a = [ann(st, ix, m) for m in range(9)]; n = np.array([len(s) for s in st]); E = 2 * n
x = [(q + q.T) / 2 for q in a]                                    # omega = 2: x = (a + a^+)/sqrt(2 omega)
eps = np.zeros((3, 3, 3))
for i, j, k in itertools.permutations(range(3)): eps[i, j, k] = np.linalg.det(np.eye(3)[[i, j, k]])
X = [[x[3 * i + c] for c in range(3)] for i in range(3)]
cof = [[None] * 3 for _ in range(3)]
for i in range(3):
    for c in range(3):
        i1, i2, c1, c2 = (i + 1) % 3, (i + 2) % 3, (c + 1) % 3, (c + 2) % 3
        cof[i][c] = X[i1][c1] @ X[i2][c2] - X[i1][c2] @ X[i2][c1]
det = sum(X[0][c] @ cof[0][c] for c in range(3))
V1 = 6 * det; V2 = sum(q @ q for r in cof for q in r) / 2           # H = p^2/2 + sum (2X + g cof X)^2 / 2
V1, V2 = V1.tocsr(), V2.tocsr()
e0 = np.zeros(len(st)); e0[0] = 1
two = sum(q.T @ (q.T @ e0) for q in a); two /= np.linalg.norm(two)
three = sum(np.linalg.det(np.eye(3)[list(p)]) * (a[p[0]].T @ (a[3 + p[1]].T @ (a[6 + p[2]].T @ e0))) for p in itertools.permutations(range(3))); three /= np.linalg.norm(three)
ad = [q.T for q in a]
print("states:", len(st), "| <2|3> singlets normalised; colour + spin singlets")
def S(g, v):
    ph = np.exp(1j * pi * E / 2)
    return ph * expm_multiply(-1j * pi * (sp.diags(E.astype(float)) + g * V1 + g * g * V2), ph * v)
f = {g: three @ S(g, two.astype(complex)) for g in (.04, -.04, .02, -.02)}
odd = {g: (f[g] - f[-g]) / 2 / g ** 3 for g in (.04, .02)}
exact = (4 * odd[.02] - odd[.04]) / 3
# operator prediction; Gamma2 = on-shell second order (vacuum part drops from the commutator)
co = lambda M, fn: (lambda C: sp.csr_matrix((C.data * fn(E[C.row] - E[C.col]), (C.row, C.col)), shape=C.shape))(M.tocoo())
U1 = co(V1, lambda d: np.where(d == 0, 0, -1 / np.where(d == 0, 1, d)))
W1 = co(V1, lambda d: np.where(d == 0, 0, -(-1.) ** (d // 2) / np.where(d == 0, 1, d)))
G2 = co(V2 + (V1 @ U1 - U1 @ V1) / 2, lambda d: 1. * (d == 0))
full = -1j * pi * (three @ (W1 @ (G2 @ two)) - three @ (G2 @ (W1 @ two)))
print("order g'^3 <3|S|2>, exact evolution:", np.round(exact, 6), " -i pi <3|[W1,Gamma2]|2> (full operators):", np.round(full, 6))
# tree part only: Gamma2 normal ordered (2->2 part), W1 = 1->2 part plus 0->3 with one contraction
N2 = np.where(n <= 2)[0]
P2 = [i for i in range(len(st)) if n[i] == 2]
vac = e0 @ (G2 @ e0); one = a[0] @ (G2 @ (ad[0] @ e0)); one = one[0] - vac
print("one-body part of Gamma2 on a k=2 gluon (normal ordering of H, one-loop piece):", one)
Nop = sp.diags(n.astype(float)); G2n = G2 - vac * sp.identity(len(st)) - one * Nop
# connected tree element: classical polynomials with a single contraction
import sympy as sy
A = sy.symbols('a0:9'); Bb = sy.symbols('b0:9')
Xs = sy.Matrix(3, 3, [(p + q) / 2 for p, q in zip(A, Bb)])
Pl = lambda e: sy.Poly(sy.expand(e), *A, *Bb); dE = lambda m: 2 * (sum(m[9:]) - sum(m[:9]))
v3 = Pl(6 * Xs.det()); v4 = Pl(sum(c ** 2 for c in Xs.adjugate()) / 2)
u1 = sy.Poly({m: -c / dE(m) for m, c in v3.terms()}, *A, *Bb)
w1 = sy.Poly({m: -(-1) ** (dE(m) // 2) * c / dE(m) for m, c in v3.terms()}, *A, *Bb)
com = lambda p, q: sum((p.diff(A[i]) * q.diff(Bb[i]) - p.diff(Bb[i]) * q.diff(A[i]) for i in range(9)), Pl(0))
g2 = sy.Poly({m: c for m, c in (v4 + com(v3, u1) * sy.Rational(1, 2)).terms() if dE(m) == 0}, *A, *Bb)
s3 = com(w1, g2); tree = 0
for m, c in s3.terms():
    if sum(m[:9]) == 2:
        v = two
        for i in range(9):
            for _ in range(m[i]): v = a[i] @ v
        for i in range(9):
            for _ in range(m[9 + i]): v = ad[i] @ v
        tree += float(c) * (three @ v)
print("tree part, -i pi <3 singlet|[W1,Gamma2]_tree|2 singlet>:", -1j * pi * tree)
