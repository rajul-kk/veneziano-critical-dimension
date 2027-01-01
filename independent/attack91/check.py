"""Checks for the attack on Theorem SS of RANK.md: cusp shifts, x^2 | sum w (q.x)^6 for root systems, counterexamples. Usage: python -B -X utf8 check.py (under a minute)"""
from itertools import combinations, product
from math import comb
import numpy as np

rng = np.random.default_rng(1)

# 1. Step 3 of SS at a generic point of the cusp (Wilson lines and B-field on), L = U^2 + A2: size and direction of the shift
k, m = 2, 2
root = np.array([[2 ** .5, 0], [-.5 ** .5, 1.5 ** .5]])            # A2 basis vectors
A, b, shape = rng.normal(size=(k, m)), rng.normal(), np.linalg.cholesky(np.array([[1, .3], [.3, 2]]))
print('1. eps, sinh(distance)/eps, angle to i(x)R^k, (KK mass)/(largest W mass)')
for eps in (.1, .01, .001):
    e = eps * shape                                                # Lambda, right part = left part = e/sqrt 2
    dual = np.linalg.inv(e).T
    B = b * np.array([[0, 1], [-1, 0]])
    light = np.hstack([e, np.zeros((k, m)), e]) / 2 ** .5
    f = np.hstack([dual, np.zeros((k, m)), -dual]) / 2 ** .5 + np.hstack([0 * e, -A, 0 * e]) - (A @ A.T / 2 + B) @ light
    q = np.hstack([np.zeros((m, k)), root, np.zeros((m, k))]) + root @ A.T @ light
    eta = np.diag([1.] * (k + m) + [-1.] * k)
    basis = np.vstack([light, f, q])
    gram = basis @ eta @ basis.T
    assert np.allclose(gram, np.round(gram), atol=1e-6)
    N = (np.outer(light[0], q[0]) - np.outer(q[0], light[0])) @ eta
    g = np.eye(2 * k + m) + N + N @ N / 2
    integral = basis @ g.T @ np.linalg.inv(basis)
    assert np.allclose(integral, np.round(integral), atol=1e-4)
    step = g[:k + m, k + m:]                                       # non-compact part of the shift
    target = np.outer(q[0][:k + m], light[0][k + m:])
    cosine = abs(np.sum(step * target)) / np.linalg.norm(step) / np.linalg.norm(target)
    lengths = [np.linalg.norm(np.array(v) @ light[:, k + m:]) for v in product(range(-2, 3), repeat=2) if any(v)]
    print('  ', eps, round(np.linalg.norm(step) / eps, 4), f'{np.arccos(min(1, cosine)):.1e}', round(min(lengths) / np.linalg.norm(light[:, k + m:].sum(0) * 2 ** -.5), 3))

# 2. Weyl-invariant weights >= 0 with x^2 | sum w_q (q.x)^6
def vectors(n, size):
    out = []
    for s in combinations(range(n), size):
        for signs in product((1, -1), repeat=size - 1):
            v = np.zeros(n)
            v[list(s)] = (1,) + signs
            out.append(v)
    return np.array(out)                                           # one of each pair q, -q

def null_points(n, count=12):
    x = rng.normal(size=(count, n)) + 1j * rng.normal(size=(count, n))
    y = rng.normal(size=(count, n)) + 0j                           # choose t with (x + t y)^2 = 0
    c = [np.sum(u * v, 1) for u, v in ((y, y), (x, y), (x, x))]
    x = x + ((-c[1] + np.sqrt(c[1] ** 2 - c[0] * c[2])) / c[0])[:, None] * y
    return x / np.linalg.norm(x, axis=1)[:, None]

def sixth(orbit, x):
    return ((x @ orbit.T) ** 6).sum(1)

def solve(orbits, n):
    """ray of weights with x^2 | P, or None"""
    M = np.array([sixth(o, null_points_n) / len(o) for o in orbits]).T
    M = np.vstack([M.real, M.imag])
    s, v = np.linalg.svd(M)[1:]
    if s[-1] > 1e-9 * np.abs(M).max() + 1e-13:
        return None
    w = v[-1] / v[-1][np.abs(v[-1]).argmax()]
    return w if w.min() > -1e-9 else None

def isotropic(orbits, w, n):
    x = rng.normal(size=(6, n))
    P = sum(c * sixth(o, x) / len(o) for c, o in zip(w, orbits)) / np.sum(x * x, 1) ** 3
    return np.ptp(P) < 1e-9 * abs(P).max()

half = np.array([(1,) + s for s in product((1, -1), repeat=7) if np.prod(s) == 1]) / 2
e8 = np.vstack([vectors(8, 2), half])
def slice_of(roots, normals):
    r = roots[np.all(np.abs(roots @ np.array(normals).T) < 1e-9, 1)]
    basis = np.linalg.svd(r)[2][:np.linalg.matrix_rank(r)]
    return r @ basis.T
types = {'E8': [e8], 'E7': [slice_of(e8, [e8[0]])], 'E6': [slice_of(e8, [e8[0], next(r for r in e8 if abs(abs(r @ e8[0]) - 1) < 1e-9)])]}
types['F4'] = [vectors(4, 2), np.vstack([vectors(4, 1), vectors(4, 4) / 2])]
hexagon = lambda t: np.array([[np.cos(t + j * np.pi / 3), np.sin(t + j * np.pi / 3)] for j in range(3)])
types['G2'] = [hexagon(0), 3 ** .5 * hexagon(np.pi / 6)]
for n in range(2, 27):
    types[f'A{n}'] = [slice_of(np.array([np.eye(n + 1)[i] - np.eye(n + 1)[j] for i, j in combinations(range(n + 1), 2)]), [np.ones(n + 1)])]
    types[f'D{n}'] = [vectors(n, 2)]
    types[f'BC{n}'] = [vectors(n, 1), vectors(n, 2)]
ok, iso = [], ['A1']
for name, orbits in types.items():
    n = orbits[0].shape[1]
    null_points_n = null_points(n)
    w = solve(orbits, n)
    if w is not None:
        ok.append(name)
        if isotropic(orbits, w, n):
            iso.append(name)
print('2. irreducible, x^2 | P for some weights >= 0:', ok)
print('   of these P = c (x^2)^3, so allowed as one of two summands:', iso)
assert all(int(t[2:]) <= 16 for t in ok if t.startswith('BC')) and 'D16' in ok and 'BC16' in ok
assert not any(t[0] == 'A' for t in ok) and set(iso) <= {'A1', 'E8', 'F4', 'G2', 'BC2', 'D2'}

# 3. Charges without reflections: no bound
for n in (17, 20, 24, 28):
    lone = -((n - 2) * (n - 31) // 2 + 30)                         # weight of +-e_i; triples +-e_i+-e_j+-e_k have weight 1
    P = sixth(vectors(n, 3), x := null_points(n)) / 4 + lone * sixth(vectors(n, 1), x)
    assert lone >= 0 and np.abs(P).max() < 1e-9 * sixth(vectors(n, 3), np.abs(x)).max()
    print(f'3. rank {n}: unit vectors with weight {lone} and triples with weight 1 pass')
for n in range(17, 400):                                           # some orbit size always gives the needed negative sign
    assert min(comb(n - 1, s - 1) - 15 * comb(n - 2, s - 2) + 30 * comb(n - 3, s - 3) for s in range(3, n + 1)) < 0
print('   a similar pair of orbits exists for every rank from 17 to 399')

# 4. Leech minimal vectors (norm 4), rank 24
residues = {i * i % 23 for i in range(1, 23)}
row = np.array([int(i in residues) for i in range(23)])  # quadratic-residue code
span = np.array([np.roll(row, s) for s in range(23)])
span = np.hstack([span, span.sum(1, keepdims=True) % 2])
gens = []
for v in span:                                                     # row reduce over F2
    for u in gens:
        v = (v + u) % 2 if v[np.argmax(u)] else v
    if v.any():
        gens.append(v)
code = np.array(list(product((0, 1), repeat=len(gens)))) @ np.array(gens) % 2
octads = code[code.sum(1) == 8]
assert len(code) == 4096 and len(octads) == 759
even = np.array([s for s in product((1, -1), repeat=8) if np.prod(s) == 1])
def leech():
    for o in octads:
        v = np.zeros((128, 24)); v[:, o == 1] = 2 * even; yield v
    signs = 1 - 2 * code
    for j in range(24):
        v = signs.astype(float); v[:, j] *= -3; yield v
    v = vectors(24, 2) * 4
    yield np.vstack([v, -v])
x = rng.normal(size=(5, 24))
count, P = 0, 0
for v in leech():
    count, P = count + len(v), P + sixth(v / 8 ** .5, x)
ratio = P / np.sum(x * x, 1) ** 3
assert count == 196560 and np.ptp(ratio) < 1e-9 * ratio.max()
print('4. Leech: 196560 vectors of norm 4, sum (q.x)^6 = c (x^2)^3 with c =', round(ratio[0], 3), '- passes at rank 24')
u = next(leech())[0] / 8 ** .5
products = {round(float(u @ y)) for j in range(24) for y in (1 - 2 * code) * np.where(np.arange(24) == j, -3, 1) / 8 ** .5}
assert any(p % 2 for p in products)                                # 2 (u.y)/(u.u) = p/2 is not an integer
print('   but the reflection in such a vector does not preserve the lattice, so it cannot be a W boson')
