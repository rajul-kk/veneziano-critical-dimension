"""Checks for Theorem 39 (two insertion relations with unknown coefficients force monodromy). Usage: python monodromy.py"""
import itertools
import numpy as np
import sympy as sp
rng = np.random.default_rng(3)

def kinematics(n, fixed):
    """Dimension of the solution space of masslessness plus the given vanishing channels, and a map to s_ij."""
    pairs = list(itertools.combinations(range(1, n + 1), 2))
    rows = [[int(i in q) for q in pairs] for i in range(1, n + 1)] + [[int(set(q) <= set(I)) for q in pairs] for I in fixed]
    u, w, vt = np.linalg.svd(np.array(rows, float)); r = int((w > 1e-9).sum())
    return pairs, vt[r:]

def spans(n, fixed, wanted):
    """Rank of the wanted s_ij as functions on that space."""
    pairs, N = kinematics(n, fixed)
    return np.linalg.matrix_rank(N[:, [pairs.index(tuple(sorted(q))) for q in wanted]], tol=1e-9), len(N)

def pentagon():
    """At six points the five channels leave s_12, ..., s_16 free up to their sum; without them the s_j,j+1 are free too."""
    ring = [2, 3, 4, 5, 6]; adj = [(ring[i], ring[(i + 1) % 5]) for i in range(5)]
    spokes = [(1, j) for j in ring]
    assert spans(6, [(1, *q) for q in adj], spokes) == (4, 4)
    assert spans(6, [], spokes + adj) == (9, 9)
    print("six points: s_1j free (4 of them) on the pentagon locus; s_1j and s_j,j+1 together are 9 free variables")

def closure(phi):
    """Largest failure of the recursion r_{k+1} = -(phi(b) r_{k-1} + phi(-a-b) r_k)/phi(a) to close after five steps."""
    a = rng.uniform(-.6, .6, 5) ; a[4] = -a[:4].sum()
    r0, r1 = np.array([1., 0]), np.array([0, phi(a[0])]); r = [r0, r1]
    for k in range(5):
        x, y = a[k], a[(k + 1) % 5]
        r.append(-(phi(y) * r[-2] + phi(-x - y) * r[-1]) / phi(x))
    return max(abs(r[5] - r0).max(), abs(r[6] - r1).max())

def functional():
    """Closure holds for sin, sinh and x, and fails for other odd functions."""
    for f in (np.sin, np.sinh, lambda x: x, lambda x: np.sin(1.7 * x)):
        assert max(closure(f) for _ in range(20)) < 1e-9
    for f in (np.tan, np.tanh, lambda x: x - x**3 / 6, lambda x: np.sin(x) + 1e-3 * x**5):
        assert max(closure(f) for _ in range(20)) > 1e-5
    print("closure after five steps: holds for sin, sinh, x; fails for tan, tanh, x - x^3/6, sin + 0.001 x^5")

def series(N=9):
    """Order by order, phi = x + c2 x^2 + ... is fixed by c3."""
    x, y, z = sp.symbols('x y z'); c = sp.symbols(f'c2:{N+1}'); e = sp.Symbol('e')
    phi = lambda v: v + sum(k * v**(i + 2) for i, k in enumerate(c))
    psi = lambda v: -phi(-v)
    expr = psi(x+y) * psi(y+z) - phi(x) * phi(z) - phi(y) * phi(x+y+z)
    P = sp.Poly(sp.expand(expr), x, y, z); sol = {}
    for d in range(3, N + 2):
        eqs = [sp.expand(k.subs(sol)) for m, k in P.terms() if sum(m) == d]
        new = [q for q in c[:d-1] if q not in sol and any(k.has(q) for k in eqs) and q != c[1]]
        got = sp.solve([k for k in eqs if k != 0], new, dict=True) if new else [{}]
        assert len(got) == 1; sol.update(got[0])
    c3 = c[1]
    assert all(sol[c[k-2]] == 0 for k in range(2, N + 1, 2))
    assert sol[c[3]] == sp.Rational(36, 120) * c3**2 and sol[c[5]] == sp.Rational(216, 5040) * c3**3
    print(f"series to x^{N}: even terms vanish and all odd ones are those of sin(kx)/k with c3 = -k^2/6")

def all_n():
    """The recursion with phi = sin gives r_k = phases, i.e. the monodromy relations, for every n."""
    for n in range(4, 10):
        a = rng.uniform(-1, 1, n - 1); a[-1] = -a[:-1].sum()
        th = np.concatenate([[0], np.cumsum(a)[:-1]]); r = np.exp(1j * th)
        for k in range(n - 1):
            x, y = a[k], a[(k + 1) % (n - 1)]
            assert abs(np.sin(y) * r[k] + np.sin(-x-y) * r[(k+1) % (n-1)] + np.sin(x) * r[(k+2) % (n-1)]) < 1e-12
    print("n = 4..9: phases solve every three-term relation, cyclically")

if __name__ == "__main__":
    pentagon(); functional(); series(); all_n(); print("pass")
