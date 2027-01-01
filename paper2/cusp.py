"""Checks of the averaged equation: for null u the shift u^n_m equals u^e'_m on F(u,u,u,u), to second order, and the loop of one charge has source (p.u)^6. Usage: python cusp.py"""
import numpy as np
import sympy as sp

rng = np.random.default_rng(1)
for k in range(1, 7):
    N = 5
    n = N + 2 * k                                  # K, then e_m (norm +1), then e'_m (norm -1)
    eta = np.diag([1.] * (N + k) + [-1.] * k)
    unit = np.eye(n)
    wedge = lambda a, b: np.outer(a, eta @ b) - np.outer(b, eta @ a)
    a, b = rng.normal(size=(2, N))
    b -= a * (a @ b) / (a @ a)
    u = np.zeros(n, complex)
    u[:N] = a / np.linalg.norm(a) + 1j * b / np.linalg.norm(b)
    assert abs(u @ eta @ u) < 1e-12
    for m in range(k):
        e, h = unit[N + m], unit[N + k + m]
        E, X, J = wedge(u, e + h), wedge(u, h), wedge(u, e)
        assert np.allclose(E, X + J) and np.allclose(E @ J, J @ E) and np.allclose(J @ u, 0)
        for m2 in range(k):                        # the nilpotent algebra of one cusp
            E2 = wedge(u, unit[N + m2] + unit[N + k + m2])
            assert np.allclose(E @ E2, E2 @ E)
print('null u: X = E - J, [E, J] = 0, J u = 0 for k = 1 to 6')

r, k = sp.symbols('r k', positive=True)
A = r ** (2 - k)
assert sp.simplify(sp.diff(A, r, 2) + (k - 1) / r * sp.diff(A, r)) == 0
print('the loop r^(2-k) is harmonic in the k scalars')

x = sp.symbols('x1:5')
p = lambda j: sum(v ** j for v in x)
long_ = sum((x[i] + s * x[j]) ** 6 for i in range(4) for j in range(i) for s in (1, -1))
short = p(6) + sum(((x[0] + a * x[1] + b * x[2] + c * x[3]) / 2) ** 6 for a in (1, -1) for b in (1, -1) for c in (1, -1))
assert sp.expand(long_ + 8 * short - 15 * p(2) ** 3) == 0
y, z = sp.symbols('y z')
h = sp.sqrt(3) / 2
sh = y ** 6 + (y / 2 + h * z) ** 6 + (y / 2 - h * z) ** 6
lo = 27 * (z ** 6 + (h * y + z / 2) ** 6 + (h * y - z / 2) ** 6)
q = sp.symbols('q')
sol = sp.solve(sp.Poly(sp.expand(sh * q + lo - sp.Symbol('c') * (y ** 2 + z ** 2) ** 3), y, z).coeffs(), dict=True)
print('F4: long + 8 short = 15 (x^2)^3;  G2: short/long weight', sol)
assert sol[0][q] == 27
