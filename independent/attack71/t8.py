"""Forward t8F^4 for random polarisations is a constant times (p.k)^2 |e1|^2 |e2|^2, so step 4 of Theorem Y covers all of them. Usage: python -B -X utf8 t8.py"""
import numpy as np
rng = np.random.default_rng(1)
eta = np.diag([-1.] + [1.] * 9)


def null():
    v = rng.normal(size=9)
    return np.concatenate([[np.linalg.norm(v)], v])


def pol(k):
    """Complex transverse polarisation in a temporal gauge."""
    e = rng.normal(size=9) + 1j * rng.normal(size=9)
    n = k[1:] / k[0]
    return np.concatenate([[0], e - n * (n @ e)])


def F(k, e):
    return (np.outer(k, e) - np.outer(e, k)) @ eta


def t8(f):
    T = lambda *i: np.trace(np.linalg.multi_dot([f[j] for j in i]))
    return 8 * (T(0, 1, 2, 3) + T(0, 2, 1, 3) + T(0, 1, 3, 2)) - 2 * (T(0, 1) * T(2, 3) + T(0, 2) * T(1, 3) + T(0, 3) * T(1, 2))


for _ in range(5):
    p, k = null(), null()
    e, f = pol(p), pol(k)
    v = t8([F(p, e), F(k, f), F(-k, f.conj()), F(-p, e.conj())])
    print('t8F4 / ((p.k)^2 |e|^2 |f|^2) = %.10f %+.0ei' % ((v / ((p @ eta @ k) ** 2 * np.vdot(e, e) * np.vdot(f, f))).real, v.imag))
