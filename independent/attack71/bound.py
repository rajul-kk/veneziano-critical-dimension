"""Linear program for the bound: least F^4 coefficient with rho >= |sigma| and G decaying at rate pi. Usage: python -B -X utf8 bound.py"""
import numpy as np
from scipy.optimize import linprog


def lp(lam, crossing=True, K=1):
    """min sum rho/lam; rho = p + q, sigma = p - q; Im S(i theta) = -theta/2, i.e. sum sigma sin(lam theta) = theta/2, tested against smooth kernels, so K finite gives a lower bound."""
    n = len(lam)
    # smeared moments: int_0^pi (sum sigma sin(lam t) - t/2) phi_k(t) dt = 0, phi_k(t) = sin(kt)(1+cos t)  (kills endpoint)
    x, w = np.polynomial.legendre.leggauss(400)
    t, w = (x + 1) * np.pi / 2, w * np.pi / 2
    ks = np.arange(1, K + 1)
    phi = np.sin(np.outer(ks, t)) * (1 + np.cos(t)) * w
    A = phi @ np.sin(np.outer(t, lam))
    rhs = phi @ (t / 2)
    Aeq = np.hstack([A, -A])
    if crossing:
        Aeq = np.vstack([Aeq, np.concatenate([1 / lam - 2 / lam, 1 / lam + 2 / lam])])
        rhs = np.append(rhs, 0)
    r = linprog(np.concatenate([1 / lam, 1 / lam]), A_eq=Aeq, b_eq=rhs, method='highs')
    return r


if __name__ == '__main__':
    print('pi^2/6 = %.6f' % (np.pi ** 2 / 6))
    for name, lam in (('integers', np.arange(1, 61.)), ('grid .1', np.arange(1, 401) / 10), ('grid .1, shifted', (np.arange(400) + .5) / 10),
                      ('grid .25', np.arange(1, 161) / 4), ('odd integers', np.arange(1, 81, 2.)), ('>= 1.05', 1.05 + np.arange(400) / 10)):
        for K in (4, 8, 16):
            r = lp(lam, K=K)
            msg = '%.6f' % r.fun if r.status == 0 else 'infeasible'
            if r.status == 0:
                x = r.x[:len(lam)] + r.x[len(lam):]
                top = [(round(lam[i], 3), round(float(r.x[i] - r.x[i + len(lam)]), 4)) for i in np.nonzero(x > 1e-7)[0][:5]]
            else:
                top = ''
            print('%-18s K = %2d  min = %s  (lambda, sigma): %s' % (name, K, msg, top))
