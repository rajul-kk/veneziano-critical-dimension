"""Infrared test for four vectors in D = 5..10 (Theorem 18): which weights q^-nu are positive at large impact parameter?"""
import itertools
import numpy as np
from scipy.optimize import minimize
from scipy.special import gamma


def design(d):
    """Points and weights on S^(d-1), exact to degree 5."""
    if d == 1:
        return [(np.array([1.]), .5), (np.array([-1.]), .5)]
    out = [(s*e, 1/(d*(d + 2))) for e in np.eye(d) for s in (1, -1)]
    return out + [(np.array(v)/d**.5, d/(2**d*(d + 2))) for v in itertools.product((1, -1), repeat=d)]


def projectors(q):
    """Pair polarisations of the 4D helicities in planes (q, y), averaged over y: elastic --, elastic -+, and -- to ++."""
    n = len(q)
    perp = np.linalg.svd(np.eye(n) - np.outer(q, q))[0][:, :n-1]
    out = np.zeros((3, n*n, n*n))
    for y, w in design(n - 1):
        e = (q + 1j*(perp @ y))/2**.5
        mm, pp, mp, pm = (np.kron(a, b) for a, b in ((e, e.conj()), (e.conj(), e), (e, e), (e.conj(), e.conj())))
        o = lambda a, b: np.outer(a, b.conj()).real
        out += w*np.array([o(mm, mm) + o(pp, pp), o(mp, mp) + o(pm, pm), o(mm, pp) + o(pp, mm)])
    return out


def kernel(n):
    """nu -> Fourier transform of q^-nu times the three projectors, at fixed direction of b."""
    val = []
    for c2 in (0, .5, 1):                                           # quadratic in cos^2 of the angle to b
        val.append(sum(w/2*projectors(np.concatenate([[s*c2**.5], (1 - c2)**.5*x])) for x, w in design(n - 1) for s in (1, -1)))
    A, C = val[0], 2*(val[0] + val[2] - 2*val[1])
    co = (A, val[2] - A - C, C)
    return lambda nu: gamma(n - nu)*np.cos(np.pi*(n - nu)/2)*sum(co[l]*gamma((nu - n + 1)/2 + l)/gamma(nu/2 + l) for l in range(3))


if __name__ == '__main__':
    for D in (5, 6, 8, 10):
        n = D - 2
        K, row = kernel(n), []
        for frac in (.5, .9, .98, 1.02, 1.1):
            M = K(frac*(n - 2) + 1e-4)

            def worst(p):
                X = np.cos(p[0])**2*M[0] + np.sin(p[0])**2*M[1] + p[1]*M[2]
                return -np.linalg.eigvalsh(X)[0]/np.abs(X).max()
            best = min((minimize(worst, [a, b], method='Nelder-Mead') for a in (.1, .8, 1.4) for b in (-.5, 0, .5)), key=lambda r: r.fun)
            row.append(f'{frac}: {-best.fun:+.4f}')
        print(f'D = {D}: best smallest eigenvalue at nu/(D-4) =', ', '.join(row))
