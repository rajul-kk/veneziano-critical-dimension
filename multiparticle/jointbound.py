"""Checks of the joint high-energy bound (Theorem 9): python jointbound.py degree|bound"""
import sys
import numpy as np


def degree():
    """Total degree of e_m in all eight chord variables; Theorem 9 needs at most 2m."""
    import sympy as sp
    from sixbound import CH, check
    T = sp.symbols('T')
    rest = [k for k in CH if k != '14']
    for m in (1, 2):
        N = 2*m + 2
        pts = [(s, check(m, 0, sp.Rational(1, 3), 5, s, rest)) for s in range(1, N+2)]
        d = sp.degree(sp.interpolate(pts, T), T)
        assert d <= 2*m
        print(f'level {m}: total degree {d}, allowed {2*m}')


def bump(u):
    """exp(-1/(1-u^2)) on |u| < 1."""
    out = np.zeros_like(u)
    k = abs(u) < 1
    out[k] = np.exp(-1/(1 - u[k]**2))
    return out


def g(z):
    """Stieltjes function z int rho(t)/(t+z) dt with smooth rho on (1,2), normalised to g'(0) = 1."""
    t = np.linspace(1, 2, 62)[1:-1]
    rho = bump(2*t - 3)
    rho /= (rho/t).sum()
    return sum(q*z/(s + z) for s, q in zip(t, rho))


def bound():
    """The entire lift of x Y Y': its size on Re Y, Re Y' >= 0 and its slope at x = 0."""
    h, L, n = 0.25, 200.0, 1001
    tau = np.linspace(-L, L, n)
    dt = tau[1] - tau[0]
    s = np.linspace(-1, 2, 601)
    step = np.cumsum(bump(np.linspace(-1, 1, 1001)))
    step /= step[-1]
    chi = np.interp(s, np.linspace(-1, 0, 1001), step)*(1 - np.interp(s, np.linspace(1, 2, 1001), step))

    def K(Y):
        return (chi*np.exp(np.outer(h + 1j*tau - Y, s))).sum(1)*(s[1] - s[0])*dt/(2*np.pi)

    line = h + 1j*tau
    ZZ = np.outer(line, line)

    def lift(x, Ys):
        k = np.array([K(Y) for Y in Ys])
        return k @ g(x*ZZ) @ k.T
    pts = [1, 2 + 1j, -0.5, -1.5 + 0.5j]
    for x in (1e-2, 1e-3, 1e-4):
        q = lift(x, pts)/(x*np.outer(pts, pts))
        print(f'x = {x:.0e}: largest |lift/(x Y Yprime) - 1| at 16 points, left half-plane included:', abs(q - 1).max().round(5))
    Y = np.array([a + 1j*b for a in (0, .5, 3) for b in np.linspace(-40, 40, 17)])
    cap = max(abs(K(y)).sum() for y in Y)**2*max(abs(g(x*ZZ)).max() for x in (1, .01))
    print(f'cap from the smoothing kernel, the same for every x: {cap:.1f}')
    for x in (.1, .01, .001, .0001):
        print(f'x = {x}: max |lift| = {abs(lift(x, Y)).max():.3f},  max |x Y Yprime| = {x*abs(Y).max()**2:.1f}')


if __name__ == '__main__':
    {'degree': degree, 'bound': bound}[sys.argv[1]]()
