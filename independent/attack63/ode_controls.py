"""Own D=4 Bianchi IX code (Milnor's Ricci formula) with ablations: python -X utf8 ode_controls.py

Which systems keep h+ = h- through second order?  Generic triaxial data; the fluids are comoving, p = w rho.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

tf = lambda x: x - x.mean()


def ric(l):
    a = np.exp(l); lam = 2 * a * a / a.prod()                # [e1,e2] = lam3 e3 in the orthonormal frame
    mu = lam.sum() / 2 - lam
    return 2 * np.array([mu[1] * mu[2], mu[2] * mu[0], mu[0] * mu[1]])


def run(b, q, extra=lambda l: 0., rho0=0., w=0.):
    b, q = tf(b), tf(q)
    rho = lambda l: rho0 * np.exp(-(1 + w) * l.sum())

    def rhs(t, y):
        l, v = y[:3], y[3:]
        return np.r_[v, 3 + (1 - w) / 2 * rho(l) - ric(l) - v * v.sum() + extra(l)]
    size = brentq(lambda s: ric(s + b).sum() - q @ q - 6 - 2 * rho(s + b), -.3, .3, xtol=1e-15)
    out = []
    for s in (1, -1):
        S = solve_ivp(rhs, (0, 13. * s), np.r_[size + b, q], rtol=1e-13, atol=1e-15, method='DOP853', dense_output=True)
        T = np.arange(2.5, 5.1, .5); E = []
        for t in T:
            y = S.sol(s * t); E.append(tf(ric(y[:3]) + y[3:] * y[3:].sum() - y[3:] ** 2) * np.exp(y[:3].sum()))
        out += [tf(S.y[:3, -1]), np.linalg.solve(np.vander(np.exp(-T), len(T), increasing=True), np.array(E))[0]]
    return out


b, q = np.array([1, .3, -1.3]), np.array([-.4, 1.1, -.7])
quadr = lambda k, c: (lambda l: c * tf(tf(l) ** 2) * np.exp(-k * l.mean()))
cases = {
    'vacuum': lambda e: {},
    'cubic potential changed by +10': lambda e: dict(extra=quadr(2, 10.)),
    'cubic potential changed by -30': lambda e: dict(extra=quadr(2, -30.)),
    'cubic term of weight a^-4 (z=2 type)': lambda e: dict(extra=quadr(4, 10.)),
    'cubic term of weight a^0 (mass type)': lambda e: dict(extra=quadr(0, 1.)),
    'radiation, rho = eps/a^4': lambda e: dict(rho0=e, w=1 / 3),
    'dust, rho = eps/a^3': lambda e: dict(rho0=e, w=0.),
}
diff = lambda e, kw: (lambda r: (r[0] - r[2], r[1] + r[3]))(run(e * b, e * q, **kw(e)))
print("Even part in eps of h+ - h- over eps^2 (removes the eps^3 term), eps = .02 and .01; zero means no second-order scattering")
for name, kw in cases.items():
    r = [(diff(e, kw)[0] + diff(-e, kw)[0]) / (2 * e * e) for e in (.02, .01)]
    print(f"  {name:38s}", *(np.round(x, 5) for x in r), "->", "none" if abs(r[1]).max() < .3 * abs(r[0]).max() else "SECOND ORDER")
odd = lambda k, e: (diff(e, cases['vacuum'])[k] - diff(-e, cases['vacuum'])[k]) / (2 * e ** 3)
for k, what in enumerate(("h+ - h-", "E+ + E-")):
    x, y = odd(k, .02), odd(k, .01)
    print(f"  vacuum, limit of ({what})/eps^3:", np.round((4 * y - x) / 3, 2))
