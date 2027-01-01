"""Independent LP for c: brane-energy strength and on-shell two-gluon strength. Usage: python lp.py"""
import numpy as np
from math import pi
from scipy.optimize import linprog
from scipy.special import eval_genlaguerre as L, gamma
def FF(h):
    with np.errstate(all='ignore'): return (gamma(1-4*h)/gamma(1-2*h)**2)**2
def basis(y, n): return np.array([L(j, -.5, 2*pi*np.asarray(y, float)) for j in range(n+1)]).T
def solve(n, onshell, hs=.5):
    s = (-1.)**np.arange(n+1); yc = 2*(hs-5/16)
    grid = lambda a: a+np.r_[np.linspace(0, 4, 1500), np.geomspace(4, 60+20*n, 250)]
    nr = lambda M: M/np.abs(M).max(1)[:, None]
    A = [-nr(basis(grid(-5/8), n)), nr(basis(grid(yc), n)*s)]; b = [np.full(1750, -1e-9)]*2
    h = np.linspace(0, hs, 900)[:-1]; y = 2*(h-5/16)
    A.append(basis(y, n)*np.exp(-pi*y)[:, None]*s)
    b.append(np.minimum(FF(h), 1e3) if onshell else np.ones(len(h)))
    v = (basis([-5/8], n)*np.exp(5*pi/8)-basis([3/8], n)*np.exp(-3*pi/8))[0]
    A.append((v*s)[None]); b.append([1.])
    r = linprog(-v, A_ub=np.vstack(A), b_ub=np.concatenate(b), bounds=(None, None), method='highs')
    return -r.fun if r.status == 0 else None
if __name__ == '__main__':
    print('form factor F^2 at h=.05,.2,5/16,.35,.4,.45,.49:', FF(np.array([.05, .2, 5/16, .35, .4, .45, .49])).round(5))
    for n in (3, 5, 7, 9, 11, 13): print('degree', n, ' c(brane) =', solve(n, False), ' c(on-shell) =', solve(n, True), flush=True)
    for hs in (.35, .4, .45): print('h*', hs, 'deg 11 brane/on-shell', solve(11, False, hs), solve(11, True, hs), flush=True)
