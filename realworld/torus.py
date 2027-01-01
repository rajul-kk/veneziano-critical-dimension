"""D3-brane at a point of a rectangular T^6: open-closed identity, normalisation of kappa^2, and the spin-2 sum. Usage: python torus.py"""
import numpy as np
from math import pi, sqrt, exp
def th(x): return sum(exp(-pi*x*k*k) for k in range(-60, 61))
eta = lambda t: exp(-pi*t/12)*np.prod([1-exp(-2*pi*t*k) for k in range(1, 400)])
t3 = lambda t: sum(exp(-pi*t*k*k) for k in range(-60, 61))
# units alpha'=1; h_open = R^2 w^2, h_closed = n^2/(4R^2) per circle
for R in ([.5]*6, [.7071]*6, [1.]*6, [.5]*3+[1.3]*3, [2.]*6, [.8, .9, 1., 1.1, 1.2, 1.3]):
    R = np.array(R); V = np.prod(2*pi*R); G2 = (2*pi**2)**3/V
    for t in (.6, 1., 1.7):
        o = np.prod([th(2*t*r*r) for r in R])*(t3(t)/eta(t))**3/eta(t)**6
        c = G2*np.prod([th(1/(2*t*r*r)) for r in R])*(t3(1/t)/eta(1/t))**3/eta(1/t)**6
        assert abs(o/c-1) < 1e-10
    gs = .1; g2 = 4*pi*gs; k10 = (2*pi)**7*gs**2/2
    assert abs(k10/V/(g2**2*G2/(2*pi))-1) < 1e-12
    n = np.array(np.meshgrid(*[range(-3, 4)]*6)).reshape(6, -1); h = ((n.T/(2*R))**2).sum(1)
    print('R =', R, 'G^2 = %.4g' % G2, 'spin-2 sum below h=1/2: %.4g' % (G2*(h < .5-1e-9).sum()))
