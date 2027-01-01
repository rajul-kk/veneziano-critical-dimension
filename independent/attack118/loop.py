"""Bosons-in-the-loop part of the D3 annulus: closed-channel leading exponent (tachyon), and checks of the new constants. Usage: python loop.py"""
import numpy as np
from math import pi, exp, log, sqrt
from scipy.special import gamma
eta = lambda t: exp(-pi*t/12)*np.prod([1-exp(-2*pi*t*k) for k in range(1, 3000)])
th3 = lambda t: sum(exp(-pi*t*k*k) for k in range(-200, 201)); th4 = lambda t: sum((-1)**k*exp(-pi*t*k*k) for k in range(-200, 201))
th2 = lambda t: sum(exp(-pi*t*(k+.5)**2) for k in range(-200, 201))
f = lambda t: .5*(th3(t)**4-th4(t)**4)/eta(t)**12*t**4*-1*-1
a, b = .05, .04; print('bosons only: t^-4 stripped growth exponent in 1/t, over pi:', (log(f(b)*b**-8)-log(f(a)*a**-8))/(1/b-1/a)/pi, '(1 = closed tachyon, 0 = massless)')
print('bosons minus fermions:', th3(.3)**4-th4(.3)**4-th2(.3)**4)
Z = lambda t: exp(5*pi*t/8)*(1-exp(-pi*t))*sqrt(th3(t)/eta(t))/eta(t)
def c(t, hs, e=1e-6): return t*t/(2*pi*hs)*exp(-3*pi/(4*t))*(2*pi*(hs-3/8)/t**2*Z(t)-(Z(t+e)-Z(t-e))/2/e)
print('c(.5,.502) =', c(.502, .5), ' c(.498,.5) =', c(.5, .498))
u = np.linspace(.0040001, .499999, 1000001); h = (1-u)/2
F = gamma(2*u-1)/gamma(u)**2; w = (.498-h)/.498*np.exp(-4*pi*h)
print('identity for F:', np.nanmax(abs(F+u*gamma(1+2*u)/(2*(1-2*u)*gamma(1+u)**2))/abs(F)), ' max w/(u^2/4) =', (w/(u*u/4)).max())
