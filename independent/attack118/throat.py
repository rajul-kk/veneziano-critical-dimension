"""Little-string-type test: localised brane in SL(2)_1/U(1), c=9 (4D non-critical string; closed continuum). Usage: python throat.py"""
import numpy as np
from math import pi, exp, sqrt, sinh, cosh
from scipy.integrate import quad
eta = lambda t: exp(-pi*t/12)*np.prod([1-exp(-2*pi*t*k) for k in range(1, 400)])
t3 = lambda t: sum(exp(-pi*t*k*k) for k in range(-60, 61))
def opn(t):                                   # N=2 c=9 vacuum, summed over integer spectral flow, stripped of theta3/eta^3
    q = exp(-2*pi*t); return q**-.25*sum(q**(n*n)*(1-q)/((1+q**(n+.5))*(1+q**(.5-n))) for n in range(-12, 13))
def cl(t, C):                                 # h = 1/4+p^2/2+m^2/4; density sinh^2 (m even), cosh^2 (m odd)
    e = sum(exp(-pi*m*m/(2*t)) for m in range(-40, 41, 2)); o = sum(exp(-pi*m*m/(2*t)) for m in range(-41, 42, 2))
    f = lambda p: exp(-pi*p*p/t)*(e*sinh(pi*p/sqrt(2))**2+o*cosh(pi*p/sqrt(2))**2)
    return C*quad(f, 0, 10*sqrt(t)+3*t, limit=400)[0]
r = [opn(t)*t/cl(t, 1.) for t in (.4, .7, 1., 1.6, 2.5)]; print('constant from five t values:', r)
C = r[2]
# strip one N=1 factor: b^2 per N=1 superprimary; an N=2 continuum rep at h<1/2 has one N=1 superprimary below 1/2
S = C*quad(lambda p: sinh(pi*p/sqrt(2))**2, 0, sqrt(.5))[0]
from lp import FF
On = C*quad(lambda p: sinh(pi*p/sqrt(2))**2*FF(.25+p*p/2), .05, sqrt(.5))[0]
print('G = 0, spin-2 continuum from h = 1/4 (m = M_s); strength below sqrt2 M_s =', S, ' on-shell, h > .25125:', On)
