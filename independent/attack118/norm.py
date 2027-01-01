"""kappa^2 = alpha' g^4 G^2/(2 pi): D3, D5, D6, D7, D9 on rectangular T^6, tilted D6, from DBI and Poisson sums. Usage: python norm.py"""
import numpy as np
from math import pi, sqrt, exp
R = np.array([.8, 1.1, 1.7, .9, 1.4, 2.3]); gs = .13; V = np.prod(2*pi*R); k4 = (2*pi)**7*gs**2/2/V
P = lambda a: sum(exp(-pi*a*n*n) for n in range(-200, 201))
def G2(q):                                    # numerically: leading t->0 coefficient of open zero modes times t^3
    t = 2e-3; z = 1.
    for i, r in enumerate(R): z *= P(2*t/r**2 if i < q else 2*t*r**2)
    return z*t**3
for p in (3, 5, 6, 7, 9):
    q = p-3; T = 1/((2*pi)**p*gs); g2 = 2/(T*(2*pi)**2*np.prod(2*pi*R[:q]))   # Tr T^aT^b = 1/2
    print('D%d: kappa^2/(g^4 G^2/2pi) = %.12f' % (p, k4/(g2**2*G2(q)/(2*pi))))
# D6 with winding (n_i, m_i) on T^2_i: length L_i, open lattice = momenta along + windings across
Lp = [2*pi*sqrt((n*R[2*i])**2+(m*R[2*i+1])**2) for i, (n, m) in enumerate(((1, 2), (3, 1), (2, 3)))]
t = 2e-3; z = 1.
for i, L in enumerate(Lp): d = (2*pi)**2*R[2*i]*R[2*i+1]/L; z *= P(2*t*(2*pi/L)**2)*P(2*t*(d/(2*pi))**2)
g2 = 2*(2*pi)**6*gs/((2*pi)**2*np.prod(Lp)); print('tilted D6: %.12f' % (k4/(g2**2*z*t**3/(2*pi))))
