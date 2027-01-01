"""Reach in impact parameter of the gluon tower's leading closed exchange with its Regge coupling, at b = c ln s. Usage: python reach.py"""
import numpy as np
from scipy.special import loggamma

def lnA(D, L, c, n=161):
    """ln of the b-space exchange; levels m^2 = (9-D)/4 + 2p^2 whose coupling pole T = 2 - m^2 lies beyond the saddle T = c^2"""
    q = np.linspace(-2, 2, n); QX, QY = np.meshgrid(q, q[q > 0])
    T = -(QX+1j*c)**2-QY**2; a = (9-D)/16; tot = 0
    for p in np.linspace(0, np.sqrt((2-4*a-c*c)/4), 31)[1:]:
        x = (T+4*a+2*p*p)/2
        rho = np.cosh(2*np.pi*np.sqrt(2*a)*p)-np.cos(2*np.pi*np.sqrt(1-2*a)*p)
        term = (QY**(D-4)*np.exp(2*(loggamma(1-x)-2*loggamma(1-x/2))+T*L/2+1j*QX*c*L)).sum().real
        assert term > 0
        tot += rho*np.exp(-p*p*L)*term
    return np.log(tot)-c*c*L+(7+D)/8*L

print('growth exponent at ln s = 40, 80, 160, 320, corrected for the known powers of ln s, against (7+D)/8 - c^2/2')
for D, cs in ((4, (.2, .4, .6, .7)), (6, (.4, .75**.5)), (7, (.4, .5**.5)), (8, (.25, .5))):
    for c in cs:
        r = [(lnA(D, 1.01*L, c)-lnA(D, .99*L, c))/(.02*L)+(D+1)/2/L for L in (40, 80, 160, 320)]
        want = (7+D)/8-c*c/2
        note = '  <- T = c^2 = (9-D)/4, where J = 2; exponent above 1' if abs(c*c-(9-D)/4) < 1e-9 else ''
        print('D = %d  c = %.3f ' % (D, c), ' '.join('%.4f' % x for x in r), '  %.4f' % want, note)
        assert abs(r[-1]-want) < .002
