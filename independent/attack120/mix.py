"""Open-closed mixing in the annulus Regge limit and its reach at b = c ln s. Usage: python mix.py"""
import numpy as np
from scipy.special import logsumexp, loggamma
rng = np.random.default_rng(1)

print('A. s-dependence of the annulus Koba-Nielsen factor, colour-disjoint boundaries (w = small closed modulus)')
for w in (.03, .01, .003, .001):
    err = 0
    for th in rng.uniform(0, 2*np.pi, (200, 4)):
        f = lambda a: sum(np.log(abs(1-w**(2*n-1)*np.exp(1j*a))**2) for n in range(1, 30))
        full = f(th[0]-th[2])+f(th[1]-th[3])-f(th[0]-th[3])-f(th[1]-th[2])
        S, S2 = 2*np.sin((th[0]-th[1])/2), 2*np.sin((th[2]-th[3])/2)
        lead = -2*w*S*S2*np.cos((th[0]+th[1]-th[2]-th[3])/2)
        err = max(err, abs(full-lead)/w)
    print('  w = %.3f: max |full - (-2 w S S\' cos)|/w = %.4f' % (w, err))

print('B. one closed level m2, integrand (S S\')^-T w^((m2-T)/2) h(s w S S\'), h(x) = x exp(-x): effective exponent of s (s^2 prefactor added)')
def lnI(L, T, m2):
    # rapidity variables: u = -ln S (measure dS/sqrt(1-S^2/4)), summed for both ends; y = -ln w
    u = np.linspace(-np.log(2)+1e-9, 1.2*L+5, 4001); du = u[1]-u[0]
    lw = -u+T*u-.5*np.log(np.maximum(1-np.exp(-2*u)/4, 1e-6))
    # distribution of U = u + u'
    n = len(u); W = np.exp(lw-lw.max()); c = np.convolve(W, W); lc = np.log(c+1e-300)+2*lw.max()
    U = 2*u[0]+du*np.arange(2*n-1)
    y = np.linspace(0, L+30, 600); out = []
    for yy in y:
        x = L-yy-U; out.append(logsumexp(lc-yy*(m2-T)/2+x-np.exp(np.minimum(x, 50))))
    return logsumexp(out)
for m2 in (1.25,):
    for T in (.3, .6, .9):
        e = [2+(lnI(L+1, T, m2)-lnI(L-1, T, m2))/2 for L in (20, 40, 80)]
        print('  T = %.1f:' % T, ' '.join('%.3f' % x for x in e), ' closed 2+(T-m2)/2 = %.3f  open 1+T = %.3f, crossing T = 2-m2 = %.2f' % (2+(T-m2)/2, 1+T, 2-m2))

print('C. mixed exchange int_0^L dy (L-y) s-powers of [open 1+T over L-y][closed a+dT over y]; Gaussian in b, positive term by term')
def expo(c, a, d, L, D=4):
    def ln(L):
        y = L*np.linspace(0, 1, 40002)[1:-1]; v = (L-y)+d*y; b = c*L
        return logsumexp(np.log(L-y)+(L-y)+a*y-b*b/(4*v)-(D-2)/2*np.log(v))+np.log(L)
    return (ln(1.01*L)-ln(.99*L))/(.02*L)
print('  growth exponent at b = c ln s, ln s = 3000; counterexample a = 1.9, slope 0.001: closed spin 2 at m^2 = 100 M_s^2')
print('   c    tower needs 11/8-c^2/2   counterexample   1.9-c sqrt(.9)   tower itself (a = 11/8, slope 1/2)   residue 7/4-c sqrt(.75)')
for c in (0, .2, .4, .6, .8, .86, 1.0, 1.2, 1.4, 1.6, 1.73, 1.8):
    x, t = expo(c, 1.9, .001, 3000), expo(c, 1.375, .5, 3000)
    print('  %.2f   %.4f                 %.4f            %.4f            %.4f                                %.4f' % (c, 1.375-c*c/2, x, 1.9-c*.9**.5, t, 1.75-c*.75**.5))
    assert x > t

print('D. dimension D: tower a = (7+D)/8, slope 1/2. Draft m^2 = 4/(D-1); straight segment m^2 = (9-D)/4, valid if <= crossing T = (D-1)/4; open spin 2 at 1')
for D in range(4, 10):
    print('  D = %d  crossing T = %.2f at J = %.2f   draft %.3f   segment %.3f  %s' % (D, (D-1)/4, (D+3)/4, 4/(D-1), (9-D)/4, 'below M_s: open strings cannot supply it' if D > 5 else 'not below M_s'))

print('E. step 1 with the Regge coupling: poles at T = 3/4-2p^2; levels p whose pole lies beyond the saddle')
q = np.linspace(-1.5, 1.5, 151); QX, QY = np.meshgrid(q, q)
def lnt(L, c):
    T = -(QX+1j*c)**2-QY**2; pm = np.sqrt((.75-c*c)/4); P = np.linspace(0, pm, 25)[1:]; out = []
    for p in P:
        a = (T+1.25+2*p*p)/2
        rho = np.cosh(2*np.pi*np.sqrt(5/8)*p)-np.cos(2*np.pi*np.sqrt(3/8)*p)
        out.append(rho*np.exp(-p*p*L)*np.exp(2*(loggamma(1-a)-2*loggamma(1-a/2))+T*L/2+1j*QX*c*L).sum().real)
    assert min(out) > 0
    return np.log(sum(out))-c*c*L+11/8*L
for c in (.2, .4, .6, .7):
    print('  c = %.1f' % c, ' '.join('%.4f' % ((lnt(1.01*L, c)-lnt(.99*L, c))/(.02*L)+2.5/L) for L in (40, 80, 160, 320)), '  11/8-c^2/2 = %.4f' % (11/8-c*c/2))
