"""Hand proof: constant c(h*), its sign conditions on test spectra, and numbers for M_s, M_Pl. Usage: python check.py"""
import numpy as np
from math import pi, sqrt, exp, log, gamma
def V(t): return exp(5*pi*t/8)*(1-exp(-pi*t))
def dV(t): return 5*pi/8*V(t)+pi*exp(-3*pi*t/8)
def tmax(d): return (-.5+sqrt(.25+5*pi**2*d))/(5*pi/4)     # open terms have one sign for t <= tmax
def c(hs, t):
    d = hs-5/16
    return sqrt(t)*((2*pi*d/t**2-1/(2*t))*V(t)-dV(t))*t**2/(2*pi*hs)*exp(-5*pi/(8*t))/(1 if hs == .5 else 1.007)
def best(hs):
    ts = np.linspace(1e-3, tmax(hs-5/16), 4000); v = [c(hs, t) for t in ts]; i = int(np.argmax(v)); return v[i], ts[i]
for hs in (.33, .35, .4, .45, .5):
    print('h* = %.2f  m/M_s < %.3f  c = %.4g at t = %.3f' % (hs, 2*sqrt(hs), *best(hs)))
print('c(1/2, 1/2) =', c(.5, .5))
# direct test of the inequality on tori, by summing both channels
def spec(R, cut):
    R2 = np.array(R)**2; n = np.array(np.meshgrid(*[range(-2, 3)]*6)).reshape(6, -1)**2
    h = (n.T/(4*R2)).sum(1); return h[h < cut]
rng = np.random.default_rng(1); worst = 9
for _ in range(60):
    R = rng.uniform(.45, 1.6, 6); G2 = (2*pi**2)**3/np.prod(2*pi*R)
    worst = min(worst, G2*len(spec(R, .5)))
print('smallest G^2 + sum b^2 over 60 random tori:', round(worst, 3), '(bound', round(best(.5)[0], 5), ')')
MP = 2.435e18
for Ms, al in ((1e4, .07), (1e9, .04), (1e13, .028), (1e16, .022)):
    G2 = (Ms/(al*sqrt(8*pi)*MP))**2
    lo, hi = 5/16+1e-6, .5
    if best(hi)[0] < G2: print('M_s = %.0e: no conclusion' % Ms); continue
    for _ in range(40):
        mid = (lo+hi)/2; lo, hi = (lo, mid) if best(mid)[0] > G2 else (mid, hi)
    print('M_s = %.0e GeV: G^2 = %.2g, massive spin-2 below %.3f M_s; spin-2 strength at least that of a Planck mass %.3g GeV' % (Ms, G2, 2*sqrt(hi), Ms*sqrt(2*pi/.00437)/(4*pi*al)))
al = .022; print('threshold M_s at alpha = .022: hand %.3g, certified %.3g GeV' % tuple(al*sqrt(8*pi*x)*MP for x in (best(.5)[0], .00437)))
