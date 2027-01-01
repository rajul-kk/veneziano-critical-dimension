"""Exponential rate r(lam): g_n ~ exp(-r n) at q^2 = lam n, r = -max over directions of ln(|f|^2/N)/n, f the overlap of the exchange state with two light strings. Usage: python -X utf8 rate.py"""
import numpy as np
from math import log, lgamma
def rate(l, n, k=121):
    """f = [w^n](1-w)^E (1-K w)^J, leading exponents of reggeon.py, by the recursion of its differential equation; N = Gamma(n+2q2)/(n! Gamma(2q2))"""
    th = np.linspace(0, np.pi, k)[:, None]; ph = np.linspace(0, np.pi, k)[None, :]; n9 = np.cos(th)*np.ones_like(ph); nq = np.sin(th)*np.cos(ph)
    E = n*((1+l)/2+(1-l)/2*n9+l**.5*nq); K = (1-n9)/2; J = -l*n; w0 = 1/(1+2*l); p, c, big = E*0, E*0+1., E*0
    for m in range(n):
        q = ((m*(1+K)-E-J*K)*c*w0-((m-1)*K-(E+J)*K)*p*w0*w0)/(m+1); p, c = c, q
        s = np.maximum(np.maximum(abs(p), abs(c)), 1e-300); p, c, big = p/s, c/s, big+np.log(s)
    v = np.log(np.maximum(abs(c), 1e-300))+big-n*log(w0); i = np.unravel_index(np.argmax(v), v.shape)
    return (lgamma(n+2*l*n)-lgamma(n+1)-lgamma(2*l*n)-2*v[i])/n, n9[i], nq[i]
for l in (.02, .05, .1, .25, 1, 1.2, 2.5, 10): print('lam', l, ' '.join('n=%d: %.4f (%.2f %.2f)' % (n, *rate(l, n)) for n in (400, 1600, 6400)), flush=True)
