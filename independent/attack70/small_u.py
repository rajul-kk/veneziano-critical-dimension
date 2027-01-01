"""Weight of pairs with n m of order S: Regge density per pair, F(u) = S^2 * share weight, u = n m/S, and the part C/m it gives to row m. Usage: python -X utf8 small_u.py profile S"""
import sys, pickle, numpy as np
from scipy.integrate import quad
from scipy.special import gammaln
from math import pi, log, exp
f = lambda q, u: (q-u)**3*exp(2*gammaln(q)-2*gammaln(2*q)+(2*q-1)*log(u))
F = lambda u: 2*pi/3*quad(f, u, u+60, args=(u,), limit=200)[0]
P, _ = pickle.load(open(sys.argv[1], 'rb')); S = float(sys.argv[2])
for u in (1e-4, 1e-3, .01, .1, .3, 1, 2, 4, 8): print('u %g  F %.4f' % (u, F(u)))
print('C = int F du, up to 1: %.4f, all: %.4f' % (quad(F, 1e-9, 1, limit=300)[0], quad(F, 1e-9, 40, limit=300)[0]))
print('exact S^2 P against F(u) and the flat law 4 a/sqrt(lambda), a = sum')
a = sum(P.values())
for n, m in ((2, 1), (4, 1), (8, 1), (4, 2), (4, 3), (8, 2), (7, 4), (8, 5), (9, 3), (12, 2)):
    x, y = n/S, m/S; print(n, m, 'u %.2f  exact %.3f  F %.3f  flat %.3f' % (n*m/S, P[n, m]*S*S, F(n*m/S), 4*a/((1-x-y)**2-4*x*y)**.5))
