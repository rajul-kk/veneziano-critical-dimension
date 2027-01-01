"""Crossing times for the rigidly rotating open string of energy E: along the string and straight across. Usage: python -B -X utf8 rod.py"""
import numpy as np
ap, E, n = 1., 1., 200000
R = 2 * ap * E                                   # X0 = 2 ap E tau, X = R cos(sigma) (cos tau, sin tau)
s = (np.arange(n) + .5) * np.pi / n
print('energy from tension 1/(2 pi ap): %.6f (E = %g)' % ((R * np.sin(s) / np.sqrt(1 - np.cos(s) ** 2)).sum() * np.pi / n / (2 * np.pi * ap), E))
print('worldsheet light, dtau = pi: %.4f = 2 pi ap E' % (2 * ap * E * np.pi))
g = lambda T: 2 * R * abs(np.cos(T / (2 * R)))   # distance from edge at time 0 to the opposite edge at time T
T = 0.
for _ in range(200):
    T = .5 * (T + g(T))
print('straight light from one edge to the moving other edge: %.4f, ratio %.3f' % (T, T / (2 * np.pi * ap * E)))
