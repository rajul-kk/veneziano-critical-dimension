"""Primal side: smallest G^2 + light sum over (h grid) spectra, i.e. how far the LP can go; higher degrees in long double rescaling. Usage: python extremal.py"""
import numpy as np
from math import pi
from scipy.optimize import linprog
# unknowns: open n(x)>=0, closed b2(y)>=0 on grids; equation tested on Laguerre functions up to degree n: gives same value as LP(n)
from lp import solve
for n in (15, 17, 19, 21): print(n, solve(n, False), solve(n, True), flush=True)
