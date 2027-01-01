"""Convergence of the dual bounds of lp.py, a strictly feasible Q for the other side, and the size of the change as tau -> 1. Usage: python -B -X utf8 lpconv.py"""
import numpy as np
import lp

for tau in (.95, .9, .8, .7, .5):
    v = [lp.dual(1 - tau, 1, K)[0] for K in (100, 200, 400)]
    w = lp.dual(1 - tau, 1, 200, lead=1 / 200)[0]
    z, lp.Z = lp.Z, lp.Z - .006                                     # slack for the terms beyond M
    a = lp.primal(1 - tau, 1, nodes=15, box=20)
    lp.Z = z
    X = a[0] * (z - .006) / z + .006 / z                            # Q''(0)/2 is unchanged by the slack
    gap = a[2] * (z - .006) / z - .006 / z
    print('tau %.2f dual K=100,200,400: %.5f %.5f %.5f, extrapolated %.4f; with margin at the edge %.5f; feasible Q %.5f (slack %.1e)' % (tau, *v, 2 * v[2] - v[1], w, X, -gap), flush=True)
for e in (.0125, .025, .05, .1, .2):
    lo, hi = [2 * lp.dual(e, s, 400)[0] - lp.dual(e, s, 200)[0] for s in (1, -1)]
    print('eps %.4f (1 - least)/eps^2 = %.2f, (largest - 1)/eps^2 = %.3f' % (e, (1 - lo) / e ** 2, (hi - 1) / e ** 2), flush=True)
