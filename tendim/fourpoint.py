"""Forward one-loop discontinuity from the lightest open-string pair alone, for Proposition L of FORCE.md. Usage: python -X utf8 fourpoint.py [table energies]"""
import sys
from pathlib import Path
import numpy as np
from math import pi, log
from scipy.special import betaln

X, W = np.polynomial.legendre.leggauss(2000)


def lightest(S):
    """Im A(0, S)/S^2 for the pair of massless multiplets, alpha' = 1, units of disc.py; both ends of the angle by symmetry."""
    top = log(S) + 40                                            # tau = -t = (S/2) e^-y, evenly spaced in y
    tau = S / 2 * np.exp(-top * (X + 1) / 2)
    sin2 = 4 * tau * (S - tau) / S ** 2
    return pi / 6 * S ** 3 / 128 * 2 * (W * top / 2 * 2 * tau / S * sin2 ** 3 * np.exp(2 * betaln(tau, S - tau))).sum()


def table(energies):
    """Im A/S^2 of the gluon tower by highest level included, from the level sums of the referee's disc.py."""
    sys.path.insert(0, str(Path(__file__).parents[1] / 'independent' / 'attack66'))
    import disc
    tower = disc.pieces('v')
    for S in energies:
        total, levels, _ = disc.disc(S, tower)
        part = [sum(x[0] for nm, x in levels.items() if max(nm) <= k) / S ** 2 for k in (0, 1, 2, 4)]
        print('S %5.1f  levels <= 0, 1, 2, 4 and all:' % S, *('%.4f' % x for x in part + [total / S ** 2]), flush=True)


if __name__ == '__main__':
    for S in (.5, 3.5, 5.5, 9.5, 12.5, 1e2, 1e4, 1e8, 1e12):
        v = lightest(S)
        print('S %8.3g  Im A/S^2 %.3e   relative to pi/(12 S ln^2 S) %.4f' % (S, v, v * 12 * S * log(S) ** 2 / pi))
    table(map(float, sys.argv[1:] or (3.5, 5.5, 9.5, 12.5)))
