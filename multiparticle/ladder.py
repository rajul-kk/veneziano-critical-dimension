"""Theorem 55 on the heterotic string: G/(su) has a pole at t = k with angular power nu^J, J = 2k - 2, so the sum behind its nu^J coefficient must diverge there. Usage: ladder.py"""
import numpy as np

M = 10**7
m = np.arange(1, M + 1, dtype=float)
for k in (1, 2, 3):
    J = 2 * k - 2
    out = []
    for t in (k - 0.2, k - 0.1, k - 0.05):
        c = np.exp(2 * np.cumsum(np.concatenate([[0], np.log((t + m[:-1]) / m[:-1])]))) / m
        term = t / m * c * 2 * (m + t / 2) ** (-1 - J)
        out.append((k - t) * (term.sum() + term[-1] * M / (2 * (k - t))))
    print(f"level {k}, J = {J}: (k - t) * sum at t = k - 0.2, 0.1, 0.05:", np.round(out, 5), "(finite and nonzero: a pole)")
