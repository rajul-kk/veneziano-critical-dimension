"""Proposition 54(a): at s = 1 every residue of the infinite-spin tower is a/(1-t) + b/(1-u), whose partial waves are a + (-1)^l b times positive numbers; test all colour channels exactly. Usage: tower.py"""
import numpy as np

from gravmin import channels

T = np.array([[2, -1], [-1, 2], [-1, -1], [6, 6], [6, 0], [0, 6]]) / 3  # traces 1234, 1243, 1324, double traces s, t, u
t = np.linspace(-0.9, -0.1, 5)
u = -1 - t
W = 1 / ((1 - t) * (1 - u))
direct = [-u * W, -t * W, -W, 6 * W, 2 / (1 - t), 2 / (1 - u)]
print("partial fractions agree:", np.allclose(direct, T @ [1 / (1 - t), 1 / (1 - u)]))
for n in (4, 5, 6):
    print(f"SU({n}): a + (-1)^l b in every channel:", [round(float((np.array(e) @ T) @ [1, parity]), 6) for e, parity in channels(n)])
