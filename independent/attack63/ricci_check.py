"""Squashed S^(4n+3) Ricci formula used by gravity_check.py against the variation of sqrt(g) R: python -X utf8 ricci_check.py

If r_i are the Ricci eigenvalues, d(vol R)/d l_i = vol w_i (R - 2 r_i) with w_i the multiplicity (g_i = exp(2 l_i)).
"""
import ast
import pathlib
import numpy as np

src = (pathlib.Path(__file__).parents[2] / 'desitter' / 'gravity_check.py').read_text(encoding='utf8')
fn = next(x for x in ast.parse(src).body if isinstance(x, ast.FunctionDef) and x.name == 'ricci')
ns = {'np': np}
exec(compile(ast.Module([fn], []), 'ricci', 'exec'), ns)         # only the function under test, not the whole script
rng = np.random.default_rng(1)
for n in (1, 2, 3):
    w = np.array([1, 1, 1, 4 * n]); F = lambda l: np.exp((w * l).sum()) * (w * ns['ricci'](l, n)).sum()
    err = 0
    for _ in range(20):
        l = rng.normal(size=4) * .4; h = 1e-4
        d = np.array([(8 * (F(l + h * e) - F(l - h * e)) - F(l + 2 * h * e) + F(l - 2 * h * e)) / (12 * h) for e in np.eye(4)])
        r = ns['ricci'](l, n)
        err = max(err, abs(d - np.exp((w * l).sum()) * w * ((w * r).sum() - 2 * r)).max() / abs(d).max())
    m = 4 * n + 3; tf = lambda x: x - (w * x).sum() / m
    v = tf(rng.normal(size=4)); lin = tf(ns['ricci'](1e-6 * v, n) - ns['ricci'](-1e-6 * v, n)) / 2e-6
    print(f"S^{m}: linear operator on the squashing modes = {np.round(lin / v, 6)}, L(L+D-2) at L=2 is {2 * (m + 1)}")
    print(f"S^{4 * n + 3}: variation identity error {err:.1e}, round sphere Ricci {ns['ricci'](np.zeros(4), n)} (expected {4 * n + 2})")
