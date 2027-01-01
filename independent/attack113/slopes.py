"""Partial sums of the slopes for real momenta: the last one, over all other legs, is always zero. Usage: python slopes.py"""
import numpy as np
r = np.random.default_rng(1)
g = np.diag([-1.] + [1.] * 9)
ok = 0
for n in (4, 5, 6):
    # frame: P along x9, boost plane (t, x1); others b_1..b_{n-3} future directed, massive or massless
    for _ in range(200):
        p = r.normal(size=(n - 3, 10)); M2 = r.integers(0, 4, n - 3)
        p[:, 0] = np.sqrt((p[:, 1:] ** 2).sum(1) + M2)
        P = np.zeros(10); P[9] = 12.
        last = -P - p.sum(0)
        b = np.vstack([p, last])
        q, qt = np.eye(10)[0] + np.eye(10)[1], np.eye(10)[0] - np.eye(10)[1]
        # p_{i+1} = .. + x z q + y qt / z, with x, y of one sign
        c, d = -2 * b @ g @ q, -2 * b @ g @ qt
        C, D = np.cumsum(c), np.cumsum(d)
        assert abs(C[-1]) < 1e-9 and abs(D[-1]) < 1e-9
        ok += (C[:-1] > 0).all() and (D[:-1] > 0).all()
print('last partial sum zero in all samples; proper ones positive in', ok, 'of 600')
