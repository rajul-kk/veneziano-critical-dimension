"""phi^4 on S^3: <0|S|0> at order lam^3 is -i pi <0|W1^+ Gamma1 W1|0>; its sum over four-particle states against the energy cutoff."""
import numpy as np
# zonal expansion: pair function w_e = sum_{n1+n2=e} chi_{n1} chi_{n2} = sum_n c_e[n] chi_n ; chi_n * chi_m = delta_nm (2 pi^2/n) chi_n ; chi_n(0) = n
def c(e):
    v = np.zeros(e)
    for a in range(1, e): v[abs(e - 2 * a) + 1:e:2] += 1        # chi_a chi_b = chi_{|a-b|+1} + ... + chi_{a+b-1}
    return v
Emax = 121; C = {e: c(e) for e in range(2, Emax)}; F = np.zeros(2 * Emax)
def mul(p, q):
    r = np.zeros(len(p) + len(q))
    for a in np.nonzero(p)[0]:
        for b in np.nonzero(q)[0]: r[abs(a - b) + 1:a + b:2] += p[a] * q[b]
    return r
def term(e, f):
    """int dy dz w_e(xy) w_e(yz) w_f(xz), up to a common constant."""
    n = np.arange(1, e); conv = np.zeros(e); conv[1:] = C[e][1:] ** 2 / n
    m = min(len(conv), len(C[f])); k = np.arange(m)
    return (conv[:m] * C[f][:m]).sum()                      # value of int chi_n chi_m = 2 pi^2 delta
for E in range(4, Emax, 2):
    F[E] = sum(term(e, E - e) for e in range(2, E - 1)) / E ** 2
S = np.cumsum(F)
for L in (20, 40, 60, 80, 100, 120): print("cutoff E <=", L, " partial sum", f"{S[L]:.4e}", " local power", round(np.log(S[L] / S[L // 2]) / np.log(2), 2) if L // 2 >= 4 else "")
