"""Which groups pass G6, the anomaly and G2' when string ends may be empty. Usage: python -B groups.py"""
from fractions import Fraction as F

# Massless NS coupling / 8: a boson or fermion tower to an end gives 1/2, the Moebius strip 32 eps.
# tr F^6: N -+ 32 (anti/sym) + k+ - k- for vectors of the same/opposite chirality.
for group, eps in (('SO', -1), ('USp', 1)):
    for rep, m in (('anti', -32), ('sym', 32)):
        g6 = [(N, p, q) for N in range(1, 65) for p in range(65) for q in range(65) if 2 * N + p + q + 64 * eps == 0]
        both = [(N, p, q) for N, p, q in g6 if N + m + p - q == 0]
        print(group, rep, 'G6 alone:', len(g6), 'solutions (N, k+, k-); with the anomaly:', both)
print('U(N): NS coupling (adjoint or two-index fermions, k flavours) ~ N + k/2 > 0, never zero')

# Same open-channel cutoff t0 on both surfaces instead of the same closed length:
# strip 8 N / t0; Moebius (128/2) / t0.
print('zero at equal closed length: N =', F(128 * 4, 2) / 8, '; at equal open cutoff: N =', F(128, 2) / 8)

# G2': net excess (v = +1, s or c = -1) for each pair of kinds of end; a = gauge, k = empty.
cases = {'SO(32)': {'aa': 'vs'}, 'USp(32)': {'aa': 'vs'}, 'U(32), index and conjugate one kind': {'aa': 'vs'},
         'U(32), conjugate counted apart': {'a abar': 'v', 'aa': 's'},
         'SO(32-k) + k vectors': {'aa': 'vs', 'ak': 's'}, 'U(N) adjoint + N flavours': {'aa': 'vs', 'ak': 'c'}}
for name, pairs in cases.items():
    print(name, {p: sum(1 if x in 'vo' else -1 for x in s) for p, s in pairs.items()})
