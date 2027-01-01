"""Independent verification of Task 3: Baker-Coon-Romans 5-point residues (arXiv:2311.04130) pairing iff a+d >= h."""
from fractions import Fraction as F
from itertools import product
from math import prod


def qpoch(n, base):
    return prod((1 - base**j for j in range(1, n + 1)), start=F(1))


def bcr_double_residue(q, a, h, y24, y25, y35, drop_level_factor=True):
    """Independent derivation of Res_{sigma13=q^a, sigma14=q^h} A5^{BCR}.
    sigma_ij = 1 - (q - 1) * Y_ij, so at Y = -mu_n = -(q^n - 1)/(q - 1), sigma = q^n.
    """
    p = F(1) / q
    s24 = 1 - (q - 1) * y24
    s25 = 1 - (q - 1) * y25
    s35 = 1 - (q - 1) * y35

    total = F(0)
    for i in range(a + 1):
        for j in range(min(a - i, h) + 1):
            for k in range(h - j + 1):
                num = (s24**i) * (s25**j) * (s35**k) * (p**(i * k))
                den = (qpoch(i, p) * qpoch(j, p) * qpoch(k, p)
                       * qpoch(a - i - j, q) * qpoch(h - j - k, q))
                total += num / den
    if not drop_level_factor:
        total *= q**(a + h)
    return total


def mu_coon(q, n):
    if q == 1:
        return F(n)
    return (q**n - 1) / (q - 1)


def main():
    # Test multiple q values: q < 1, q > 1, and even negative q!
    qs = [F(1, 2), F(2, 3), F(3, 2), F(2), F(3), F(-1, 2), F(-2)]
    test_pts = [(F(3, 11), F(-5, 7)), (F(-2, 5), F(7, 13)), (F(0), F(1))]
    top = 4

    for q in qs:
        mus = [mu_coon(q, n) for n in range(top + 1)]
        mismatches_dropped = []
        ratio_ok_kept = True
        for a, d, h in product(range(top + 1), repeat=3):
            lhs_list = [bcr_double_residue(q, a, h, -mus[d], u, v, True) for u, v in test_pts]
            rhs_list = [bcr_double_residue(q, d, h, -mus[a], v, u, True) for u, v in test_pts]
            eq = (lhs_list == rhs_list)
            if eq != (a + d >= h):
                mismatches_dropped.append((a, d, h, eq, a + d >= h))

            # Also check with q^(a+h) kept: for a+d >= h, LHS/RHS should equal q^(a-d)
            if a + d >= h:
                for u, v in test_pts[:1]:
                    l_k = bcr_double_residue(q, a, h, -mus[d], u, v, False)
                    r_k = bcr_double_residue(q, d, h, -mus[a], v, u, False)
                    if l_k != q**(a - d) * r_k:
                        ratio_ok_kept = False

        # Also check degree bound and 4-point limit (h=0)
        g1_0 = bcr_double_residue(q, 1, 0, F(0), F(3), F(5), True)
        g1_1 = bcr_double_residue(q, 1, 0, F(1), F(3), F(5), True)
        t_val = g1_0 - g1_1  # since g1(Y) = 1 - t*Y
        print(f"q={str(q):>4s}: dropped_iff_(a+d>=h)={len(mismatches_dropped)==0}, "
              f"kept_ratio_q^(a-d)={ratio_ok_kept}, g1(0)={g1_0}, t={t_val}")
        if mismatches_dropped:
            print("  MISMATCHES:", mismatches_dropped[:5])

    # Check 4-point positivity (partial waves) for q > 1 vs q < 1 at level 2
    print("\nLevel-2 4-point residue rho_2(Y) = (1 - q*(1-(q-1)Y))*(1 - q^2*(1-(q-1)Y)) / ((1-q)(1-q^2)):")
    for q in [F(1, 2), F(1), F(2)]:
        # For q=1 use limit
        if q == 1:
            print("  q=1: rho_2(Y) = (1 - Y)(2 - Y)/2")
        else:
            # Evaluate at Y = 0, 1, 2 to recover a0 + a1*Y + a2*Y^2
            r0 = bcr_double_residue(q, 2, 0, F(0), F(0), F(0), True)
            r1 = bcr_double_residue(q, 2, 0, F(1), F(0), F(0), True)
            r2 = bcr_double_residue(q, 2, 0, F(2), F(0), F(0), True)
            a0 = r0
            a2 = (r2 - 2 * r1 + r0) / 2
            a1 = r1 - r0 - a2
            print(f"  q={q}: rho_2(Y) = {a0} + ({a1})*Y + ({a2})*Y^2")


if __name__ == "__main__":
    main()
