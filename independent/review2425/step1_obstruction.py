"""Extract exact polynomial obstruction in r for 5-point pairing at levels <= 2."""
import sympy as sp
from step1_independent import solve_case, r

for s0 in [1, -1]:
    unknowns, n_eqs, sol, A, b_vec, F = solve_case(s0, use_h4=True, max_level=2, allow_c_zero=True, r_val=None)
    # Find left nullspace of A (rational vectors v(r) with v^T A = 0) and compute v^T b_vec
    # Actually just take rref of A.T or solve A.T * y = 0, or compute row reduction of [A | b]
    # Note A has 27 columns, all entries are integers (independent of r)!
    # Wait: check if A depends on r!
    has_r_in_A = any(r in e.free_symbols for e in A)
    print(f"s0={s0:+d}: A depends on r? {has_r_in_A}")
    # Since A is constant integer matrix, compute left nullspace over Q cleanly!
    null_A_T = A.T.nullspace()
    obstructions = []
    for v in null_A_T:
        val = sp.factor(sp.cancel((v.T * b_vec)[0]))
        if val != 0:
            obstructions.append(val)
    # Get GCD of numerators of obstructions to find exact common zeros in r!
    nums = [sp.numer(o) for o in obstructions]
    g = nums[0]
    for n in nums[1:]:
        g = sp.gcd(g, n)
    print(f"  Number of non-zero left-nullspace obstructions: {len(obstructions)}")
    print(f"  GCD of all obstruction numerators: {sp.factor(g)}")
    print(f"  Sample factored obstructions: {list(set(obstructions))[:10]}")
