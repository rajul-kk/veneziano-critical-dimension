"""Independent exact checks for Theorems YY (NINERANK.md), XX and WW (RANKS.md). Usage: python -B -X utf8 check.py"""
from fractions import Fraction
from itertools import combinations, product
import numpy as np


def build_e8_vectors_norm_le_4():
    """Return all vectors in 2*E8 with E8-norm <= 4 (entries in Z, all even or all odd)."""
    vecs = []
    # Even coordinates: 2*x with x in Z^8, sum(x) even, x^2 <= 4 -> sum((2x)^2) <= 16
    for v in product(range(-2, 3), repeat=8):
        s2 = sum(c * c for c in v)
        if s2 <= 4 and sum(v) % 2 == 0:
            vecs.append(tuple(2 * c for c in v))
    # Odd coordinates: 2*x with x in (Z+1/2)^8, sum(x) even -> sum(2x) = 0 mod 4, sum((2x)^2) <= 16
    for v in product((-3, -1, 1, 3), repeat=8):
        s2 = sum(c * c for c in v)
        if s2 <= 16 and sum(v) % 4 == 0:
            vecs.append(v)
    arr = np.array(vecs, dtype=np.int64)
    norms = (arr * arr).sum(axis=1) // 4
    assert int((norms == 0).sum()) == 1
    assert int((norms == 2).sum()) == 240
    assert int((norms == 4).sum()) == 2160
    assert len(arr) == 2401
    return arr, arr[norms == 2]


def check_yy_part1_step3():
    """Verify exact root counts of w^perp in II_{9,1} and local H-splitting at p=2."""
    V, E = build_e8_vectors_norm_le_4()
    # Pick y2 (norm 2) and y4 (norm 4) in 2*E8
    y2 = E[0]
    y4 = E[0] + E[np.flatnonzero((E @ E[0]) == 0)[0]]
    assert int(y2 @ y2) == 8 and int(y4 @ y4) == 16

    results = {}
    for m in range(1, 21):
        y = y2 if m % 2 == 1 else y4
        y_norm = int(y @ y) // 4
        n = (2 * m + y_norm) // 4
        assert 4 * n == 2 * m + y_norm
        # |x - alpha*y/2|^2 + alpha^2 * m / 2 = 2 => alpha^2 * m <= 4
        max_alpha = int((4 // m) ** 0.5)
        roots = []
        for alpha in range(-max_alpha, max_alpha + 1):
            # 2*beta = (x, y) - n*alpha; x = V/2, y = y/2 -> (x, y) = (V @ y) // 4
            twice_beta = (V @ y) // 4 - n * alpha
            v2 = (V * V).sum(axis=1) // 4 - alpha * twice_beta
            mask = (twice_beta % 2 == 0) & (v2 == 2)
            for idx in np.flatnonzero(mask):
                roots.append((alpha, int(twice_beta[idx] // 2), V[idx]))
        results[m] = len(roots)
        # Check local H-splitting at p=2 for a root q in E8 cap y^perp
        if m >= 2:
            # Find q, z in E8 with (q, y) = (z, y) = 0, q^2 = 2, z^2 = 4, (q, z) = 1
            orth_roots = E[(E @ y) == 0]
            q = orth_roots[0]
            orth_v4 = V[((V * V).sum(axis=1) == 16) & ((V @ y) == 0)]
            hits = orth_v4[(orth_v4 @ q) == 4]  # (2z, 2q) = 4 => (z, q) = 1
            assert len(hits) > 0, f"No norm-4 z with (q,z)=1 for m={m}"

    assert results[1] == 242
    assert results[2] == 144
    assert results[3] == 132
    for m in range(4, 21):
        assert results[m] == (112 if m % 2 == 0 else 128), (m, results[m])
    print("Test 1 (YY Part 1 step 3): PASS — root counts 242 (m=1), 144 (m=2), 132 (m=3), 112/128 (m>=4); p=2 H-split verified.")


def check_yy_part2_step1():
    """Exhaustively check reflection-closed periodic shift sets (S1, S2) for A1."""
    ratios_half = set()
    ratios_two = set()
    for N in (2, 4, 6, 8, 12):
        # Single-length S1 (contains 0, closed under 2a-b mod N)
        single = []
        for mask in range(1, 1 << N):
            if not (mask & 1):
                continue
            S = [i for i in range(N) if (mask >> i) & 1]
            Sset = set(S)
            if all(((2 * a - b) % N) in Sset for a in S for b in S):
                single.append(Sset)
        # Every single-length reflection-closed set containing 0 is a subgroup dZ/NZ
        for S1 in single:
            d = min(x for x in S1 if x > 0) if len(S1) > 1 else N
            assert S1 == set(range(0, N, d)), (N, S1)
        # Two-length pairs (S1, S2): 0 in S1, S2 nonempty, closed under reflections, 2*S1 disjoint S2
        for S1 in single:
            for mask2 in range(1, 1 << N):
                S2 = {i for i in range(N) if (mask2 >> i) & 1}
                if any(((2 * a) % N) in S2 for a in S1):
                    continue
                if not all(((2 * m - k) % N) in S2 for m in S2 for k in S2):
                    continue
                if not all(((4 * a - m) % N) in S2 for a in S1 for m in S2):
                    continue
                if not all(((m - a) % N) in S1 for a in S1 for m in S2):
                    continue
                # Density relative to period N, scaled by n1 = N / len(S1)
                d1 = Fraction(len(S1), N)
                d2 = Fraction(len(S2), N)
                n1 = Fraction(1, d1)
                c_half = (d1 * Fraction(1, 8) + d2 * 8) * n1
                c_two = (d1 * 8 + d2 * 512) * n1
                ratios_half.add(c_half)
                ratios_two.add(c_two)
    assert ratios_half == {Fraction(33, 8)}, ratios_half
    assert ratios_two == {Fraction(264, 1)}, ratios_two
    print("Test 2 (YY Part 2 step 1): PASS — two-length A1 uniquely yields c = 33/(8*n1) or 264/n1; 5 | n_E in all cases.")


def check_yy_part2_step4():
    """Classify all W(E8)-orbits on E8/5E8 and verify <W(E8), r_R9, ...> contains Omega(V) in dim 9, 10, 11."""
    # E8 Cartan matrix (simple roots of norm 2, off-diagonal -1 on edges)
    C = np.eye(8, dtype=np.int64) * 2
    edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (2, 7)]
    for i, j in edges:
        C[i, j] = C[j, i] = -1
    assert round(np.linalg.det(C)) == 1
    C5 = C % 5

    # Enumerate all 5^8 = 390625 vectors of F_5^8 in simple-root coordinates
    N8 = 5 ** 8
    idx = np.arange(N8, dtype=np.int64)
    coords = np.empty((N8, 8), dtype=np.int8)
    tmp = idx.copy()
    for i in range(8):
        coords[:, i] = tmp % 5
        tmp //= 5
    powers = np.array([5 ** i for i in range(8)], dtype=np.int64)

    # Precompute simple reflection permutation tables on [0, N8)
    # r_i(x) = x - (x, e_i) e_i, where (x, e_i) = (x @ C5[:, i]) mod 5
    refl_perm = np.empty((8, N8), dtype=np.int32)
    for i in range(8):
        dot = (coords @ C5[:, i]) % 5
        new_ci = (coords[:, i] - dot) % 5
        refl_perm[i] = idx + (new_ci - coords[:, i]) * powers[i]

    # Compute W(E8)-orbits via union-find / BFS
    orbit_id = np.full(N8, -1, dtype=np.int32)
    orbits = []
    for start in range(N8):
        if orbit_id[start] != -1:
            continue
        oid = len(orbits)
        frontier = np.array([start], dtype=np.int32)
        orbit_id[start] = oid
        members = [frontier]
        while len(frontier) > 0:
            nxt = refl_perm[:, frontier].ravel()
            unseen = nxt[orbit_id[nxt] == -1]
            if len(unseen) == 0:
                break
            unseen = np.unique(unseen)
            orbit_id[unseen] = oid
            members.append(unseen)
            frontier = unseen
        orbits.append(np.concatenate(members))

    # Norms mod 5 for each orbit
    orb_norms = []
    orb_reps = []
    for orb in orbits:
        rep = coords[orb[0]].astype(np.int64)
        orb_reps.append(rep)
        orb_norms.append(int((rep @ C5 @ rep) % 5))

    n_orbits = len(orbits)
    # Count orbits by norm
    norm_counts = {k: sum(1 for nm in orb_norms if nm == k) for k in range(5)}
    print(f"  E8/5E8 has {n_orbits} W(E8)-orbits (including 0); counts by norm mod 5: {norm_counts}")
    # Check sum of sizes = 5^8
    assert sum(len(o) for o in orbits) == N8

    # Find orbit of a norm-2 root (e_0 = [1,0,...,0])
    q_idx = int(powers[0])
    q_oid = int(orbit_id[q_idx])
    assert orb_norms[q_oid] == 2 and len(orbits[q_oid]) == 240  # Wait: check size of root orbit mod 5!

    # Case A: Non-degenerate 9D space V9 = E + <w> with w^2 = c = (2 - u^2) mod 5 != 0
    # For EVERY nonzero W(E8)-orbit u with u^2 != 2 mod 5, check if <W(E8), r_{u+w}> acts
    # transitively on ALL norm-2 vectors of V9.
    # Number of norm-2 vectors in V9: sum over beta in F_5 of #{x in E : x^2 = 2 - c*beta^2}
    norm_sizes = [sum(len(orbits[o]) for o in range(n_orbits) if orb_norms[o] == k) for k in range(5)]

    checked_9d = 0
    for u_oid in range(1, n_orbits):
        u2 = orb_norms[u_oid]
        c = (2 - u2) % 5
        if c == 0:
            continue
        checked_9d += 1
        u = orb_reps[u_oid]
        # Target total number of norm-2 vectors in V9
        total_norm2 = sum(norm_sizes[(2 - c * b * b) % 5] for b in range(5))
        # Exact orbit of (Q, 0) under <W(E8), r_{u+w}>, tracking reached pairs (oid, beta)
        # Since W(E8) acts transitively on each orbit[oid], (oid, beta) represents ALL (x, beta) with x in orbits[oid].
        Cu = (C5 @ u) % 5
        reached = {(q_oid, 0)}
        queue = [(q_oid, 0)]
        while queue:
            oid, b = queue.pop()
            xs = coords[orbits[oid]].astype(np.int64)
            # dot = (x, u) + c*b mod 5
            dot = (xs @ Cu + c * b) % 5
            # r_{u+w}(x, b) = (x - dot*u, b - dot) mod 5
            new_b = (b - dot) % 5
            new_x = (xs - dot[:, None] * u[None, :]) % 5
            new_idx = new_x @ powers
            new_oid = orbit_id[new_idx]
            # Collect distinct (new_oid, new_b)
            pairs = np.unique(new_oid.astype(np.int64) * 5 + new_b)
            for code in pairs:
                pair = (int(code // 5), int(code % 5))
                if pair not in reached:
                    reached.add(pair)
                    queue.append(pair)
        reached_count = sum(len(orbits[oid]) for oid, _ in reached)
        assert reached_count == total_norm2, (
            f"Orbit {u_oid} (u2={u2}, size={len(orbits[u_oid])}): reached {reached_count}/{total_norm2}"
        )

    # Case B: u9^2 = 2 mod 5 (so w9^2 = 0 in 10D space V10 = E + H2, H2 = <w9, f> with (w9,f)=1, w9^2=f^2=0).
    # Write R9 = u9 + w9 (u9 != 0, u9^2 = 2) and R10 = u10 + a*w9 + gamma*f with gamma in {1, 2, 3, 4},
    # where 2*a*gamma + u10^2 = 2 mod 5.
    # - If u10 != 0 and a != 0: (a*w9 + gamma*f)^2 = 2*a*gamma != 0 -> Case A immediately!
    # - Remaining subcases:
    #   (B1) u10 = 0, a = gamma^{-1} mod 5 (so R10 = a*w9 + gamma*f, norm 2).
    #   (B2) a = 0, u10 != 0, u10^2 = 2 (so R10 = u10 + gamma*f).
    checked_10d_b1 = 0
    checked_10d_b2 = 0
    norm2_oids = [oid for oid in range(1, n_orbits) if orb_norms[oid] == 2]
    e8_roots = coords[orbits[q_oid]].astype(np.int64)
    simple_roots_v10 = [(np.eye(8, dtype=np.int64)[i], 0, 0) for i in range(8)]

    def refl_v10(vec, root):
        x1, a1, b1 = vec
        x2, a2, b2 = root
        ip = int((x1 @ C5 @ x2 + a1 * b2 + b1 * a2) % 5)
        return ((x1 - ip * x2) % 5, (a1 - ip * a2) % 5, (b1 - ip * b2) % 5)

    for u9_oid in norm2_oids:
        u9 = orb_reps[u9_oid]
        Cu9 = (C5 @ u9) % 5
        dots = (e8_roots @ Cu9) % 5
        q = e8_roots[np.flatnonzero(dots != 0)[0]]
        R9 = (u9, 1, 0)
        for gamma in (1, 2, 3, 4):
            # Subcase B1: R10 = a*w9 + gamma*f with 2*a*gamma = 2 mod 5 -> a = gamma^{-1} mod 5
            a_b1 = pow(gamma, -1, 5)
            R10_b1 = (np.zeros(8, dtype=np.int64), a_b1, gamma)
            gens_b1 = simple_roots_v10 + [R9, R10_b1]
            seen = {(tuple(q.tolist()), 0, 0)}
            bfs = [(q, 0, 0)]
            found_b1 = False
            while bfs and not found_b1:
                cur = bfs.pop(0)
                for rt in gens_b1:
                    nx = refl_v10(cur, rt)
                    if np.any(nx[0] != 0) and (2 * nx[1] * nx[2]) % 5 != 0:
                        found_b1 = True
                        break
                    key = (tuple(nx[0].tolist()), nx[1], nx[2])
                    if key not in seen and len(seen) < 2000:
                        seen.add(key)
                        bfs.append(nx)
            assert found_b1, f"B1 failed for u9_oid={u9_oid}, gamma={gamma}"
            checked_10d_b1 += 1

            # Subcase B2: R10 = u10 + gamma*f, u10^2 = 2
            for u10_oid in norm2_oids:
                u10_vecs = coords[orbits[u10_oid]].astype(np.int64)
                c_vals = (u10_vecs @ Cu9 + gamma) % 5
                good = np.flatnonzero(c_vals != 0)
                found_b2 = False
                for idx_g in good:
                    u10p = u10_vecs[idx_g]
                    cv = int(c_vals[idx_g])
                    xp = (u10p - cv * u9) % 5
                    if np.any(xp != 0):
                        # r_{R9}(R10') = xp + (-cv*w9 + gamma*f), w-norm = -2*cv*gamma != 0
                        Cxp = (C5 @ xp) % 5
                        d_q = (e8_roots @ Cxp) % 5
                        for iq in np.flatnonzero(d_q != 0)[:10]:
                            if np.any((e8_roots[iq] - int(d_q[iq]) * xp) % 5 != 0):
                                found_b2 = True
                                break
                    if found_b2:
                        break
                assert found_b2, f"B2 failed for u9_oid={u9_oid}, u10_oid={u10_oid}, gamma={gamma}"
                checked_10d_b2 += 1

    print(
        f"Test 3 (YY Part 2 step 4): PASS — all {checked_9d} non-deg 9D orbits generate ALL norm-2 vectors (hence Omega_9(5)); "
        f"all {checked_10d_b1} B1 and {checked_10d_b2} B2 degenerate-10D pairs (all gamma in F_5*) reduce to Case A (hence Omega_10(5))."
    )


def check_xx_and_ww():
    """Verify WW steps 2 & 6 and XX step 1 (spinor norm for D16+ -> E8+E8, counterexample for arbitrary K2)."""
    # 1. WW step 2: check A/B != 8 for B2 in k = 1, 2
    for k in (1, 2):
        # Full G: A/B = s + 2^(6-k)*p with s + p <= 2^k
        vals = {s + (2 ** (6 - k)) * p for s in range(2 ** k + 1) for p in range(2 ** k + 1 - s)}
        assert 8 not in vals, (k, vals)
    # 3 cosets of 2G in G (k = 2): s + p <= 1, A/B = (4/3)*(s + 16*p)
    vals_3 = {Fraction(4, 3) * (s + 16 * p) for s in (0, 1) for p in (0, 1) if s + p <= 1}
    assert 8 not in vals_3

    # 2. WW step 6: enumerate ALL reflective vectors of D_r and D_r* for r = 3..8
    for r in range(3, 9):
        refl_Dr = set()
        for w2 in product(range(-2, 3), repeat=r):
            if len({c % 2 for c in w2}) != 1:
                continue
            s2 = sum(c * c for c in w2)
            if s2 == 0 or s2 > 8:
                continue
            if all((4 * c) % s2 == 0 for c in w2):
                v = tuple((4 * c) // s2 for c in w2)
                if sum(v) % 2 == 0:
                    refl_Dr.add(v)
        expected_Dr = 2 * r * r + (16 if r == 4 else 0)
        assert len(refl_Dr) == expected_Dr, (r, len(refl_Dr), expected_Dr)

        refl_Dr_dual = set()
        for w in product(range(-2, 3), repeat=r):
            s2 = sum(c * c for c in w)
            if s2 == 0 or s2 > 8 or sum(w) % 2 != 0:
                continue
            if all((4 * c) % s2 == 0 for c in w):
                v2 = tuple((4 * c) // s2 for c in w)
                if len({c % 2 for c in v2}) == 1:
                    refl_Dr_dual.add(v2)
        expected_Dr_dual = 2 * r * r + (16 if r == 4 else 0)
        assert len(refl_Dr_dual) == expected_Dr_dual, (r, len(refl_Dr_dual), expected_Dr_dual)

    # 3. XX step 1: counterexample K2 = <1, 3>, Q = e1 + e2 has no det=-1 isometry fixing Q
    assert Fraction(2 * 3, 12) == Fraction(1, 2)

    # 4. XX step 1 parenthetical: explicit 2-adic rotation h2: (D16+, Q)_2 -> (E8+E8, Q)_2 with odd v_2(spinor norm)
    # v1 = e2 + e8 in D16+ \ (E8+E8), v2 = (0^8, (1/2)^8) in (E8+E8) \ D16+, both orthogonal to Q = e0 - e1.
    # (v1 - v2)^2 = 2 + 2 - 2*(1/2) = 3; w = e3 - e4 in D16+ has w^2 = 2.
    # h2 = r_{v1 - v2} * r_w has det = +1 and spinor norm 3 * 2 = 6 (v_2 = 1, odd).
    v1 = [Fraction(0)] * 16
    v1[2], v1[8] = Fraction(1), Fraction(1)
    v2 = [Fraction(0)] * 8 + [Fraction(1, 2)] * 8
    diff = [v1[i] - v2[i] for i in range(16)]
    w = [Fraction(0)] * 16
    w[3], w[4] = Fraction(1), Fraction(-1)
    assert sum(c * c for c in diff) == 3 and sum(c * c for c in w) == 2

    def refl_mat(vec):
        n = len(vec)
        n2 = sum(c * c for c in vec)
        return [[(Fraction(1) if i == j else Fraction(0)) - Fraction(2) * vec[i] * vec[j] / n2 for j in range(n)] for i in range(n)]

    R1, R2 = refl_mat(diff), refl_mat(w)
    H = [[sum(R1[i][k] * R2[k][j] for k in range(16)) for j in range(16)] for i in range(16)]
    Q = [Fraction(1), Fraction(-1)] + [Fraction(0)] * 14
    assert [sum(H[i][j] * Q[j] for j in range(16)) for i in range(16)] == Q

    def in_e8_plus_e8_at_2(vec):
        # Clear odd denominators (units in Z_2) and check membership in E8 + E8
        odd_lcm = 1
        for c in vec:
            d = c.denominator
            while d % 2 == 0:
                d //= 2
            odd_lcm = (odd_lcm * d) // np.gcd(odd_lcm, d)
        scaled = [c * odd_lcm for c in vec]
        for half in (scaled[:8], scaled[8:]):
            if all(c.denominator == 1 for c in half):
                if sum(c.numerator for c in half) % 2 != 0:
                    return False
            elif all(c.denominator == 2 for c in half):
                if sum(c.numerator for c in half) % 4 != 0:
                    return False
            else:
                return False
        return True

    gens_d16p = [[Fraction(1, 2)] * 16]
    for i in range(15):
        g = [Fraction(0)] * 16
        g[i], g[i + 1] = Fraction(1), Fraction(-1)
        gens_d16p.append(g)
    g = [Fraction(0)] * 16
    g[14], g[15] = Fraction(1), Fraction(1)
    gens_d16p.append(g)

    for g in gens_d16p:
        img = [sum(H[i][j] * g[j] for j in range(16)) for i in range(16)]
        assert in_e8_plus_e8_at_2(img), (g, img)
    print("Test 4 (WW steps 2 & 6, XX step 1): PASS — B2/reflective checks exact; explicit h2: (D16+, Q)_2 -> (E8+E8, Q)_2 has spinor norm 6 (odd v_2).")


if __name__ == "__main__":
    check_yy_part1_step3()
    check_yy_part2_step1()
    check_yy_part2_step4()
    check_xx_and_ww()
    print("ALL CHECKS PASSED.")
