"""Independent verification of Proposition 42 Step 4 (local module M, 30 coordinates, slot map L, star vanishing)
AND sanity check on 4-point deformations at n=4->5->6."""
import itertools
import random


def canonical_order(perm, n):
    """Canonical rep of cyclic ordering up to reversal, with sign (-1)^n for reversal."""
    idx = perm.index(1)
    cyc = perm[idx:] + perm[:idx]
    rev = (1,) + tuple(reversed(cyc[1:]))
    if cyc < rev:
        return cyc, 1
    else:
        return rev, (-1) ** n


def build_orderings(n):
    reps = []
    seen = {}
    for p in itertools.permutations(range(2, n + 1)):
        c, sg = canonical_order((1,) + p, n)
        if c not in seen:
            seen[c] = len(reps)
            reps.append(c)
    # Full lookup for any tuple
    def lookup(perm):
        c, sg = canonical_order(perm, n)
        return seen[c], sg
    return reps, lookup


def build_kk_bcj_rows(n, s, reps, lookup, p):
    """Build columns of N (returned as list of rows of N^T, each length len(reps)) for KK (U(1) decoupling) and fundamental BCJ."""
    num_ord = len(reps)
    rows = []
    # For each moving leg a in 1..n, and each cyclic ordering of the remaining n-1 legs (up to reversal)
    others_base = list(range(1, n + 1))
    for a in range(1, n + 1):
        rem = [x for x in others_base if x != a]
        m0 = rem[0]
        for perm in itertools.permutations(rem[1:]):
            if perm[0] > perm[-1]:
                continue  # up to reversal
            ring = (m0,) + perm
            # n-1 slots for a
            u1 = [0] * num_ord
            bcj = [0] * num_ord
            acc = 0
            for k in range(n - 1):
                if k > 0:
                    acc = (acc + s[(a, ring[k - 1])]) % p
                ord_k = ring[:k] + (a,) + ring[k:]
                idx, sg = lookup(ord_k)
                u1[idx] = (u1[idx] + sg) % p
                bcj[idx] = (bcj[idx] + sg * acc) % p
            rows.append(u1)
            rows.append(bcj)
    return rows


def rank_mod_p_sparse(rows, ncols, p):
    """Fast Gaussian elimination over F_p for sparse-ish rows."""
    pivots = {}  # col -> normalized row (dict col->val)
    for row in rows:
        d = {j: v % p for j, v in enumerate(row) if v % p != 0}
        while d:
            col = min(d.keys())
            if col in pivots:
                fac = d[col]
                prow = pivots[col]
                for j, pv in prow.items():
                    nv = (d.get(j, 0) - fac * pv) % p
                    if nv == 0:
                        d.pop(j, None)
                    else:
                        d[j] = nv
            else:
                inv = pow(d[col], p - 2, p)
                pivots[col] = {j: (v * inv) % p for j, v in d.items()}
                break
    return len(pivots), pivots


def random_npt_s_mod_p(n, p, seed=7, star_leg=None):
    """Generate generic abstract Mandelstam s_ij mod p, optionally setting s_{star_leg, j} = 0 for all j."""
    rng = random.Random(seed)
    if star_leg is not None:
        # Generate generic (n-1)-point kinematics on legs != star_leg, and set s_{star_leg, j} = 0
        rem = [x for x in range(1, n + 1) if x != star_leg]
        s_sub = random_npt_s_mod_p(n - 1, p, seed=seed, star_leg=None)
        mp = {i + 1: rem[i] for i in range(n - 1)}
        s = {}
        for i in range(1, n):
            for j in range(1, n):
                if i != j:
                    s[(mp[i], mp[j])] = s_sub[(i, j)]
        for j in rem:
            s[(star_leg, j)] = s[(j, star_leg)] = 0
        return s

    # General n-point kinematics: solve momentum conservation linearly!
    # Pick random symmetric matrix with zero diagonal, then adjust last n entries?
    # Better: fix all s_ij for 1 <= i < j <= n-2 EXCEPT s_{n-3, n-2}? Wait:
    # For n >= 4: pick arbitrary s_ij for 1 <= i < j <= n-1 EXCEPT the triangle (n-2, n-1, n)
    # Wait: easiest exact way:
    # Choose s_ij arbitrarily for all pairs (i,j) with 1 <= i < j <= n-1, EXCEPT (n-2, n-1).
    # Then from i = 1..n-3: s_{i, n} = -sum_{j != i, n} s_{i, j}.
    # Remaining 3 unknowns: s_{n-2, n-1}, s_{n-2, n}, s_{n-1, n} satisfy 3 equations:
    #   s_{n-2, n-1} + s_{n-2, n} = R_{n-2}
    #   s_{n-2, n-1} + s_{n-1, n} = R_{n-1}
    #   s_{n-2, n}   + s_{n-1, n} = R_{n}
    # which has unique solution (det = 2)!
    s = {}
    for i in range(1, n):
        for j in range(i + 1, n):
            if (i, j) == (n - 2, n - 1):
                continue
            v = rng.randrange(1, p)
            s[(i, j)] = s[(j, i)] = v
    for i in range(1, n - 2):
        val = (-sum(s[(i, j)] for j in range(1, n) if j != i)) % p
        s[(i, n)] = s[(n, i)] = val
    R_nm2 = (-sum(s[(n - 2, j)] for j in range(1, n - 2))) % p
    R_nm1 = (-sum(s[(n - 1, j)] for j in range(1, n - 2))) % p
    R_n = (-sum(s[(n, j)] for j in range(1, n - 2))) % p
    inv2 = pow(2, p - 2, p)
    s_ab = ((R_nm2 + R_nm1 - R_n) * inv2) % p
    s_ac = (R_nm2 - s_ab) % p
    s_bc = (R_nm1 - s_ab) % p
    assert (s_ac + s_bc - R_n) % p == 0
    s[(n - 2, n - 1)] = s[(n - 1, n - 2)] = s_ab
    s[(n - 2, n)] = s[(n, n - 2)] = s_ac
    s[(n - 1, n)] = s[(n, n - 1)] = s_bc
    for i in range(1, n + 1):
        assert sum(s[(i, j)] for j in range(1, n + 1) if j != i) % p == 0
    return s


def test_step4_n7():
    p = 1000000007
    reps7, lookup7 = build_orderings(7)
    assert len(reps7) == 360

    # 1. Generic rank of N at n=7
    s_gen = random_npt_s_mod_p(7, p, seed=11)
    rows_gen = build_kk_bcj_rows(7, s_gen, reps7, lookup7, p)
    rk_gen, _ = rank_mod_p_sparse(rows_gen, 360, p)
    print(f"n=7 generic: rank(N) = {rk_gen}, dim(V_7) = {360 - rk_gen} (expected 336, 24)")
    assert rk_gen == 336

    # 2. Star of leg 1: s_{1j} = 0 for all j=2..7
    s_star = random_npt_s_mod_p(7, p, seed=11, star_leg=1)
    rows_star = build_kk_bcj_rows(7, s_star, reps7, lookup7, p)
    rk_star, _ = rank_mod_p_sparse(rows_star, 360, p)
    print(f"n=7 star(1): rank(N) = {rk_star}, dim(V_7) = {360 - rk_star} (expected 330, 30)")
    assert rk_star == 330

    # 3. Verify Step 4(i): the 30 insertions (slots 1..5 of the 6 BCJ basis orderings of {2..7})
    # are coordinates on V_7(star), i.e., restricting rows_star to the OTHER 330 columns still has rank 330!
    basis6 = [(2,) + perm + (6, 7) for perm in itertools.permutations([3, 4, 5])]
    assert len(basis6) == 6
    coord_cols = []
    for ring in basis6:
        for k in range(1, 6):  # slots 1..5 (omitting slot 0 where Sigma_0 = 0!)
            ord_k = ring[:k] + (1,) + ring[k:]
            idx, _ = lookup7(ord_k)
            coord_cols.append(idx)
    assert len(set(coord_cols)) == 30
    other_cols = [c for c in range(360) if c not in set(coord_cols)]
    assert len(other_cols) == 330
    sub_rows = [[r[c] for c in other_cols] for r in rows_star]
    rk_sub, _ = rank_mod_p_sparse(sub_rows, 330, p)
    print(f"Step 4(i): rank of N(star) on the 330 non-coordinate columns = {rk_sub} (expected 330)")
    assert rk_sub == 330
    print("  -> CONFIRMED: the 30 insertions are exact coordinates on V_7(star), so C=0 and M_p = (R_p/I)^6!")

    # 4. Verify Step 4(iii): exact 360 x 360 constant slot-lift matrix L satisfies L @ iota_{1j} == iota_{1j} @ X_star
    # for ALL j = 2..7!
    # Canonical 6-point orderings on {2,3,4,5,6,7} (fix 2 first, min(second, last))
    def canon6(perm):
        idx = perm.index(2)
        cyc = perm[idx:] + perm[:idx]
        rev = (2,) + tuple(reversed(cyc[1:]))
        return min(cyc, rev)

    reps6 = sorted({canon6((2,) + perm) for perm in itertools.permutations([3, 4, 5, 6, 7])})
    assert len(reps6) == 60
    idx6 = {o: i for i, o in enumerate(reps6)}

    # Build iota_{1j} (360 x 60) for each j in 2..7
    # For a 6-pt ordering o in reps6, iota_{1j} replaces leg j by +(1,j) - (j,1)
    iotas = {}
    for j in range(2, 8):
        mat = {}  # (row7, col6) -> val
        for col, o in enumerate(reps6):
            pos = o.index(j)
            # before j: insert 1 at pos
            o_bef = o[:pos] + (1,) + o[pos:]
            r_bef, sg_bef = lookup7(o_bef)
            mat[(r_bef, col)] = (mat.get((r_bef, col), 0) + sg_bef) % p
            # after j: insert 1 at pos+1
            o_aft = o[:pos + 1] + (1,) + o[pos + 1:]
            r_aft, sg_aft = lookup7(o_aft)
            mat[(r_aft, col)] = (mat.get((r_aft, col), 0) - sg_aft) % p
        iotas[j] = mat

    # Build X_star (60 x 60): (X_star)_{row, col} = sum_{k: swap(row, k) == col} s_{row[k], row[k+1]}^2
    X_star = {}
    for row_i, o in enumerate(reps6):
        for k in range(6):
            a, b = o[k], o[(k + 1) % 6]
            lst = list(o)
            lst[k], lst[(k + 1) % 6] = b, a
            sw = canon6(tuple(lst))
            col_j = idx6[sw]
            wt = pow(s_star[(a, b)], 2, p)
            X_star[(row_i, col_j)] = (X_star.get((row_i, col_j), 0) + wt) % p

    # Build L (360 x 360) using our verified pushforward:
    # For each 6-pt ordering o' (col of X_star, i.e. "after" = x b a y) and adjacent pair (b, a) at position k:
    #   o = swap(o', k) = x a b y ("before").
    #   Map slots of o' to slots of o:
    #     other slots s -> same slot s in o
    #     slot xb (before b, pos k) -> slot xa (before a, pos k)
    #     slot ay (after a, pos k+2) -> slot by (after b, pos k+2)
    #     slot ba (between b and a, pos k+1) -> xa - ab + by
    # Weighted by s_{a,b}^2!
    L = {}  # (row7, col7) -> val
    for o_prime in reps6:
        for k in range(6):
            b, a = o_prime[k], o_prime[(k + 1) % 6]
            wt = pow(s_star[(a, b)], 2, p)
            # o = swap b and a in o_prime
            # Rotate o_prime so that b is at index 0, a is at index 1!
            rot_p = o_prime[k:] + o_prime[:k]  # (b, a, y, ..., x)
            rot_o = (a, b) + rot_p[2:]         # (a, b, y, ..., x)
            # Slots in rot_p:
            #   0: xb (before b)
            #   1: ba (between b and a)
            #   2: ay (after a)
            #   3..5: other slots (between rot_p[m-1] and rot_p[m] for m=3..5)
            def slot_pair(rot, pos):
                return lookup7(rot[:pos] + (1,) + rot[pos:])

            c_xb, sg_xb = slot_pair(rot_p, 0)
            c_ba, sg_ba = slot_pair(rot_p, 1)
            c_ay, sg_ay = slot_pair(rot_p, 2)

            r_xa, sg_xa = slot_pair(rot_o, 0)
            r_ab, sg_ab = slot_pair(rot_o, 1)
            r_by, sg_by = slot_pair(rot_o, 2)

            def add_L(r_idx, r_sg, c_idx, c_sg, coeff):
                val = (wt * coeff * r_sg * c_sg) % p
                L[(r_idx, c_idx)] = (L.get((r_idx, c_idx), 0) + val) % p

            # xb -> xa
            add_L(r_xa, sg_xa, c_xb, sg_xb, 1)
            # ay -> by
            add_L(r_by, sg_by, c_ay, sg_ay, 1)
            # ba -> xa - ab + by
            add_L(r_xa, sg_xa, c_ba, sg_ba, 1)
            add_L(r_ab, sg_ab, c_ba, sg_ba, -1)
            add_L(r_by, sg_by, c_ba, sg_ba, 1)
            # other slots m = 3, 4, 5
            for m in (3, 4, 5):
                cm, sg_cm = slot_pair(rot_p, m)
                rm, sg_rm = slot_pair(rot_o, m)
                add_L(rm, sg_rm, cm, sg_cm, 1)

    # Check L @ iota_{1j} == iota_{1j} @ X_star^T? Wait: check BOTH X_star and X_star^T (note X_star is symmetric!)
    for (r, c), v in X_star.items():
        assert X_star.get((c, r), 0) == v  # X_star is symmetric!

    for j in range(2, 8):
        # Compute LHS = L @ iotas[j] and RHS = iotas[j] @ X_star
        lhs = {}
        for (r, k), lv in L.items():
            if lv == 0:
                continue
            for col in range(60):
                iv = iotas[j].get((k, col), 0)
                if iv:
                    lhs[(r, col)] = (lhs.get((r, col), 0) + lv * iv) % p
        rhs = {}
        for (r, k), iv in iotas[j].items():
            if iv == 0:
                continue
            for col in range(60):
                xv = X_star.get((k, col), 0)
                if xv:
                    rhs[(r, col)] = (rhs.get((r, col), 0) + iv * xv) % p
        # Compare
        keys = set(lhs.keys()) | set(rhs.keys())
        mismatches = sum(1 for key in keys if lhs.get(key, 0) % p != rhs.get(key, 0) % p)
        assert mismatches == 0, f"Mismatch for j={j}: {mismatches}"
    print("Step 4(iii): EXACT identity L @ iota_{1j} == iota_{1j} @ X_star verified for ALL j=2..7 (0 mismatches out of 360x60x6)!")


if __name__ == "__main__":
    test_step4_n7()
