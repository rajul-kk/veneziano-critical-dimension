"""Independent verification of Proposition 42 Step 3: exact stratum enumeration & CDO check."""
import itertools
import random
import time


def random_6pt_kinematics_mod_p(p, seed=101):
    """Generic 6-point kinematics for (P, 3, 4, 5, 6, 7) with P^2 = 0, labels 0=P, 3..7."""
    rng = random.Random(seed)
    # Use the 9 independent variables for 6 legs (P=1, 3=2, 4=3, 5=4, 6=5, 7=6)
    w3, w4, w5, w6 = [rng.randrange(1, p) for _ in range(4)]
    w7 = (-w3 - w4 - w5 - w6) % p
    s34, s45, s56, s67, s73 = [rng.randrange(1, p) for _ in range(5)]
    r3 = (-w3 - s73 - s34) % p
    r4 = (-w4 - s34 - s45) % p
    r5 = (-w5 - s45 - s56) % p
    r6 = (-w6 - s56 - s67) % p
    r7 = (-w7 - s67 - s73) % p
    inv2 = pow(2, p - 2, p)
    s35 = ((r3 - r6 + r4 - r7 + r5) * inv2) % p
    s36 = (r3 - s35) % p
    s46 = (r6 - s36) % p
    s47 = (r4 - s46) % p
    s57 = (r7 - s47) % p
    assert (s57 + s35 - r5) % p == 0

    s = {}
    vals = {
        (0, 3): w3, (0, 4): w4, (0, 5): w5, (0, 6): w6, (0, 7): w7,
        (3, 4): s34, (4, 5): s45, (5, 6): s56, (6, 7): s67, (3, 7): s73,
        (3, 5): s35, (3, 6): s36, (4, 6): s46, (4, 7): s47, (5, 7): s57,
    }
    for (a, b), v in vals.items():
        s[(a, b)] = s[(b, a)] = v
    # Check momentum conservation for all 6 legs
    legs = [0, 3, 4, 5, 6, 7]
    for a in legs:
        assert sum(s[(a, b)] for b in legs if b != a) % p == 0
    return s


def rref_mod_p(rows, ncols, p):
    """Return canonical RREF of augmented matrix rows (last col is rhs) mod p, or None if inconsistent."""
    A = [r[:] for r in rows]
    m = len(A)
    piv_row = 0
    for col in range(ncols):
        piv = None
        for i in range(piv_row, m):
            if A[i][col] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[piv_row], A[piv] = A[piv], A[piv_row]
        inv = pow(A[piv_row][col], p - 2, p)
        A[piv_row] = [(x * inv) % p for x in A[piv_row]]
        for i in range(m):
            if i != piv_row and A[i][col] != 0:
                fac = A[i][col]
                A[i] = [(A[i][j] - fac * A[piv_row][j]) % p for j in range(ncols + 1)]
        piv_row += 1
    # Check consistency
    for i in range(piv_row, m):
        if A[i][ncols] != 0:
            return None
    return tuple(tuple(A[i]) for i in range(piv_row))


def hyperplane_contains_flat(eq, flat_rref, p):
    """Check if linear equation eq (len 5: a0..a3, rhs) is in row span of flat_rref."""
    # Reduce eq by flat_rref
    v = list(eq)
    for row in flat_rref:
        # find pivot col
        for col in range(4):
            if row[col] == 1:
                if v[col] != 0:
                    fac = v[col]
                    v = [(v[j] - fac * row[j]) % p for j in range(5)]
                break
    return all(x == 0 for x in v)


def check_cdo_triple(vanishing_channels):
    """Given set of vanishing channels (each a frozenset of {1..7}, 2 <= |I| <= 5),
    check if there exist distinct a, b, m in {1..7} such that NO vanishing channel
    has {a, b} on one side and m on the other.
    """
    all_legs = frozenset(range(1, 8))
    # Normalize each channel as a pair (I, all_legs - I)
    pairs = [(I, all_legs - I) for I in vanishing_channels]
    for a, b in itertools.combinations(range(1, 8), 2):
        for m in range(1, 8):
            if m == a or m == b:
                continue
            ok = True
            for I, Ic in pairs:
                if (a in I and b in I and m in Ic) or (a in Ic and b in Ic and m in I):
                    ok = False
                    break
            if ok:
                return (a, b, m)
    return None


def enumerate_strata(seed=101):
    t0 = time.time()
    p = 1000000007
    s6 = random_6pt_kinematics_mod_p(p, seed=seed)

    # 30 proper nonempty subsets S of {3,4,5,6,7}
    # Variables: x3, x4, x5, x6 (indices 0,1,2,3); x7 = -(x3+x4+x5+x6)
    # Equation: sum_{j in S} x_j = -c_S (mod p)
    subsets = []
    eqs = []
    for r in range(1, 5):
        for comb in itertools.combinations([3, 4, 5, 6, 7], r):
            S = frozenset(comb)
            # c_S = sum_{a<b in S} s6[a,b]
            cS = 0
            cl = list(comb)
            for i in range(len(cl)):
                for j in range(i + 1, len(cl)):
                    cS = (cS + s6[(cl[i], cl[j])]) % p
            coeffs = [0, 0, 0, 0]
            for j in comb:
                if j <= 6:
                    coeffs[j - 3] = (coeffs[j - 3] + 1) % p
                else:
                    for k in range(4):
                        coeffs[k] = (coeffs[k] - 1) % p
            rhs = (-cS) % p
            subsets.append(S)
            eqs.append(coeffs + [rhs])
    assert len(subsets) == 30

    # Compute flats by codimension 0, 1, 2, 3, 4
    # Store dict: mask -> rref
    by_codim = [{} for _ in range(5)]
    empty_rref = ()
    by_codim[0][0] = empty_rref

    # Closure helper
    def closure_mask(rref):
        mask = 0
        for idx, eq in enumerate(eqs):
            if hyperplane_contains_flat(eq, rref, p):
                mask |= (1 << idx)
        return mask

    # Codim 1
    for idx, eq in enumerate(eqs):
        rr = rref_mod_p([eq], 4, p)
        assert rr is not None and len(rr) == 1
        m = closure_mask(rr)
        by_codim[1][m] = rr

    # Codim 2, 3, 4
    for codim in [2, 3, 4]:
        seen_rref = {}
        for prev_mask, prev_rr in by_codim[codim - 1].items():
            for idx in range(30):
                if (prev_mask >> idx) & 1:
                    continue
                rr = rref_mod_p(list(prev_rr) + [eqs[idx]], 4, p)
                if rr is None:
                    continue
                assert len(rr) == codim
                if rr not in seen_rref:
                    seen_rref[rr] = closure_mask(rr)
        for rr, m in seen_rref.items():
            by_codim[codim][m] = rr

    counts = [len(d) for d in by_codim]
    total = sum(counts)
    print(f"Seed {seed}: flats by codim 0..4 = {counts}, total = {total} (in {time.time()-t0:.2f}s)")

    # Symmetry group S_5 x Z_2 acting on the 30 subsets S:
    # perm pi on {3,4,5,6,7} maps S -> pi(S)
    # swap 1 <-> 2 maps channel {1} cup S (comp {2} cup S^c) -> {2} cup S (comp {1} cup S^c), i.e., S -> S^c!
    all5 = frozenset([3, 4, 5, 6, 7])
    sub_to_idx = {S: i for i, S in enumerate(subsets)}
    sym_maps = []
    for perm in itertools.permutations([3, 4, 5, 6, 7]):
        mp = dict(zip([3, 4, 5, 6, 7], perm))
        for flip in (False, True):
            idx_map = []
            for S in subsets:
                T = frozenset(mp[x] for x in S)
                if flip:
                    T = all5 - T
                idx_map.append(sub_to_idx[T])
            sym_maps.append(idx_map)
    assert len(sym_maps) == 240

    # Group all masks into orbits and check CDO on one rep per orbit
    all_masks = set()
    for d in by_codim:
        all_masks.update(d.keys())
    assert len(all_masks) == total

    visited = set()
    orbits = []
    failed_cdo = []
    for mask in sorted(all_masks):
        if mask in visited:
            continue
        # Generate orbit
        orb = set()
        for idx_map in sym_maps:
            nm = 0
            tmp = mask
            i = 0
            while tmp:
                if tmp & 1:
                    nm |= (1 << idx_map[i])
                tmp >>= 1
                i += 1
            orb.add(nm)
        visited.update(orb)
        orbits.append((mask, len(orb)))

        # Check CDO on this representative
        van = [frozenset([1, 2])]
        for i in range(30):
            if (mask >> i) & 1:
                van.append(frozenset([1]) | subsets[i])
        trip = check_cdo_triple(van)
        if trip is None:
            failed_cdo.append((mask, len(orb), [sorted(list(subsets[i])) for i in range(30) if (mask >> i) & 1]))

    print(f"Total orbits under S_5 x Z_2: {len(orbits)} (sum of orbit sizes = {sum(sz for _, sz in orbits)})")
    print(f"Orbits failing CDO: {len(failed_cdo)}")
    for mask, sz, subs in failed_cdo:
        print(f"  orbit size {sz}, vanishing S's ({len(subs)}): {subs}")
    # Also count orbits under S_5 ONLY (without 1 <-> 2 swap)
    s5_maps = sym_maps[::2]
    vis5 = set()
    n_orb_s5 = 0
    for mask in sorted(all_masks):
        if mask in vis5:
            continue
        for idx_map in s5_maps:
            nm = 0
            tmp = mask
            i = 0
            while tmp:
                if tmp & 1:
                    nm |= (1 << idx_map[i])
                tmp >>= 1
                i += 1
            vis5.add(nm)
        n_orb_s5 += 1
    print(f"Total orbits under S_5 only (not swapping 1<->2): {n_orb_s5}")


if __name__ == "__main__":
    enumerate_strata(seed=101)
    enumerate_strata(seed=202)
