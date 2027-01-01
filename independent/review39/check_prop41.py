"""Independent verification of Proposition 41(b) and 41(d) (Item 5)."""
import itertools
import sympy as sp


def canonical_order(perm):
    """Canonical representative of a cyclic ordering modulo reversal, fixing 1 first and min(second, last)."""
    idx = perm.index(1)
    cyc = perm[idx:] + perm[:idx]
    rev = (1,) + tuple(reversed(cyc[1:]))
    return min(cyc, rev)


def all_60_orderings(n=6):
    seen = set()
    for p in itertools.permutations(range(2, n + 1)):
        c = canonical_order((1,) + p)
        seen.add(c)
    return sorted(seen)


def planar_chords(order):
    """All planar channels (as frozensets of size 2 or 3 containing 1, or not containing 1 by canonicalizing)
    for a cyclic ordering of n=6 legs. Canonicalize each channel I as the side NOT containing 1 if |I|!=3,
    or the side containing 1 if |I|==3 (Wait: for |I|=2, canonicalize by size 2; for |I|=3, contain 1)."""
    n = len(order)
    chords = []
    for length in range(2, n - 1):
        for i in range(n):
            sub = frozenset(order[(i + k) % n] for k in range(length))
            comp = frozenset(order) - sub
            if len(sub) < len(comp):
                ch = sub
            elif len(comp) < len(sub):
                ch = comp
            else:
                ch = sub if 1 in sub else comp
            if ch not in chords:
                chords.append(ch)
    return chords


def compatible(c1, c2, all_legs):
    """Two channels are compatible iff one is subset of the other or disjoint (up to complements)."""
    for a in (c1, all_legs - c1):
        for b in (c2, all_legs - c2):
            if a.isdisjoint(b):
                return True
    return False


def planar_trees_n6(order):
    """Return list of triples of compatible planar chords (the 14 trivalent planar trees of a 6-gon)."""
    all_legs = frozenset(order)
    chords = planar_chords(order)
    trees = []
    for i in range(len(chords)):
        for j in range(i + 1, len(chords)):
            if not compatible(chords[i], chords[j], all_legs):
                continue
            for k in range(j + 1, len(chords)):
                if compatible(chords[i], chords[k], all_legs) and compatible(chords[j], chords[k], all_legs):
                    trees.append(frozenset([chords[i], chords[j], chords[k]]))
    assert len(trees) == 14
    return trees


def relative_sign_n6(order1, order2, tree):
    """Compute the exact relative sign (-1)^{flips} of a shared trivalent tree between two cyclic orderings.
    Build the 4 vertices of the trivalent tree directly from the 3 cuts, then compare cyclic orientation at each vertex.
    """
    # At each internal cut c in tree, the 6 legs split into two sides.
    # For a trivalent tree on 6 leaves, there are 4 internal vertices; each vertex has 3 incident half-edges
    # corresponding to 3 subsets partitioning {1..6}.
    all_legs = frozenset(range(1, 7))
    # Collect all 9 directed cuts (6 leaves + 3 internal edges, each as subset of legs on one side)
    # A vertex is a partition of all_legs into 3 nonempty sets A, B, C, each either a singleton or in tree/complement.
    allowed = {frozenset([i]) for i in range(1, 7)}
    for c in tree:
        allowed.add(c)
        allowed.add(all_legs - c)
    allowed_list = sorted(allowed, key=lambda s: (len(s), sorted(s)))
    verts = []
    for i in range(len(allowed_list)):
        A = allowed_list[i]
        for j in range(i + 1, len(allowed_list)):
            B = allowed_list[j]
            if not A.isdisjoint(B):
                continue
            C = all_legs - A - B
            if C in allowed and len(C) > 0:
                trip = tuple(sorted([A, B, C], key=lambda s: min(s)))
                if trip not in verts:
                    verts.append(trip)
    assert len(verts) == 4

    def vertex_orient(order, trip):
        # Each of A, B, C is contiguous in order; pick one representative index (the first occurrence after cutting)
        # Since A, B, C partition the circle into 3 contiguous arcs, just pick any element a in A, b in B, c in C!
        pos = {leg: idx for idx, leg in enumerate(order)}
        ia, ib, ic = pos[min(trip[0])], pos[min(trip[1])], pos[min(trip[2])]
        # Cyclic order of (ia, ib, ic) on circle: +1 if (ia < ib < ic) cyclically, else -1
        if (ia < ib < ic) or (ib < ic < ia) or (ic < ia < ib):
            return 1
        return -1

    sign = 1
    for v in verts:
        if vertex_orient(order1, v) != vertex_orient(order2, v):
            sign = -sign
    return sign


def random_kinematics_mod_p(n, p, seed=1):
    """Generate generic abstract Mandelstam s_ij mod prime p obeying sum_{j!=i} s_ij = 0."""
    import random
    rng = random.Random(seed)
    # Free variables: s_ij for 1 <= i < j <= n-1 EXCEPT s_{n-2,n-1}? Wait: n(n-3)/2 = 9 for n=6.
    # For n=6: use our Step 3 basis! (s12,s13,s14,s15, s23,s34,s45,s56,s62) mod p
    s12, s13, s14, s15 = [rng.randrange(1, p) for _ in range(4)]
    s16 = (-s12 - s13 - s14 - s15) % p
    s23, s34, s45, s56, s62 = [rng.randrange(1, p) for _ in range(5)]
    # Solve 5 diagonals: d24 + d52 = -(s12+s62+s23) = r2, etc.
    r2 = (-s12 - s62 - s23) % p
    r3 = (-s13 - s23 - s34) % p
    r4 = (-s14 - s34 - s45) % p
    r5 = (-s15 - s45 - s56) % p
    r6 = (-s16 - s56 - s62) % p
    inv2 = pow(2, p - 2, p)
    # 2*d24 = r2 - r5 + r3 - r6 + r4
    d24 = ((r2 - r5 + r3 - r6 + r4) * inv2) % p
    d52 = (r2 - d24) % p
    d35 = (r5 - d52) % p
    d63 = (r3 - d35) % p
    d46 = (r6 - d63) % p
    assert (d46 + d24 - r4) % p == 0

    s = {}
    vals = {
        (1, 2): s12, (1, 3): s13, (1, 4): s14, (1, 5): s15, (1, 6): s16,
        (2, 3): s23, (3, 4): s34, (4, 5): s45, (5, 6): s56, (2, 6): s62,
        (2, 4): d24, (2, 5): d52, (3, 5): d35, (3, 6): d63, (4, 6): d46,
    }
    for (i, j), v in vals.items():
        s[(i, j)] = s[(j, i)] = v
    # Check momentum conservation
    for i in range(1, 7):
        assert sum(s[(i, j)] for j in range(1, 7) if j != i) % p == 0
    return s


def channel_s(ch, s, p):
    legs = list(ch)
    tot = 0
    for i in range(len(legs)):
        for j in range(i + 1, len(legs)):
            tot = (tot + s[(legs[i], legs[j])]) % p
    return tot


def rank_mod_p(mat, p):
    """Exact matrix rank over F_p."""
    A = [row[:] for row in mat]
    m, n = len(A), len(A[0])
    r = 0
    for col in range(n):
        piv = None
        for i in range(r, m):
            if A[i][col] % p != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][col], p - 2, p)
        A[r] = [(x * inv) % p for x in A[r]]
        for i in range(m):
            if i != r and A[i][col] != 0:
                fac = A[i][col]
                A[i] = [(A[i][j] - fac * A[r][j]) % p for j in range(n)]
        r += 1
    return r


def main():
    p = 1000000007
    orders = all_60_orderings(6)
    assert len(orders) == 60
    idx_of = {o: i for i, o in enumerate(orders)}
    trees_of = {o: set(planar_trees_n6(o)) for o in orders}

    s = random_kinematics_mod_p(6, p, seed=17)

    # All 25 channels
    all_ch = []
    for comb in itertools.combinations(range(1, 7), 2):
        all_ch.append(frozenset(comb))
    for comb in itertools.combinations(range(2, 7), 2):
        all_ch.append(frozenset((1,) + comb))
    assert len(all_ch) == 25
    ch_val = {ch: channel_s(ch, s, p) for ch in all_ch}
    assert all(v != 0 for v in ch_val.values())

    # Compute c6 = prod s_I
    c6 = 1
    for v in ch_val.values():
        c6 = (c6 * v) % p

    # Pick 6 BCJ basis orderings: (1, perm(2,3,4), 5, 6)
    basis = [canonical_order((1,) + perm + (5, 6)) for perm in itertools.permutations([2, 3, 4])]
    assert len(basis) == 6

    # Build 60 x 6 matrix m0(alpha | rho)
    m0 = [[0] * 6 for _ in range(60)]
    for i, a in enumerate(orders):
        for j, b in enumerate(basis):
            common = trees_of[a] & trees_of[b]
            val = 0
            for tr in common:
                sgn = relative_sign_n6(a, b, tr)
                denom = 1
                for ch in tr:
                    denom = (denom * ch_val[ch]) % p
                term = pow(denom, p - 2, p)
                val = (val + sgn * term) % p
            m0[i][j] = val

    rk_m0 = rank_mod_p(m0, p)
    print(f"Rank of m0 (60 x 6): {rk_m0} (expected 6)")
    assert rk_m0 == 6

    # Check insertion rows of leg 1 into (2,3,4,5,6)
    ins_orders = [
        canonical_order((1, 2, 3, 4, 5, 6)),
        canonical_order((2, 1, 3, 4, 5, 6)),
        canonical_order((2, 3, 1, 4, 5, 6)),
        canonical_order((2, 3, 4, 1, 5, 6)),
        canonical_order((2, 3, 4, 5, 1, 6)),
    ]
    ins_idx = [idx_of[o] for o in ins_orders]
    rk_ins_m0 = rank_mod_p([m0[i] for i in ins_idx], p)
    print(f"Insertion rank of leg 1 in m0: {rk_ins_m0} (expected 3)")
    assert rk_ins_m0 == 3

    # Verify U(1) decoupling & fundamental BCJ on m0 insertions!
    # U(1): sum_k m0[ins_idx[k]] == 0
    for col in range(6):
        u1 = sum(m0[i][col] for i in ins_idx) % p
        assert u1 == 0
        # BCJ: sum_k Sigma_k m0[ins_idx[k]] == 0, Sigma = [0, s12, s12+s13, s12+s13+s14, s12+s13+s14+s15]
        sigs = [0, s[(1, 2)], (s[(1, 2)] + s[(1, 3)]) % p,
                (s[(1, 2)] + s[(1, 3)] + s[(1, 4)]) % p,
                (s[(1, 2)] + s[(1, 3)] + s[(1, 4)] + s[(1, 5)]) % p]
        bcj = sum(sigs[k] * m0[ins_idx[k]][col] for k in range(5)) % p
        assert bcj == 0
    print("Exact U(1) decoupling & fundamental BCJ verified on m0.")

    # Now test X_power(A)(alpha) = sum_k s_{a_k a_{k+1}}^power A(alpha with a_k <-> a_{k+1})
    lam = 1234567
    for power in [0, 1, 2]:
        m_prime = [[0] * 6 for _ in range(60)]
        for i, a in enumerate(orders):
            for col in range(6):
                xa = 0
                for k in range(6):
                    u, v = a[k], a[(k + 1) % 6]
                    lst = list(a)
                    lst[k], lst[(k + 1) % 6] = v, u
                    swapped = canonical_order(tuple(lst))
                    wt = pow(s[(u, v)], power, p)
                    xa = (xa + wt * m0[idx_of[swapped]][col]) % p
                m_prime[i][col] = (m0[i][col] + lam * c6 * xa) % p
        rk_all = rank_mod_p(m_prime, p)
        rk_ins = rank_mod_p([m_prime[i] for i in ins_idx], p)
        print(f"Power s^{power}: total rank = {rk_all}, insertion rank of leg 1 = {rk_ins}")
        if power == 2:
            assert rk_all == 6 and rk_ins == 5


if __name__ == "__main__":
    main()
