"""Independent check of Proposition 44(a) at n=6, 7: insertion rank of (1 + lam c_n X) A_n is n-1 (exact mod p)."""
import itertools
import random


def canonical_order(perm, n):
    idx = perm.index(1)
    cyc = perm[idx:] + perm[:idx]
    rev = (1,) + tuple(reversed(cyc[1:]))
    if cyc < rev:
        return cyc, 1
    return rev, (-1) ** n


def build_orderings(n):
    reps = []
    seen = {}
    for p in itertools.permutations(range(2, n + 1)):
        c, sg = canonical_order((1,) + p, n)
        if c not in seen:
            seen[c] = len(reps)
            reps.append(c)
    def lookup(perm):
        c, sg = canonical_order(perm, n)
        return seen[c], sg
    return reps, lookup


def random_s_mod_p(n, p, seed=29):
    rng = random.Random(seed)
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
    s[(n - 2, n - 1)] = s[(n - 1, n - 2)] = s_ab
    s[(n - 2, n)] = s[(n, n - 2)] = s_ac
    s[(n - 1, n)] = s[(n, n - 1)] = s_bc
    return s


def kk_bcj_nullspace_mod_p(n, s, reps, lookup, p):
    """Compute basis of V_n (dim (n-3)!) of solutions to U(1) decoupling & fundamental BCJ mod p."""
    num_ord = len(reps)
    # Build KK+BCJ equations in sparse form, solve for nullspace
    pivots = {}  # col -> dict(col -> val)
    for a in range(1, n + 1):
        rem = [x for x in range(1, n + 1) if x != a]
        m0 = rem[0]
        for perm in itertools.permutations(rem[1:]):
            if perm[0] > perm[-1]:
                continue
            ring = (m0,) + perm
            u1, bcj = {}, {}
            acc = 0
            for k in range(n - 1):
                if k > 0:
                    acc = (acc + s[(a, ring[k - 1])]) % p
                idx, sg = lookup(ring[:k] + (a,) + ring[k:])
                u1[idx] = (u1.get(idx, 0) + sg) % p
                bcj[idx] = (bcj.get(idx, 0) + sg * acc) % p
            for d_raw in (u1, bcj):
                d = {j: v for j, v in d_raw.items() if v != 0}
                while d:
                    col = min(d.keys())
                    if col in pivots:
                        fac = d[col]
                        for j, pv in pivots[col].items():
                            nv = (d.get(j, 0) - fac * pv) % p
                            if nv == 0:
                                d.pop(j, None)
                            else:
                                d[j] = nv
                    else:
                        inv = pow(d[col], p - 2, p)
                        pivots[col] = {j: (v * inv) % p for j, v in d.items()}
                        break
    # Back-substitute pivots into RREF
    piv_cols = sorted(pivots.keys())
    free_cols = [c for c in range(num_ord) if c not in pivots]
    # Reduce upper pivots by lower pivots
    for col in reversed(piv_cols):
        row = pivots[col]
        for j in sorted(row.keys()):
            if j > col and j in pivots and j in row:
                fac = row.pop(j)
                for k, pv in pivots[j].items():
                    nv = (row.get(k, 0) - fac * pv) % p
                    if nv == 0:
                        row.pop(k, None)
                    else:
                        row[k] = nv
    # Nullspace vectors: one per free_col
    V = [[0] * len(free_cols) for _ in range(num_ord)]
    for fi, fc in enumerate(free_cols):
        V[fc][fi] = 1
        for pc in piv_cols:
            if fc in pivots[pc]:
                V[pc][fi] = (-pivots[pc][fc]) % p
    return V


def rank_dense_mod_p(mat, p):
    A = [r[:] for r in mat]
    m, n = len(A), len(A[0])
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i][c] % p != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], p - 2, p)
        A[r] = [(x * inv) % p for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % p for j in range(n)]
        r += 1
    return r


def main():
    p = 1000000007
    lam = 314159
    for n in (6, 7):
        reps, lookup = build_orderings(n)
        s = random_s_mod_p(n, p, seed=29 + n)
        V = kk_bcj_nullspace_mod_p(n, s, reps, lookup, p)
        dimV = len(V[0])
        # Compute insertions of leg 1 into (2, 3, ..., n)
        ring = tuple(range(2, n + 1))
        ins_rows_V = []
        ins_rows_Vp = []
        for k in range(n - 1):
            ord_k = ring[:k] + (1,) + ring[k:]
            idx, sg = lookup(ord_k)
            row_v = [(sg * x) % p for x in V[idx]]
            ins_rows_V.append(row_v)
            # Apply X: sum over adjacent swaps m in ord_k of s^2 * V[swapped]
            xv = [0] * dimV
            for m in range(n):
                u, v = ord_k[m], ord_k[(m + 1) % n]
                lst = list(ord_k)
                lst[m], lst[(m + 1) % n] = v, u
                sidx, ssg = lookup(tuple(lst))
                wt = pow(s[(u, v)], 2, p)
                for col in range(dimV):
                    xv[col] = (xv[col] + wt * ssg * V[sidx][col]) % p
            row_vp = [(row_v[col] + lam * xv[col]) % p for col in range(dimV)]
            ins_rows_Vp.append(row_vp)
        rk0 = rank_dense_mod_p(ins_rows_V, p)
        rkp = rank_dense_mod_p(ins_rows_Vp, p)
        print(f"n={n}: dim(V)={dimV}, insertion rank of field theory = {rk0} (expected {n-3}), deformed = {rkp} (expected {n-1})")
        assert rk0 == n - 3 and rkp == n - 1


if __name__ == "__main__":
    main()
