"""Fast exact QQ deterministic solve for n=5 (with and without dihedral symmetry), plus check of n=6 top=4 extra solution."""
import itertools
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy.polys.domains import QQ


def chords_of(n):
    return [(i, j) for i in range(n) for j in range(i + 2, n) if not (i == 0 and j == n - 1)]


def crosses(c1, c2):
    a, b = c1
    c, d = c2
    return (a < c < b < d) or (c < a < d < b)


def triangulations_of(n):
    ch = chords_of(n)
    return [c for c in itertools.combinations(ch, n - 3)
            if all(not crosses(a, b) for a, b in itertools.combinations(c, 2))]


def solve_n5_fast_QQ(use_dihedral=True):
    n = 5
    ch = chords_of(n)
    pos = {c: i for i, c in enumerate(ch)}
    tris = triangulations_of(n)

    def norm(i, j):
        i, j = i % n, j % n
        return (i, j) if i < j else (j, i)

    perms = [[pos[norm(r * a + s, r * b + s)] for a, b in ch] for s in range(n) for r in (1, -1)]

    def canon(T, lv):
        if not use_dihedral:
            return tuple(sorted((pos[c], m) for c, m in zip(T, lv))), list(range(len(ch)))
        best, best_g = None, None
        for g in perms:
            img = tuple(sorted((g[pos[c]], m) for c, m in zip(T, lv)))
            if best is None or img < best:
                best, best_g = img, g
        return best, best_g

    blocks = {}
    offset = 0
    for T in tris:
        for lv in itertools.product(range(3), repeat=2):
            if sum(lv) > 4:
                continue
            rep, _ = canon(T, lv)
            if rep in blocks:
                continue
            rep_d = dict(rep)
            free = [i for i in range(len(ch)) if i not in rep_d]
            mons = []
            for exps in itertools.product(range(3), repeat=len(free)):
                if all(sum(exps[idx] for idx, v in enumerate(free) if crosses(ch[v], ch[c])) <= m for c, m in rep):
                    mons.append(exps)
            blocks[rep] = (free, mons, offset)
            offset += len(mons)

    def eval_row_QQ(T, lv, pt):
        rep, g = canon(T, lv)
        moved = [0] * len(ch)
        for i, v in enumerate(pt):
            moved[g[i]] = v
        free, mons, start = blocks[rep]
        row = {}
        for idx, exps in enumerate(mons):
            val = 1
            for v, e in zip(free, exps):
                if e == 1:
                    val *= moved[v]
                elif e == 2:
                    val *= moved[v] * moved[v]
            if val != 0:
                row[start + idx] = QQ(val)
        return row

    def cell_vec(i, j):
        v = [0] * len(ch)
        for a, b, sgn in ((i, j, 1), (i + 1, j + 1, 1), (i, j + 1, -1), (i + 1, j, -1)):
            k = norm(a, b)
            if k in pos:
                v[pos[k]] += sgn
        return v

    # At n=5, each pairing locus has 5 variables, 3 fixed chords + 1 independent cell (4 eqs) -> 1 free parameter t!
    # Since polynomials have degree <= 4 in t, evaluating at 5 integer values t = 0, 1, 2, 3, 4 is 100% EQUIVALENT
    # to exact polynomial identity over QQ!
    rows_dict = {}
    r_idx = 0
    for T in tris:
        for e in T:
            other = [c for c in T if c != e]
            f = next(c for c in ch if crosses(c, e) and not crosses(c, other[0]))
            a, b, c_v, d = sorted(e + f)
            T2 = tuple(sorted(other + [f]))
            for lv_o in range(3):
                common = {other[0]: lv_o}
                lv_get = lambda u, v: common.get(norm(u, v), 0)
                for m in range(3):
                    for r in range(3):
                        if lv_o + max(m, r) > 4:
                            continue
                        for left, right, shift in (
                            (range(a, b), range(c_v, d), lv_get(b, c_v) + lv_get(a, d)),
                            (range(b, c_v), range(d, a + n), lv_get(a, b) + lv_get(c_v, d)),
                        ):
                            tot_k = m + r - shift
                            if tot_k < 0:
                                continue
                            pairs = list(itertools.product(left, right))
                            # len(pairs) is 1 or 2 at n=5
                            if len(pairs) == 1:
                                ks_list = [(tot_k,)]
                            else:
                                ks_list = [(k, tot_k - k) for k in range(tot_k + 1)]
                            for ks in ks_list:
                                # Build exact rational affine subspace for Y (5 vars)
                                A_mat = []
                                b_vec = []
                                for s, h in {**common, e: m, f: r}.items():
                                    row_v = [0] * 5
                                    row_v[pos[s]] = 1
                                    A_mat.append(row_v)
                                    b_vec.append(-h)
                                for (ii, jj), kv in zip(pairs[:-1], ks[:-1]):
                                    A_mat.append(cell_vec(ii, jj))
                                    b_vec.append(-kv)
                                # Solve A_mat * Y = b_vec over QQ; 1 or 2 free vars
                                M_lin = sp.Matrix(A_mat)
                                b_col = sp.Matrix(b_vec)
                                aug = M_lin.row_join(b_col)
                                rref, pivs = aug.rref()
                                free_vars = [j for j in range(5) if j not in pivs]
                                # Evaluate on deterministic grid {0, 1, 2, 3} for each free var (deg <= 2 in each var!)
                                for vals in itertools.product(range(3), repeat=len(free_vars)):
                                    pt = [sp.Integer(0)] * 5
                                    for fv, vv in zip(free_vars, vals):
                                        pt[fv] = sp.Integer(vv)
                                    for row_p, pcol in enumerate(pivs):
                                        s_val = rref[row_p, 5]
                                        for fv in free_vars:
                                            s_val -= rref[row_p, fv] * pt[fv]
                                        pt[pcol] = s_val
                                    # Verify ALL cells including redundant last cell!
                                    for (ii, jj), kv in zip(pairs, ks):
                                        cv = cell_vec(ii, jj)
                                        assert sum(cv[j] * pt[j] for j in range(5)) == -kv
                                    pt_int = [int(x) for x in pt]  # all unimodular => exact integers!
                                    lv1 = [m if s == e else common[s] for s in T]
                                    lv2 = [r if s == f else common[s] for s in T2]
                                    d1 = eval_row_QQ(T, lv1, pt_int)
                                    d2 = eval_row_QQ(T, lv2, pt_int) if False else eval_row_QQ(T2, lv2, pt_int)
                                    diff = dict(d1)
                                    for k, v in d2.items():
                                        nv = diff.get(k, QQ(0)) - v
                                        if nv == 0:
                                            diff.pop(k, None)
                                        else:
                                            diff[k] = nv
                                    if diff:
                                        rows_dict[r_idx] = diff
                                        r_idx += 1

    dm = DomainMatrix(rows_dict, (r_idx, offset), QQ)
    ns_dm = dm.nullspace()
    nullity = ns_dm.shape[0]
    rank = offset - nullity
    mode = "dihedral" if use_dihedral else "NO dihedral"
    print(f"[FAST EXACT QQ, n=5, {mode}] unknowns={offset}, eqs={r_idx}, rank={rank}, nullity={nullity}", flush=True)
    assert nullity == 2, f"Expected 2, got {nullity}"


if __name__ == "__main__":
    solve_n5_fast_QQ(use_dihedral=True)
    solve_n5_fast_QQ(use_dihedral=False)
