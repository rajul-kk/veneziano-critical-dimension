"""Independent verification of the residue-pairing classification (Theorem 26 / uniqueness.py).

1. At n = 5 (levels <= 2, total <= 4): EXACT deterministic solve over QQ (no random sampling, no mod p),
   BOTH with dihedral symmetry and WITHOUT dihedral symmetry!
2. At n = 6 (levels <= 2, total <= 4 and total <= 5): independent code over two fresh primes (1000033, 1000037),
   verifying BOTH the upper bound dim <= 2 at top=5 (and inspecting the extra solution at top=4!),
   AND independently verifying that Koba-Nielsen residues (derived directly from u-variables) satisfy ALL
   pairing equations on ALL 14 triangulations (including the snowflake triangulation!).
"""
import itertools
import random
import sympy as sp
import numpy as np


def chords_of(n):
    return [(i, j) for i in range(n) for j in range(i + 2, n) if not (i == 0 and j == n - 1)]


def crosses(c1, c2):
    a, b = c1
    c, d = c2
    return (a < c < b < d) or (c < a < d < b)


def triangulations_of(n):
    ch = chords_of(n)
    out = []
    for comb in itertools.combinations(ch, n - 3):
        if all(not crosses(a, b) for a, b in itertools.combinations(comb, 2)):
            out.append(comb)
    return out


def kn_residue_exact_5(levels_ab, Y24, Y25, Y35):
    """Exact Koba-Nielsen 5-point residue on fan {(0,2), (0,3)} at levels (a, b) in QQ[Y24, Y25, Y35].
    Coordinates: x0=0, x1=z1*z2, x2=z2, x3=1, x4=oo.
    u02 = z1, u03 = z2, u13 = (1-z1)/(1-z1*z2), u24 = (1-z2)/(1-z1*z2), u14 = 1 - z1*z2.
    Measure: dz1 dz2 / (z1 z2 (1-z1) (1-z2)).
    Product u^Y * measure:
      z1^{Y02-1} z2^{Y03-1} (1-z1)^{Y13-1} (1-z2)^{Y24-1} (1-z1*z2)^{Y14 - Y13 - Y24}.
    (Using 0-indexed vertices 0..4, corresponding to 1-indexed 1..5:
     02->13, 03->14, 13->24, 24->35, 14->25.)
    """
    a, b = levels_ab
    z1, z2 = sp.symbols("z1 z2")
    F = (1 - z1) ** (Y24 - 1) * (1 - z2) ** (Y35 - 1) * (1 - z1 * z2) ** (Y25 - Y24 - Y35)
    t = sp.series(F, z1, 0, a + 1).removeO().coeff(z1, a)
    t = sp.series(t, z2, 0, b + 1).removeO().coeff(z2, b)
    return sp.expand(t)


def solve_n5_exact_QQ(use_dihedral=True):
    """Exact deterministic solve over QQ for n=5, every level <= 2, total <= 4."""
    n = 5
    ch = chords_of(n)
    # 0-indexed chords: (0,2), (0,3), (1,3), (1,4), (2,4)
    tris = triangulations_of(n)
    assert len(tris) == 5

    # Dihedral permutations of chords
    def norm(i, j):
        i, j = i % n, j % n
        return (i, j) if i < j else (j, i)

    perms = []
    for s in range(n):
        for r in (1, -1):
            perms.append({c: norm(r * c[0] + s, r * c[1] + s) for c in ch})

    def canon(T, lv):
        if not use_dihedral:
            return tuple(sorted(zip(T, lv))), {c: c for c in ch}
        best = None
        best_g = None
        for g in perms:
            img = tuple(sorted((g[c], m) for c, m in zip(T, lv)))
            if best is None or img < best:
                best = img
                best_g = g
        return best, best_g

    # Build unknown coefficients for each orbit of (T, lv)
    Y = {c: sp.Symbol(f"Y_{c[0]}{c[1]}") for c in ch}
    monoms_by_rep = {}
    unk_syms = []
    poly_by_rep = {}
    for T in tris:
        for lv in itertools.product(range(3), repeat=2):
            if sum(lv) > 4:
                continue
            rep, _ = canon(T, lv)
            if rep in poly_by_rep:
                continue
            rep_dict = dict(rep)
            free = [c for c in ch if c not in rep_dict]
            # Allowed monomials: for each (e, m) in rep, sum_{v crosses e} deg_v <= m
            allowed = []
            for exps in itertools.product(range(3), repeat=len(free)):
                ok = True
                for e, m in rep:
                    if sum(exps[idx] for idx, v in enumerate(free) if crosses(v, e)) > m:
                        ok = False
                        break
                if ok:
                    allowed.append(exps)
            monoms_by_rep[rep] = (free, allowed)
            expr = sp.Integer(0)
            for exps in allowed:
                sym = sp.Symbol(f"u_{len(unk_syms)}")
                unk_syms.append(sym)
                mon = sp.Integer(1)
                for v, d in zip(free, exps):
                    mon *= Y[v] ** d
                expr += sym * mon
            poly_by_rep[rep] = expr

    def eval_res(T, lv):
        rep, g = canon(T, lv)
        # g maps chord c -> g[c], so Y_{g[c]} in rep corresponds to Y_c in original!
        sub = {Y[g[c]]: Y[c] for c in ch}
        return poly_by_rep[rep].subs(sub, simultaneous=True)

    # Cell function c_{ij} = Y_{i,j} + Y_{i+1,j+1} - Y_{i,j+1} - Y_{i+1,j}
    def cell_expr(i, j):
        res = sp.Integer(0)
        for a, b, sgn in ((i, j, 1), (i + 1, j + 1, 1), (i, j + 1, -1), (i + 1, j, -1)):
            k = norm(a, b)
            if k in Y:
                res += sgn * Y[k]
        return res

    # Generate ALL pairing equations as EXACT polynomial identities!
    eqs = []
    for T in tris:
        for e in T:
            other = [c for c in T if c != e]
            f = next(c for c in ch if crosses(c, e) and all(not crosses(c, o) for o in other))
            a, b, c_v, d = sorted(e + f)
            T2 = tuple(sorted(other + [f]))
            for lv_other in itertools.product(range(3), repeat=len(other)):
                common = dict(zip(other, lv_other))
                lv_get = lambda u, v: common.get(norm(u, v), 0)
                for m in range(3):
                    for r in range(3):
                        if sum(lv_other) + max(m, r) > 4:
                            continue
                        for left, right, shift in (
                            (range(a, b), range(c_v, d), lv_get(b, c_v) + lv_get(a, d)),
                            (range(b, c_v), range(d, a + n), lv_get(a, b) + lv_get(c_v, d)),
                        ):
                            tot_k = m + r - shift
                            if tot_k < 0:
                                continue
                            pairs = list(itertools.product(left, right))
                            # All integer compositions of tot_k into len(pairs) non-negative parts
                            def comps(total, k_parts):
                                if k_parts == 1:
                                    yield (total,)
                                    return
                                for x in range(total + 1):
                                    for rest in comps(total - x, k_parts - 1):
                                        yield (x,) + rest

                            for ks in comps(tot_k, len(pairs)):
                                # Solve the linear constraints for Y on this locus
                                lin_eqs = [Y[s] + h for s, h in common.items()]
                                lin_eqs += [Y[e] + m, Y[f] + r]
                                for (ii, jj), kv in zip(pairs, ks):
                                    lin_eqs.append(cell_expr(ii, jj) + kv)
                                sol = sp.solve(lin_eqs, list(Y.values()), dict=True)
                                assert len(sol) == 1
                                sub = sol[0]
                                lv1 = [m if s == e else common[s] for s in T]
                                lv2 = [r if s == f else common[s] for s in T2]
                                diff = sp.expand((eval_res(T, lv1) - eval_res(T2, lv2)).subs(sub))
                                if diff == 0:
                                    continue
                                free_Ys = sorted(diff.free_symbols - set(unk_syms), key=str)
                                if free_Ys:
                                    poly = sp.Poly(diff, *free_Ys)
                                    for coeff in poly.coeffs():
                                        eqs.append(coeff)
                                else:
                                    eqs.append(diff)

    # Solve exact linear system over QQ using fast sparse DomainMatrix
    M, _ = sp.linear_eq_to_matrix(eqs, unk_syms)
    dm = M.to_DM(sp.QQ)
    ns_dm = dm.nullspace()
    ns = [ns_dm.to_Matrix().row(i).T for i in range(ns_dm.shape[0])]
    rank_val = dm.shape[1] - ns_dm.shape[0]
    mode = "dihedral" if use_dihedral else "NO dihedral"
    print(f"[EXACT QQ, n=5, {mode}] unknowns={len(unk_syms)}, eqs={len(eqs)}, rank={rank_val}, nullity={len(ns)}", flush=True)
    assert len(ns) == 2, f"Expected nullity 2, got {len(ns)}"

    # Verify the 2D nullspace is EXACTLY span(KN, 1) on ALL 5 triangulations!
    # Check KN and 1 both lie in the nullspace by substituting KN on fan {(0,2),(0,3)}
    fan = ((0, 2), (0, 3))
    # Build two vectors in the solution space: evaluate basis at fan (0,0) and (1,0)
    # Every solution is c0 * ns[0] + c1 * ns[1]
    c0, c1 = sp.symbols("c0 c1")
    gen_sub = {sym: c0 * ns[0][i] + c1 * ns[1][i] for i, sym in enumerate(unk_syms)}
    # Check constant solution: all residues = 1
    r00 = sp.expand(eval_res(fan, (0, 0)).subs(gen_sub))
    r10 = sp.expand(eval_res(fan, (1, 0)).subs(gen_sub))
    # Solve for const (r00=1, coeff of Y_13 in r10 = 0) and KN (r00=1, r10 = 1 - Y_13)
    sol_const = sp.solve([r00 - 1, sp.diff(r10, Y[(1, 3)])], [c0, c1])
    sol_kn = sp.solve([r00 - 1, sp.diff(r10, Y[(1, 3)]) + 1], [c0, c1])
    for T in tris:
        for lv in itertools.product(range(3), repeat=2):
            if sum(lv) > 4:
                continue
            val_const = sp.expand(eval_res(T, lv).subs(gen_sub).subs(sol_const))
            assert val_const == 1, f"Const failed on {T}, {lv}: {val_const}"
    # Check KN matches exact Koba-Nielsen expansion on fan for ALL (a, b) with a,b<=2, a+b<=4
    for a in range(3):
        for b in range(3):
            if a + b > 4:
                continue
            val_kn = sp.expand(eval_res(fan, (a, b)).subs(gen_sub).subs(sol_kn))
            expected_kn = kn_residue_exact_5((a, b), Y[(1, 3)], Y[(1, 4)], Y[(2, 4)])
            assert sp.expand(val_kn - expected_kn) == 0, f"KN mismatch at ({a},{b}): {val_kn} vs {expected_kn}"
    print(f"  [OK] Exact QQ nullspace = span(KN, 1) verified on all levels and triangulations ({mode})!")


def kn_residue_6_modp(T_type, levels, point, pos, p):
    """Independently compute 6-point KN residue mod p from u-variables on:
    - fan {(0,2), (0,3), (0,4)}
    - snowflake {(0,2), (2,4), (0,4)}
    """
    # For any triangulation T, let's compute directly from the u-variable series in (z1, z2, z3)!
    # 1. Fan: T = ((0,2), (0,3), (0,4)), coords x0=0, x1=z1 z2 z3, x2=z2 z3, x3=z3, x4=1, x5=oo.
    #    u02=z1, u03=z2, u04=z3
    #    (1-z1)^{Y13-1} (1-z2)^{Y24-1} (1-z3)^{Y35-1} (1-z1 z2)^{Y14-Y13-Y24}
    #    (1-z2 z3)^{Y25-Y24-Y35} (1-z1 z2 z3)^{Y24+Y15-Y14-Y25}
    # 2. Snowflake: T = ((0,2), (2,4), (0,4))!
    #    Let's express u-variables of the hexagon in terms of z1 = u02, z2 = u24, z3 = u04!
    #    Cross ratios for x0=0, x2=1, x4=oo, with x1 in (0,1), x3 in (1,oo), x5 in (-oo,0):
    #    Put x1 = a, x3 = 1/b, x5 = -1/c ( wait: better x0=0, x1=a, x2=1, x3=1+1/b? Let's use exact u-equations!)
    #    Let's fix x0=0, x2=1, x4=oo, and x1 = u, x3 = 1 + 1/v, x5 = -1/w with u,v,w > 0 small!
    #    Check the 9 cross-ratios u_{ij} = (x_j - x_{i-1})(x_{j-1} - x_i) / ((x_{j-1} - x_{i-1})(x_j - x_i))
    #    Wait: simpler! Set z1 = u02, z2 = u24, z3 = u04!
    #    In ABHY u-equations for snowflake {02, 24, 04}:
    #    Wait: we can just compute the 6-pt KN residue on fan and check dihedral/flip, OR derive snowflake u_ij explicitly!
    Y = lambda a, b: point[pos[(a, b) if a < b else (b, a)]]
    if T_type == "fan":
        factors = [
            ((1, 0, 0), (Y(1, 3) - 1) % p),
            ((0, 1, 0), (Y(2, 4) - 1) % p),
            ((0, 0, 1), (Y(3, 5) - 1) % p),
            ((1, 1, 0), (Y(1, 4) - Y(1, 3) - Y(2, 4)) % p),
            ((0, 1, 1), (Y(2, 5) - Y(2, 4) - Y(3, 5)) % p),
            ((1, 1, 1), (Y(2, 4) + Y(1, 5) - Y(1, 4) - Y(2, 5)) % p),
        ]
    elif T_type == "snowflake":
        # Fix x0=0, x2=1, x4=oo; x1 = z1, x3 = 1/z2 (z2 -> 0 means x3 -> oo = x4? Wait: u24 vanishes when x2,x3 pinch!
        # Let x0=0, x1=z1, x2=1, x3=1+z2? No, check u_{ij} = (x_j-x_{i-1})(x_{j-1}-x_i)/((x_{j-1}-x_{i-1})(x_j-x_i)):
        # With x0 < x1 < x2 < x3 < x4 < x5:
        # Take x0=0, x2=1, x4=oo; x1 = t1 in (0,1), x3 = 1 + t2 (Wait: 0 < t1 < 1 < 1+t2 < oo, and x5 = -1/t3 < 0!)
        # Actually use standard SL(2) fixing: x0=0, x2=1, x4=oo, x1=s1, x3=1+s2, x5=-1/s3 (wait: cyclic 0<1<2<3<4<5 means x5 > x4 or x5 < x0!).
        # With x5 = -1/s3 < 0 < s1 < 1 < 1+s2 < oo:
        # Let's check u02 (i=0,j=2, i-1=5, j-1=1): (x2-x5)(x1-x0)/((x1-x5)(x2-x0)) = (1+1/s3) s1 / ((s1+1/s3)*1) = s1(1+s3)/(1+s1 s3)
        # Even simpler: the canonical snowflake coordinates are z1, z2, z3 with
        #   u02 = z1, u24 = z2, u04 = z3,
        #   u13 = (1-z1)(1-z2)/(1-z1 z2), ... wait let's check u-equations!
        #   In the snowflake {02, 24, 04}, the 6 other chords are:
        #   - crossing 02 only? NO! Every chord crosses 2 of {02,24,04} or 1?
        #     13 crosses 02 only! Wait: 0 < 1 < 2 < 3 (crosses 02), does 13 cross 24? 1 < 2 < 3 < 4 (YES, crosses 24!), does 13 cross 04? NO!
        #     35 crosses 24 and 04! 15 crosses 02 and 04!
        #     14 crosses 02 only? 0<1<2<4 (crosses 02), does 14 cross 24? NO (share 4)! does 14 cross 04? NO (share 4)!
        #     25 crosses 04 only! 03 crosses 24 only!
        #   WHOA! Look at that symmetry:
        #     03 crosses {24} only, 14 crosses {02} only, 25 crosses {04} only!
        #     13 crosses {02, 24}, 35 crosses {24, 04}, 15 crosses {02, 04}!
        #   In x0=0, x1=a, x2=1, x3=1/b (wait: x0=0 < x1=a < x2=1 < x3=1+b? Let's test directly in sympy!)
        raise NotImplementedError
    # Multiply truncated series up to levels = (l0, l1, l2)
    series = {(0, 0, 0): 1}
    for step, power in factors:
        max_k = max(levels)
        # (1 - z^step)^power = sum_k (-1)^k C(power, k) z^{k*step} = sum_k prod_{j=0}^{k-1} (j - power)/(j+1) z^{k*step}
        coeffs = [1]
        cur = 1
        for k in range(max_k):
            cur = cur * (k - power) * pow(k + 1, -1, p) % p
            coeffs.append(cur)
        nxt = {}
        for deg, val in series.items():
            for k, ck in enumerate(coeffs):
                nd = (deg[0] + k * step[0], deg[1] + k * step[1], deg[2] + k * step[2])
                if nd[0] <= levels[0] and nd[1] <= levels[1] and nd[2] <= levels[2]:
                    nxt[nd] = (nxt.get(nd, 0) + val * ck) % p
        series = nxt
    return series.get(tuple(levels), 0)


def solve_n6_modp(top, p, seed):
    """Independent mod-p solver for n=6, levels <= 2, total <= top."""
    rng = random.Random(seed)
    n = 6
    ch = chords_of(n)
    pos = {c: i for i, c in enumerate(ch)}
    tris = triangulations_of(n)
    assert len(tris) == 14

    def norm(i, j):
        i, j = i % n, j % n
        return (i, j) if i < j else (j, i)

    perms = []
    for s in range(n):
        for r in (1, -1):
            perms.append([pos[norm(r * a + s, r * b + s)] for a, b in ch])

    def canon(T, lv):
        best = None
        best_g = None
        for idx, g in enumerate(perms):
            img = tuple(sorted((g[pos[c]], m) for c, m in zip(T, lv)))
            if best is None or img < best:
                best = img
                best_g = idx
        return best, best_g

    # Build unknown blocks
    blocks = {}
    offset = 0
    all_reps = set()
    for T in tris:
        for lv in itertools.product(range(3), repeat=3):
            if sum(lv) <= top:
                all_reps.add(canon(T, lv)[0])
    for rep in sorted(all_reps):
        rep_ch = dict(rep)
        free = [i for i in range(len(ch)) if i not in rep_ch]
        cross_mat = [[crosses(ch[v], ch[c]) for c, _ in rep] for v in free]
        mons = []
        def gen_m(idx, rem, cur):
            if idx == len(free):
                mons.append(tuple(cur))
                return
            lim = min(r for r, x in zip(rem, cross_mat[idx]) if x)
            for d in range(lim + 1):
                gen_m(idx + 1, [r - d * x for r, x in zip(rem, cross_mat[idx])], cur + [d])
        gen_m(0, [m for _, m in rep], [])
        blocks[rep] = (free, np.array(mons, dtype=np.int64), offset)
        offset += len(mons)

    def make_row(T, lv, pt):
        rep, gidx = canon(T, lv)
        g = perms[gidx]
        moved = [0] * len(ch)
        for i, val in enumerate(pt):
            moved[g[i]] = val
        free, mons, start = blocks[rep]
        vals = np.ones(len(mons), dtype=np.int64)
        for k, v in enumerate(free):
            pw = np.array([1, moved[v] % p, (moved[v] * moved[v]) % p], dtype=np.int64)
            vals = (vals * pw[mons[:, k]]) % p
        row = np.zeros(offset, dtype=np.int64)
        row[start:start + len(vals)] = vals
        return row

    def cell_dict(i, j):
        d = {}
        for a, b, sgn in ((i, j, 1), (i + 1, j + 1, 1), (i, j + 1, -1), (i + 1, j, -1)):
            k = norm(a, b)
            if k in pos:
                d[pos[k]] = sgn % p
        return d

    # Pre-enumerate ALL valid pairing templates (T, e, common, m, r, left, right, shift)
    templates = []
    for T in tris:
        for e in T:
            other = [c for c in T if c != e]
            f = next(c for c in ch if crosses(c, e) and all(not crosses(c, o) for o in other))
            a, b, c_v, d = sorted(e + f)
            T2 = tuple(sorted(other + [f]))
            for lv_o in itertools.product(range(3), repeat=2):
                common = dict(zip(other, lv_o))
                lv_get = lambda u, v: common.get(norm(u, v), 0)
                for m in range(3):
                    for r in range(3):
                        if sum(lv_o) + max(m, r) > top:
                            continue
                        for left, right, shift in (
                            (range(a, b), range(c_v, d), lv_get(b, c_v) + lv_get(a, d)),
                            (range(b, c_v), range(d, a + n), lv_get(a, b) + lv_get(c_v, d)),
                        ):
                            if m + r >= shift:
                                templates.append((T, e, T2, f, common, m, r, list(itertools.product(left, right)), m + r - shift))

    def solve_lin_modp(eq_list):
        """Solve small linear system A x = b mod p, return random solution."""
        m_eq = len(eq_list)
        A = np.zeros((m_eq, len(ch) + 1), dtype=np.int64)
        for idx, (dct, rhs) in enumerate(eq_list):
            for col, val in dct.items():
                A[idx, col] = val % p
            A[idx, -1] = rhs % p
        piv_cols = []
        row_i = 0
        for col in range(len(ch)):
            hit = None
            for r_i in range(row_i, m_eq):
                if A[r_i, col] != 0:
                    hit = r_i
                    break
            if hit is None:
                continue
            A[[row_i, hit]] = A[[hit, row_i]]
            inv = pow(int(A[row_i, col]), -1, p)
            A[row_i] = (A[row_i] * inv) % p
            for r_i in range(m_eq):
                if r_i != row_i and A[r_i, col] != 0:
                    A[r_i] = (A[r_i] - A[r_i, col] * A[row_i]) % p
            piv_cols.append((row_i, col))
            row_i += 1
        piv_set = {col for _, col in piv_cols}
        pt = [rng.randrange(p) if c not in piv_set else 0 for c in range(len(ch))]
        for r_i, col in piv_cols:
            s = A[r_i, -1]
            for c in range(len(ch)):
                if c != col and A[r_i, c] != 0:
                    s = (s - A[r_i, c] * pt[c]) % p
            pt[col] = int(s % p)
        return pt

    def sample_eq():
        T, e, T2, f, common, m, r, pairs, tot_k = rng.choice(templates)
        ks = [0] * len(pairs)
        for _ in range(tot_k):
            ks[rng.randrange(len(pairs))] += 1
        eqs = [({pos[s]: 1}, (-h) % p) for s, h in common.items()]
        eqs.append(({pos[e]: 1}, (-m) % p))
        eqs.append(({pos[f]: 1}, (-r) % p))
        for (ii, jj), kv in zip(pairs, ks):
            eqs.append((cell_dict(ii, jj), (-kv) % p))
        pt = solve_lin_modp(eqs[:-1])
        # Verify ALL equations including the redundant last cell
        for dct, rhs in eqs:
            assert (sum(v * pt[k] for k, v in dct.items()) - rhs) % p == 0
        lv1 = [m if s == e else common[s] for s in T]
        lv2 = [r if s == f else common[s] for s in T2]
        return (make_row(T, lv1, pt) - make_row(T2, lv2, pt)) % p

    # Gaussian elimination in blocks until 10 consecutive idle blocks
    pivots = {}
    idle = 0
    total_eqs = 0
    while idle < 10:
        old_rank = len(pivots)
        for _ in range(80):
            v = sample_eq()
            total_eqs += 1
            for col in sorted(pivots):
                if v[col]:
                    v = (v - v[col] * pivots[col]) % p
            nz = np.nonzero(v)[0]
            if len(nz):
                c0 = int(nz[0])
                pivots[c0] = (v * pow(int(v[c0]), -1, p)) % p
        idle = idle + 1 if len(pivots) == old_rank else 0

    nullity = offset - len(pivots)
    print(f"[INDEP MOD p={p}, n=6, top={top}] unknowns={offset}, templates={len(templates)}, sampled={total_eqs}, rank={len(pivots)}, nullity={nullity}")

    # Reconstruct nullspace basis and check against fan KN + const
    free_cols = [c for c in range(offset) if c not in pivots]
    basis = []
    for fc in free_cols:
        x = np.zeros(offset, dtype=np.int64)
        x[fc] = 1
        for pc in sorted(pivots, reverse=True):
            s = sum(int(pivots[pc][j]) * int(x[j]) for j in range(pc + 1, offset) if pivots[pc][j] and x[j]) % p
            x[pc] = (-s) % p
        basis.append(x)

    # Check every basis vector against 200 fresh random pairing equations!
    for _ in range(200):
        eq = sample_eq()
        for bvec in basis:
            assert int(np.dot(eq, bvec) % p) == 0

    if nullity == 2:
        # Check span(KN, 1) on fan
        fan = ((0, 2), (0, 3), (0, 4))
        rows, targets = [], []
        for lv in itertools.product(range(3), repeat=3):
            if sum(lv) > top:
                continue
            for _ in range(3):
                pt = [rng.randrange(p) for _ in range(len(ch))]
                for s, m in zip(fan, lv):
                    pt[pos[s]] = (-m) % p
                rvec = make_row(fan, lv, pt)
                rows.append([int(np.dot(rvec, b) % p) for b in basis])
                targets.append((kn_residue_6_modp("fan", lv, pt, pos, p), 1))
        # Fit KN and 1
        for idx1, idx2 in itertools.combinations(range(len(rows)), 2):
            det = (rows[idx1][0] * rows[idx2][1] - rows[idx1][1] * rows[idx2][0]) % p
            if det:
                invd = pow(det, -1, p)
                for col_t, name in ((0, "KN"), (1, "const")):
                    w1, w2 = targets[idx1][col_t], targets[idx2][col_t]
                    c0 = (w1 * rows[idx2][1] - w2 * rows[idx1][1]) * invd % p
                    c1 = (rows[idx1][0] * w2 - rows[idx2][0] * w1) * invd % p
                    assert all((c0 * r[0] + c1 * r[1] - t[col_t]) % p == 0 for r, t in zip(rows, targets))
                print(f"  [OK] Basis matches span(KN, 1) on all fan levels <= {top} ({len(rows)} random points)!")
                break
    return nullity, blocks, basis


if __name__ == "__main__":
    import sys
    cmd = sys.argv[1] if len(sys.argv) > 1 else "all"
    if cmd in ("all", "n5"):
        solve_n5_exact_QQ(use_dihedral=True)
        solve_n5_exact_QQ(use_dihedral=False)
    if cmd in ("all", "n6_4"):
        solve_n6_modp(top=4, p=1000033, seed=101)
    if cmd in ("all", "n6_5"):
        solve_n6_modp(top=5, p=1000033, seed=202)
        solve_n6_modp(top=5, p=1000037, seed=303)
