"""Independent symbolic and combinatorial verification of Theorem 14."""
import itertools
from collections import defaultdict
import sympy as sp


def gegenbauer_traceless_dot(j, D, kL_dot_kR, kL2, kR2):
    """Return {kL^j . kR^j} (contraction of symmetric traceless transverse parts) in D dimensions.

    In d = D - 1 spatial dimensions, the symmetric traceless contraction is proportional to
    (|kL| |kR|)^j C_j^{(d-2)/2}(cos theta), normalised so the leading term is (kL.kR)^j.
    """
    d = D - 1
    if j == 0:
        return sp.Integer(1)
    if j == 1:
        return kL_dot_kR
    # Gegenbauer C_j^lambda(x) with lambda = (d-2)/2; leading coeff is 2^j (lambda)_j / j!
    # Wait: for d = 2 (D = 3), lambda = 0, use Chebyshev T_j(x) = 2^{j-1} x^j + ...
    lam = sp.Rational(d - 2, 2)
    x = sp.Symbol('_x_ang')
    if lam == 0:
        # 2 * T_j(x) / 2^j = x^j - ...
        poly = sp.chebyshevt(j, x)
        lc = sp.Poly(poly, x).LC()
        norm_poly = sp.expand(poly / lc)
    else:
        poly = sp.gegenbauer(j, lam, x)
        lc = sp.Poly(poly, x).LC()
        norm_poly = sp.expand(poly / lc)
    # Substitute x^{j - 2r} -> (kL.kR)^{j-2r} (kL2 * kR2)^r
    p = sp.Poly(norm_poly, x)
    res = 0
    for (deg,), coeff in p.terms():
        r = (j - deg) // 2
        assert j - deg == 2 * r
        res = res + coeff * (kL_dot_kR ** deg) * ((kL2 * kR2) ** r)
    return res


def test_Nm_weights_and_symmetries():
    """Verify off-shell N_m(Y_b'; y1..y4) on-shell match, weight <= m, and quad symmetries."""
    print("=== TEST 1: Off-shell N_m weights, on-shell match, symmetries ===")
    m2, r, Yt = sp.symbols('m2 r Yt')
    y1, y2, y3, y4 = sp.symbols('y1 y2 y3 y4')

    for D in [3, 4, 5, 10]:
        for level in [1, 2, 3, 4]:
            P2 = -(m2 + level)
            # On-shell residue rho_level(Yt) = (1 - Yt + r)_level / (1 + r)_level
            rho = sp.Integer(1)
            for k in range(level):
                rho *= (1 - Yt + r + k) / (1 + r + k)
            rho = sp.expand(rho)

            # Off-shell kinematics (mostly-plus metric, q_i^2 = y_i - m2, P = q1+q2, Q = q2+q3, Yt = Q^2+m2):
            # kL = (q1 - q2)/2, kR = (q3 - q4)/2
            # kL.P = (y1 - y2)/2, kR.P = -(y3 - y4)/2
            # kL^2 = (y1 + y2)/2 - m2 - P2/4
            # kR^2 = (y3 + y4)/2 - m2 - P2/4
            # kL.kR = (y1 + y2 + y3 + y4)/4 - m2 - P2/4 - (Yt - m2)/2
            #       = -Yt/2 + (y1 + y2 + y3 + y4)/4 - m2/2 - P2/4
            dom = sp.QQ.frac_field(m2, r)
            gens = (Yt, y1, y2, y3, y4)
            kL_P = (y1 - y2) / 2
            kR_P = -(y3 - y4) / 2
            kL2_perp = sp.Poly((y1 + y2) / 2 - m2 - P2 / 4 - kL_P**2 / P2, *gens, domain=dom)
            kR2_perp = sp.Poly((y3 + y4) / 2 - m2 - P2 / 4 - kR_P**2 / P2, *gens, domain=dom)
            kL_kR_perp = sp.Poly(-Yt / 2 + (y1 + y2 + y3 + y4) / 4 - m2 / 2 - P2 / 4 - kL_P * kR_P / P2, *gens, domain=dom)

            # Build spin-j basis on-shell and off-shell using fast Poly arithmetic over QQ(m2,r)
            basis_onshell = []
            basis_offshell = []
            for j in range(level + 1):
                poly_off = gegenbauer_traceless_dot(j, D, kL_kR_perp, kL2_perp, kR2_perp)
                if not isinstance(poly_off, sp.Poly):
                    poly_off = sp.Poly(poly_off, *gens, domain=dom)
                # On-shell: extract terms with b1=b2=b3=b4=0
                on_dict = {(a,): c for (a, b1, b2, b3, b4), c in poly_off.terms() if b1 == b2 == b3 == b4 == 0}
                poly_on = sp.Poly.from_dict(on_dict, Yt, domain=dom)
                basis_offshell.append(poly_off)
                basis_onshell.append(poly_on)

            # Solve triangular system for c_j from highest power of Yt down
            cs_val = [dom.zero] * (level + 1)
            rem = sp.Poly(rho, Yt, domain=dom)
            for j in range(level, -1, -1):
                c_j = rem.nth(j) / basis_onshell[j].nth(j)
                cs_val[j] = c_j
                rem = rem - basis_onshell[j] * c_j
            assert rem.is_zero, f"On-shell solve residual nonzero at D={D}, m={level}"

            poly_Nm = sum((basis_offshell[j] * cs_val[j] for j in range(level + 1)), sp.Poly(0, *gens, domain=dom))

            # Check on-shell match
            on_dict_Nm = {(a,): c for (a, b1, b2, b3, b4), c in poly_Nm.terms() if b1 == b2 == b3 == b4 == 0}
            assert (sp.Poly.from_dict(on_dict_Nm, Yt, domain=dom) - sp.Poly(rho, Yt, domain=dom)).is_zero

            # Check weights: weight(Yt) = 1, weight(y_i) = 1/2
            max_w = sp.Rational(0)
            max_deg_y = 0
            for monom, coeff in poly_Nm.terms():
                a, b1, b2, b3, b4 = monom
                w = a + sp.Rational(b1 + b2 + b3 + b4, 2)
                if w > max_w:
                    max_w = w
                max_deg_y = max(max_deg_y, b1, b2, b3, b4)
            assert max_w == level, f"Unexpected max weight {max_w} at D={D}, m={level}"

            # Check symmetries fixing b directly on monomial dictionary!
            term_dict = dict(poly_Nm.terms())
            for perm_idx in [(0, 3, 4, 1, 2), (0, 2, 1, 4, 3), (0, 4, 3, 2, 1)]:
                for monom, coeff in term_dict.items():
                    pm = tuple(monom[p] for p in perm_idx)
                    assert term_dict.get(pm, 0) == coeff, f"Symmetry failed at D={D}, m={level}"

        print(f"  D={D}: levels 1..4 PASS (exact symbolic in m2,r; on-shell match, max_weight == level, all 4 quad symmetries)", flush=True)


def chords_cross(c1, c2):
    """Return True iff chords c1=(i,j) and c2=(k,l) (with i<j, k<l) cross strictly."""
    i, j = c1
    k, l = c2
    return (i < k < j < l) or (k < i < l < j)


def all_chords(n):
    """Return all internal chords (i,j) of an n-gon with vertices 0..n-1."""
    res = []
    for i in range(n):
        for j in range(i + 2, n):
            if i == 0 and j == n - 1:
                continue
            res.append((i, j))
    return res


def dissections_tri_quad(verts):
    """Return all dissections of convex polygon `verts` (ordered list) into triangles and quads.

    Each dissection is a tuple (chords_frozenset, cells_list), where each cell is a tuple of verts.
    """
    m = len(verts)
    if m == 3:
        return [(frozenset(), [tuple(verts)])]
    if m == 4:
        v0, v1, v2, v3 = verts
        c02 = (min(v0, v2), max(v0, v2))
        c13 = (min(v1, v3), max(v1, v3))
        return [
            (frozenset(), [(v0, v1, v2, v3)]),
            (frozenset([c02]), [(v0, v1, v2), (v0, v2, v3)]),
            (frozenset([c13]), [(v0, v1, v3), (v1, v2, v3)]),
        ]
    # Look at the unique cell containing edge (verts[0], verts[-1]):
    # Either a triangle (verts[0], verts[k], verts[-1]) for 1 <= k <= m-2
    # Or a quad (verts[0], verts[k1], verts[k2], verts[-1]) for 1 <= k1 < k2 <= m-2
    results = []
    v_first = verts[0]
    v_last = verts[-1]

    # Triangle cell (v_first, verts[k], v_last)
    for k in range(1, m - 1):
        cell = (v_first, verts[k], v_last)
        sub_lists = []
        extra_chords = []
        if k >= 2:
            c = (min(v_first, verts[k]), max(v_first, verts[k]))
            extra_chords.append(c)
            sub_lists.append(dissections_tri_quad(verts[:k + 1]))
        if m - 1 - k >= 2:
            c = (min(verts[k], v_last), max(verts[k], v_last))
            extra_chords.append(c)
            sub_lists.append(dissections_tri_quad(verts[k:]))
        if not sub_lists:
            results.append((frozenset(extra_chords), [cell]))
        else:
            for combo in itertools.product(*sub_lists):
                ch = set(extra_chords)
                cells = [cell]
                for c_set, c_cells in combo:
                    ch |= c_set
                    cells.extend(c_cells)
                results.append((frozenset(ch), cells))

    # Quad cell (v_first, verts[k1], verts[k2], v_last)
    for k1 in range(1, m - 2):
        for k2 in range(k1 + 1, m - 1):
            cell = (v_first, verts[k1], verts[k2], v_last)
            sub_lists = []
            extra_chords = []
            if k1 >= 2:
                extra_chords.append((min(v_first, verts[k1]), max(v_first, verts[k1])))
                sub_lists.append(dissections_tri_quad(verts[:k1 + 1]))
            if k2 - k1 >= 2:
                extra_chords.append((min(verts[k1], verts[k2]), max(verts[k1], verts[k2])))
                sub_lists.append(dissections_tri_quad(verts[k1:k2 + 1]))
            if m - 1 - k2 >= 2:
                extra_chords.append((min(verts[k2], v_last), max(verts[k2], v_last)))
                sub_lists.append(dissections_tri_quad(verts[k2:]))
            if not sub_lists:
                results.append((frozenset(extra_chords), [cell]))
            else:
                for combo in itertools.product(*sub_lists):
                    ch = set(extra_chords)
                    cells = [cell]
                    for c_set, c_cells in combo:
                        ch |= c_set
                        cells.extend(c_cells)
                    results.append((frozenset(ch), cells))
    return results


def cell_edges(cell):
    """Return ordered list of undirected edges (min,max) of a polygon cell."""
    k = len(cell)
    return [(min(cell[i], cell[(i + 1) % k]), max(cell[i], cell[(i + 1) % k])) for i in range(k)]


def enumerate_SJ_graphs(n, massive_boundary_edges=frozenset()):
    """Enumerate all valid (S, J, cells) graphs for an n-gon.

    massive_boundary_edges: boundary edges (min(i,j), max(i,j)) representing external Phi states.
    Rule:
      - Every b in J has a triangle on both sides.
      - Every e in massive_boundary_edges belongs to a triangle.
      - No triangle has two sides in (J union massive_boundary_edges).
    """
    verts = list(range(n))
    dissecs = dissections_tri_quad(verts)
    graphs = []
    for S, cells in dissecs:
        # Map each chord/edge to its incident cells
        edge_to_cells = defaultdict(list)
        for idx, cell in enumerate(cells):
            for e in cell_edges(cell):
                edge_to_cells[e].append(idx)

        # Check every massive boundary edge is in a triangle
        ok = True
        tri_has_massive = set()
        for e in massive_boundary_edges:
            inc = edge_to_cells[e]
            assert len(inc) == 1
            ci = inc[0]
            if len(cells[ci]) != 3:
                ok = False
                break
            if ci in tri_has_massive:
                ok = False
                break
            tri_has_massive.add(ci)
        if not ok:
            continue

        # Eligible chords for J: chords in S with two triangle cells, neither already containing a massive boundary edge
        eligible = []
        for b in sorted(S):
            c1, c2 = edge_to_cells[b]
            if len(cells[c1]) == 3 and len(cells[c2]) == 3 and c1 not in tri_has_massive and c2 not in tri_has_massive:
                eligible.append((b, c1, c2))

        # Enumerate independent subsets of eligible chords (no triangle used twice)
        def backtrack(idx, used_tris, cur_J):
            if idx == len(eligible):
                graphs.append((S, frozenset(cur_J), cells, edge_to_cells))
                return
            # Option 1: skip
            backtrack(idx + 1, used_tris, cur_J)
            # Option 2: include
            b, c1, c2 = eligible[idx]
            if c1 not in used_tris and c2 not in used_tris:
                backtrack(idx + 1, used_tris | {c1, c2}, cur_J + [b])

        backtrack(0, set(tri_has_massive), [])
    return graphs


def partners_of_chord(b, cells, edge_to_cells):
    """Return sorted list of partner chords crossing b and joining the two cells next to b."""
    c1, c2 = edge_to_cells[b]
    v1 = [v for v in cells[c1] if v not in b]
    v2 = [v for v in cells[c2] if v not in b]
    partners = []
    for u in v1:
        for w in v2:
            p = (min(u, w), max(u, w))
            assert chords_cross(b, p)
            partners.append(p)
    return sorted(partners)


def quad_sides_for_J_chord(b, cells, edge_to_cells):
    """For b in J (two triangles on b), return the 4 sides of the quad around b."""
    c1, c2 = edge_to_cells[b]
    e1 = [e for e in cell_edges(cells[c1]) if e != b]
    e2 = [e for e in cell_edges(cells[c2]) if e != b]
    return sorted(e1 + e2)


def test_combinatorics_and_factorisation():
    """Check graph counts, partner property, Y_a independence, and factorisation for n=4..7."""
    print("\n=== TEST 2: Graph counts, partner property, factorisation (n=4..7) ===")
    expected_counts = {4: 5, 5: 20, 6: 104, 7: 546}
    for n in [4, 5, 6, 7]:
        graphs = enumerate_SJ_graphs(n)
        print(f"  n={n}: {len(graphs)} graphs (expected {expected_counts[n]})")
        assert len(graphs) == expected_counts[n]

        # Check partner property: partners of b never cross any other chord of S
        for S, J, cells, e2c in graphs:
            for b in S:
                ps = partners_of_chord(b, cells, e2c)
                if b in J:
                    assert len(ps) == 1
                for p in ps:
                    for b2 in S:
                        if b2 != b:
                            assert not chords_cross(p, b2), f"Partner {p} of {b} crosses {b2}!"

            # Check Y_a independence for a in J:
            # No other factor P_b (b != a), p_b, or E(Q) depends on Y_a!
            for a in J:
                for b in S:
                    if b == a:
                        continue
                    assert a not in partners_of_chord(b, cells, e2c)
                    if b in J:
                        assert a not in quad_sides_for_J_chord(b, cells, e2c)
                for cell in cells:
                    if len(cell) == 4:
                        d1 = (min(cell[0], cell[2]), max(cell[0], cell[2]))
                        d2 = (min(cell[1], cell[3]), max(cell[1], cell[3]))
                        assert a != d1 and a != d2

            # Check at Y_a = 0 (a in S\J):
            # Any other b in S\J has partners on one side of a;
            # Any b in J has partner on one side of a, and if a is a side of b, setting Y_a=0 matches external leg!
            for a in S - J:
                for b in S:
                    if b == a:
                        continue
                    for p in partners_of_chord(b, cells, e2c):
                        assert not chords_cross(p, a), f"Partner {p} of {b} crosses a={a}!"
                for cell in cells:
                    if len(cell) == 4:
                        d1 = (min(cell[0], cell[2]), max(cell[0], cell[2]))
                        d2 = (min(cell[1], cell[3]), max(cell[1], cell[3]))
                        assert not chords_cross(d1, a) and not chords_cross(d2, a)

        # Check level-0 factorisation bijection on every chord a
        for a in all_chords(n):
            i, j = a
            left_verts = list(range(i, j + 1))
            right_verts = list(range(j, n)) + list(range(0, i + 1))
            nL, nR = len(left_verts), len(right_verts)
            count_a = sum(1 for S, J, _, _ in graphs if a in S and a not in J)
            assert count_a == len(enumerate_SJ_graphs(nL)) * len(enumerate_SJ_graphs(nR))

            # Check level-m factorisation bijection on every chord a:
            # Graphs with a in J correspond to pairs (left graph with 1 massive boundary edge a, right graph with 1 massive boundary edge a)
            count_aJ = sum(1 for S, J, _, _ in graphs if a in J)
            # In left_verts, edge a is (0, nL-1)
            gL = enumerate_SJ_graphs(nL, frozenset([(0, nL - 1)]))
            gR = enumerate_SJ_graphs(nR, frozenset([(0, nR - 1)]))
            assert count_aJ == len(gL) * len(gR), f"Massive factorisation mismatch n={n}, a={a}"

    print("  All partner, Y_a-independence, and level-0 / level-m factorisation bijections PASS!")


def test_external_massive_words():
    """Verify H3 factorisation counts for words with external massive states (including all-massive)."""
    print("\n=== TEST 3: External massive words & H3 factorisation ===")
    for n in [3, 4, 5, 6]:
        boundary_edges = [(i, (i + 1) % n) for i in range(n)]
        boundary_edges = [(min(u, v), max(u, v)) for u, v in boundary_edges]
        for k in range(n + 1):
            for subset in itertools.combinations(range(n), k):
                m_edges = frozenset(boundary_edges[idx] for idx in subset)
                graphs = enumerate_SJ_graphs(n, m_edges)
                n_phi = n - k
                if n_phi < 2:
                    assert len(graphs) == 0, f"Expected 0 graphs for n={n}, n_phi={n_phi}, got {len(graphs)}"
                # Verify level-0 and level-m factorisation on every internal chord a
                for a in all_chords(n):
                    i, j = a
                    # Left polygon has vertices i..j, boundary edges (i,i+1)..(j-1,j) plus new edge (i,j)
                    # Right polygon has vertices j..n-1,0..i, boundary edges plus new edge (i,j)
                    left_verts = list(range(i, j + 1))
                    right_verts = list(range(j, n)) + list(range(0, i + 1))
                    nL, nR = len(left_verts), len(right_verts)
                    # Map m_edges to left and right
                    mL = set()
                    for idx in range(nL - 1):
                        e_orig = (min(left_verts[idx], left_verts[idx + 1]), max(left_verts[idx], left_verts[idx + 1]))
                        if e_orig in m_edges:
                            mL.add((idx, idx + 1))
                    mR = set()
                    for idx in range(nR - 1):
                        e_orig = (min(right_verts[idx], right_verts[idx + 1]), max(right_verts[idx], right_verts[idx + 1]))
                        if e_orig in m_edges:
                            mR.add((idx, idx + 1))

                    # Level-0 cut on a: a in S\J
                    lhs0 = sum(1 for S, J, _, _ in graphs if a in S and a not in J)
                    rhs0 = len(enumerate_SJ_graphs(nL, frozenset(mL))) * len(enumerate_SJ_graphs(nR, frozenset(mR)))
                    assert lhs0 == rhs0, f"Level-0 mismatch n={n}, subset={subset}, a={a}: {lhs0} vs {rhs0}"

                    # Level-m cut on a: a in J (new boundary edge (0, nL-1) and (0, nR-1) become massive)
                    lhsM = sum(1 for S, J, _, _ in graphs if a in J)
                    rhsM = (len(enumerate_SJ_graphs(nL, frozenset(mL | {(0, nL - 1)})))
                            * len(enumerate_SJ_graphs(nR, frozenset(mR | {(0, nR - 1)}))))
                    assert lhsM == rhsM, f"Level-m mismatch n={n}, subset={subset}, a={a}: {lhsM} vs {rhsM}"
    print("  All words of length 3..6 (all 2^n scalar/massive patterns, all chords, level 0 and m>=1) PASS!")


def test_multichannel_regge_combinatorics():
    """Check every graph of n=5,6,7 under all multi-channel compatible sets a_1..a_k."""
    print("\n=== TEST 4: Multi-channel Regge combinatorics (n=5,6,7) ===")
    for n in [5, 6, 7]:
        graphs = enumerate_SJ_graphs(n)
        chords = all_chords(n)
        # Find all compatible sets of size 2 (and size 3 for n=6,7)
        compat_sets = []
        for a1, a2 in itertools.combinations(chords, 2):
            if not chords_cross(a1, a2):
                compat_sets.append((a1, a2))
        if n >= 6:
            for a1, a2, a3 in itertools.combinations(chords, 3):
                if not chords_cross(a1, a2) and not chords_cross(a1, a3) and not chords_cross(a2, a3):
                    compat_sets.append((a1, a2, a3))

        stats = defaultdict(int)
        for aset in compat_sets:
            k = len(aset)
            for S, J, cells, e2c in graphs:
                # Check if any chord in S crosses any a_i
                crossing_chords = [c for c in S if any(chords_cross(c, a) for a in aset)]
                if crossing_chords:
                    stats['has_crossing_chord_in_S'] += 1
                    # Check if any chord crosses >= 2 of the a_i
                    if any(sum(chords_cross(c, a) for a in aset) >= 2 for c in crossing_chords):
                        stats['chord_in_S_crosses_2_or_more'] += 1
                    # Check if some a_i is crossed by S while another a_j is NOT crossed by S
                    crossed_a = {a for a in aset if any(chords_cross(c, a) for c in S)}
                    if len(crossed_a) < k:
                        stats['partial_crossing_needs_power_related'] += 1
                else:
                    stats['no_crossing_chord_in_S'] += 1
                    # Verify each a_i maps to a DISTINCT factor (chord in S or distinct quad)
                    used_factors = set()
                    for a in aset:
                        if a in S:
                            fid = ('chord', a)
                            assert fid not in used_factors
                            used_factors.add(fid)
                            # Check partners of a: every partner crosses a
                            ps = partners_of_chord(a, cells, e2c)
                            assert len(ps) >= 1
                            for p in ps:
                                assert chords_cross(p, a)
                                if sum(chords_cross(p, a2) for a2 in aset) >= 2:
                                    stats['partner_of_a_crosses_another_a'] += 1
                                    assert a not in J, "Partner of J-chord crossed another a_j!"
                            if a in J:
                                # Check no side of a crosses any a_j
                                for s in quad_sides_for_J_chord(a, cells, e2c):
                                    assert not any(chords_cross(s, a2) for a2 in aset)
                        else:
                            # Find unique quad having a as diagonal
                            found = None
                            for ci, cell in enumerate(cells):
                                if len(cell) == 4:
                                    d1 = (min(cell[0], cell[2]), max(cell[0], cell[2]))
                                    d2 = (min(cell[1], cell[3]), max(cell[1], cell[3]))
                                    if a == d1 or a == d2:
                                        found = (ci, d2 if a == d1 else d1)
                                        break
                            assert found is not None, f"a={a} neither in S nor quad diagonal!"
                            ci, other_d = found
                            fid = ('quad', ci)
                            assert fid not in used_factors, f"Two a_i share quad {ci}!"
                            used_factors.add(fid)
                            # Verify other_d crosses a ONLY, not any other a_j!
                            assert chords_cross(other_d, a)
                            for a2 in aset:
                                if a2 != a:
                                    assert not chords_cross(other_d, a2), f"Quad diagonal {other_d} crosses {a2}!"

        print(f"  n={n}: checked {len(compat_sets)} compatible sets x {len(graphs)} graphs. Stats: {dict(stats)}")


if __name__ == "__main__":
    test_Nm_weights_and_symmetries()
    test_combinatorics_and_factorisation()
    test_external_massive_words()
    test_multichannel_regge_combinatorics()
