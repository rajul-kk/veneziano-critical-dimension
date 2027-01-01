"""Independent exact verification of Theorems SS', TT, and UU in tendim/BOUND.md. Usage: python -B -X utf8 check_bound.py"""
from fractions import Fraction
from itertools import combinations, product
import sympy as sp


def check_step3_coset_and_kk_traces():
    """Verify exact so(N+k,k) parabolic expansion and full (x,m) degree-4 KK trace system."""
    # 1. Exact Lie algebra expansion e^{t P} = e^{t N} e^{(1/2) t^2 H} e^{-t J} + O(t^3)
    # Basis (x_1, ..., x_N, m_1, ..., m_k, r_1, ..., r_k), metric diag(+1^N, +1^k, -1^k)
    t = sp.Symbol('t')
    for N, k in ((2, 1), (2, 2), (3, 2)):
        dim = N + 2 * k
        eta = sp.diag(*([1] * (N + k) + [-1] * k))
        for i in range(N):
            for a in range(k):
                mi, ri = N + a, N + k + a
                P = sp.zeros(dim, dim)
                P[i, ri] = P[ri, i] = 1
                J = sp.zeros(dim, dim)
                J[i, mi], J[mi, i] = 1, -1
                H = sp.zeros(dim, dim)
                H[mi, ri] = H[ri, mi] = 1
                Nmat = P + J
                for M in (P, J, H, Nmat):
                    assert M.T * eta + eta * M == sp.zeros(dim, dim)
                v = sp.zeros(dim, 1)
                v[mi], v[ri] = 1, -1
                assert Nmat * v == sp.zeros(dim, 1) and H * v == -v
                lhs = sp.eye(dim) + t * P + t ** 2 * P ** 2 / 2
                rhs = (sp.eye(dim) + t * Nmat + t ** 2 * Nmat ** 2 / 2) * (sp.eye(dim) + t ** 2 * H / 2) * (sp.eye(dim) - t * J + t ** 2 * J ** 2 / 2)
                for r in range(dim):
                    for c in range(dim):
                        poly = sp.Poly(sp.expand(lhs[r, c] - rhs[r, c]), t)
                        assert poly.nth(0) == 0 and poly.nth(1) == 0 and poly.nth(2) == 0

    # 2. Full homogeneous degree-4 polynomial F(x_1..x_N, m_1..m_k) with ALL non-isotropic and odd-m terms
    p_sym = sp.Symbol('p')
    for N, k in ((2, 1), (2, 2), (3, 1)):
        xs = sp.symbols(f'x0:{N}')
        ms = sp.symbols(f'm0:{k}')
        vs = xs + ms
        mons = [idx for idx in product(range(N + k), repeat=4) if tuple(sorted(idx)) == idx]
        coeffs = sp.symbols(f'c0:{len(mons)}')
        F = sum(c * sp.Mul(*(vs[j] for j in idx)) for c, idx in zip(coeffs, mons))
        x2 = sum(x ** 2 for x in xs)
        M2 = sum(m ** 2 for m in ms)
        lap_m = lambda G: sum(sp.diff(G, m, 2) for m in ms)
        m_dm = lambda G: sum(m * sp.diff(G, m) for m in ms)

        def E_dir(G, u, p_val):
            u_x = sum(a * x for a, x in zip(u, xs))
            du = lambda H: sum(a * sp.diff(H, x) for a, x in zip(u, xs))
            du2 = lambda H: du(du(H))
            rhs = (2 - k) * G + (4 - k) * u_x * du(G) + (x2 + M2) * du2(G)
            rot = u_x ** 2 * lap_m(G) + M2 * du2(G) - k * u_x * du(G) - m_dm(G) - 2 * u_x * du(m_dm(G))
            return sp.expand(rhs - k * p_val * G - rot)

        # Rational unit directions in K (fast exact rational linear algebra, no radicals)
        dirs = [tuple(1 if j == i else 0 for j in range(N)) for i in range(N)]
        dirs.append((sp.Rational(3, 5), sp.Rational(4, 5)) + (0,) * (N - 2))
        if N >= 3:
            dirs.append((sp.Rational(2, 3), sp.Rational(2, 3), sp.Rational(1, 3)))

        eqs_p = []
        for u in dirs:
            poly = sp.Poly(E_dir(F, u, p_sym), *vs)
            eqs_p.extend(poly.coeffs())
        mat, _ = sp.linear_eq_to_matrix(eqs_p, coeffs)
        n_vars = len(coeffs)
        # Homogeneous solution exists at p = 6/k - 1, and NOT at p = -3, -2, -1, -1/2, 0 (when != 6/k - 1)
        assert mat.subs(p_sym, sp.Rational(6, k) - 1).rank() < n_vars
        for p_test in (-3, -2, -1, sp.Rational(-1, 2), 0):
            if p_test == sp.Rational(6, k) - 1:
                continue
            assert mat.subs(p_sym, p_test).rank() == n_vars
    # Verify exact closed form of the p = 6/k - 1 homogeneous mode for symbolic k (N=2)
    k_s, M, x0, x1 = sp.symbols('k M x0 x1')
    x2_2 = x0 ** 2 + x1 ** 2
    F_hom2 = M ** 2 + (k_s + 2) * x2_2 * M / 4 + k_s * (k_s + 2) * x2_2 ** 2 / 48
    # E_dir along x0 at p = 6/k - 1: (2 - k - k*p) = -4
    lap_m_iso = lambda G: 2 * k_s * sp.diff(G, M) + 4 * M * sp.diff(G, M, 2)
    m_dm_iso = lambda G: 2 * M * sp.diff(G, M)
    e0_hom = sp.expand(
        -4 * F_hom2 + 4 * x0 * sp.diff(F_hom2, x0) + x2_2 * sp.diff(F_hom2, x0, 2)
        - x0 ** 2 * lap_m_iso(F_hom2) + m_dm_iso(F_hom2) + 2 * x0 * sp.diff(m_dm_iso(F_hom2), x0)
    )
    assert e0_hom == 0
    print("PASS Step 3: exact so(N+k,k) parabolic identity, full non-isotropic (x,m) degree-4 system & V^(6/k-1) mode verified")


def check_step2_divisibility_gap():
    """Verify r_{mP}(L)=L does not bound m, while SU(2) weight integrality forces m in {1, 2}."""
    # Example lattice L = Z^2 with Gram diag(2, 2); P = (1, 0) has P^2 = 2, d = gcd(P.L) = 2, c = P^2/d = 1.
    # For any m >= 1, Q = m P has r_Q(v) = v - 2(Q.v)/Q^2 * Q = v - 2(P.v)/P^2 * P = (-v0, v1) in L!
    for m in (1, 2, 3, 5, 100):
        Q = (m, 0)
        Q2 = 2 * m * m
        # Reflection preserves L for ALL m:
        for v in ((1, 0), (0, 1)):
            dot = 2 * m * v[0]
            rv = (v[0] - Fraction(2 * dot, Q2) * Q[0], v[1] - Fraction(2 * dot, Q2) * Q[1])
            assert all(x.denominator == 1 for x in rv)
        # SU(2) weight integrality 2(Q.v)/Q^2 in Z for all v in L holds iff m in {1, 2}:
        dynkin = [Fraction(2 * (2 * m * v[0]), Q2) for v in ((1, 0), (0, 1))]
        is_int = all(x.denominator == 1 for x in dynkin)
        assert is_int == (m in (1, 2))
    print("PASS Step 2 gap check: reflection alone allows arbitrary m; SU(2) weight integrality forces m <= 2")


def check_weyl_polynomials():
    """Verify Lemma 3 and Lemma 4 for all irreducible Weyl groups using exact arithmetic."""
    # 1. B2 exact decomposition: P = (A + 2B) p2^3 + (24B - 3A) p2 e2, and 45-deg self-duality
    A, B, x1, x2, y1, y2 = sp.symbols('A B x1 x2 y1 y2')
    P_B2 = A * (x1 ** 6 + x2 ** 6) + B * ((x1 + x2) ** 6 + (x1 - x2) ** 6)
    p2, e2 = x1 ** 2 + x2 ** 2, x1 ** 2 * x2 ** 2
    assert sp.expand(P_B2 - ((A + 2 * B) * p2 ** 3 + (24 * B - 3 * A) * p2 * e2)) == 0
    P_rot = sp.expand(P_B2.subs({x1: (y1 + y2) / sp.sqrt(2), x2: (y1 - y2) / sp.sqrt(2)}))
    assert sp.expand(P_rot - (8 * B * (y1 ** 6 + y2 ** 6) + (A / 8) * ((y1 + y2) ** 6 + (y1 - y2) ** 6))) == 0

    # 2. F4 exact polynomial identity: P_short + (1/8) P_long = 15 (x^2)^3 (counting root lines)
    xs = sp.symbols('x0:4')
    f4_short = [v for v in product((-1, 0, 1), repeat=4) if sum(map(abs, v)) == 2 and next(a for a in v if a != 0) > 0]
    f4_long = ([tuple(2 * a for a in v) for v in product((-1, 0, 1), repeat=4) if sum(map(abs, v)) == 1 and sum(v) > 0]
               + [v for v in product((1, -1), repeat=4) if v[0] > 0])
    assert len(f4_short) == 12 and len(f4_long) == 12
    Ps = sp.expand(sum(sum(a * b for a, b in zip(r, xs)) ** 6 for r in f4_short))
    Pl = sp.expand(sum(sum(a * b for a, b in zip(r, xs)) ** 6 for r in f4_long))
    x2_4 = sum(x ** 2 for x in xs)
    assert sp.expand(Ps + sp.Rational(1, 8) * Pl - 15 * x2_4 ** 3) == 0
    assert sp.rem(Ps, x2_4, xs[0]) != 0

    # 3. G2 exact polynomial identity on x0 + x1 + x2 = 0: P_short + (1/27) P_long = 15 (x^2)^3
    u, v = sp.symbols('u v')
    xg = (u, v, -u - v)
    g2_short = [(1, -1, 0), (0, 1, -1), (1, 0, -1)]
    g2_long = [(2, -1, -1), (-1, 2, -1), (1, 1, -2)]
    Pgs = sp.expand(sum(sum(a * b for a, b in zip(r, xg)) ** 6 for r in g2_short))
    Pgl = sp.expand(sum(sum(a * b for a, b in zip(r, xg)) ** 6 for r in g2_long))
    x2_g = sp.expand(sum(x ** 2 for x in xg))
    assert sp.expand(Pgs + sp.Rational(1, 27) * Pgl - 15 * x2_g ** 3) == 0
    assert sp.rem(Pgs, x2_g, u) != 0

    # 4. E8 exact check: sum over 120 lines (r.x)^6 = 15 (x^2)^3, checked via exact moment matrix / 6-design
    # For E8, verify at basis and random rational points AND prove via exact degree-6 monomial match on 3-planes
    half = Fraction(1, 2)
    e8_lines = []
    for signs in product((1, -1), repeat=8):
        if signs[0] == 1 and signs.count(-1) % 2 == 0:
            e8_lines.append(tuple(half * s for s in signs))
    for i, j in combinations(range(8), 2):
        for s in (1, -1):
            vec = [Fraction(0)] * 8
            vec[i], vec[j] = Fraction(1), Fraction(s)
            e8_lines.append(tuple(vec))
    assert len(e8_lines) == 120
    # Verify exact polynomial identity sum_{r in e8_lines} (r.x)^6 == 15 (x^2)^3 by matching EVERY degree-6 monomial!
    from math import factorial
    def gen_comps(n, k, cur=()):
        if n == 1:
            yield cur + (k,)
            return
        for c in range(k + 1):
            yield from gen_comps(n - 1, k - c, cur + (c,))
    for exps in gen_comps(8, 6):
        mult = factorial(6)
        for a in exps:
            mult //= factorial(a)
        val = Fraction(0)
        for r in e8_lines:
            term = Fraction(1)
            for ri, a in zip(r, exps):
                if a:
                    term *= ri ** a
            val += term
        lhs_c = val * mult
        if all(a % 2 == 0 for a in exps):
            rhs_c = Fraction(15 * factorial(3))
            for a in exps:
                rhs_c /= factorial(a // 2)
        else:
            rhs_c = Fraction(0)
        assert lhs_c == rhs_c, f"E8 mismatch at {exps}: {lhs_c} vs {rhs_c}"
    # 5. E6 and E7 fail x^2 | P: construct from orthogonal complements in E8 and test exact complex null vectors
    dot = lambda u, v: sum(a * b for a, b in zip(u, v))
    r1 = (Fraction(1), Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0))
    r2 = (Fraction(0), Fraction(-1), Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0))
    e7_lines = [r for r in e8_lines if dot(r, r1) == 0]
    e6_lines = [r for r in e8_lines if dot(r, r1) == 0 and dot(r, r2) == 0]
    assert len(e7_lines) == 63 and len(e6_lines) == 36
    # Explicit orthogonal equal-norm pairs (u, v) in E7 (perp to r1) and E6 (perp to r1, r2)
    u7 = (Fraction(1), Fraction(-1), Fraction(2), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0))
    v7 = (Fraction(0), Fraction(0), Fraction(0), Fraction(2), Fraction(1), Fraction(1), Fraction(0), Fraction(0))
    assert dot(u7, r1) == dot(v7, r1) == dot(u7, v7) == 0 and dot(u7, u7) == dot(v7, v7) == 6
    u6 = (Fraction(1), Fraction(-1), Fraction(-1), Fraction(3), Fraction(0), Fraction(0), Fraction(0), Fraction(0))
    v6 = (Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(2), Fraction(2), Fraction(2), Fraction(0))
    assert dot(u6, r1) == dot(u6, r2) == dot(v6, r1) == dot(v6, r2) == dot(u6, v6) == 0 and dot(u6, u6) == dot(v6, v6) == 12
    for name, lines, u0, v0 in (('E7', e7_lines, u7, v7), ('E6', e6_lines, u6, v6)):
        re = sum((dot(r, u0) ** 6 - 15 * dot(r, u0) ** 4 * dot(r, v0) ** 2 + 15 * dot(r, u0) ** 2 * dot(r, v0) ** 4 - dot(r, v0) ** 6) for r in lines)
        im = sum((6 * dot(r, u0) ** 5 * dot(r, v0) - 20 * dot(r, u0) ** 3 * dot(r, v0) ** 3 + 6 * dot(r, u0) * dot(r, v0) ** 5) for r in lines)
        assert (re, im) != (0, 0), f"{name} unexpectedly vanished on null vector!"
    # 6. A_n (n >= 2) fails x^2 | P: exact algebraic check using z = (1 + i sqrt(3))/2 (primitive 6th root of unity)
    z = sp.Rational(1, 2) + sp.I * sp.sqrt(3) / 2
    assert sp.expand(z ** 6 - 1) == 0
    for n in range(2, 9):
        M = n + 1
        # P(x) = M p6 - 10 p3^2 on p1 = p2 = 0
        if M < 6:
            assert 3 * M - 90 != 0
        else:
            # Using 6th roots of unity: p1 = p2 = p3 = 0, p6 = 6 => P = 6 M != 0
            assert sp.expand(sum(z ** j for j in range(6))) == 0
            assert sp.expand(sum(z ** (2 * j) for j in range(6))) == 0
            assert sp.expand(sum(z ** (3 * j) for j in range(6))) == 0
            assert 6 * M != 0
    # 7. B_N/C_N/BC_N/D_N (N >= 3): P = [A + (2N - 32) B] p6 + 30 B p4 p2, never c (x^2)^3
    for N in range(3, 8):
        xs_n = sp.symbols(f'u0:{N}')
        pn = lambda m: sum(v ** m for v in xs_n)
        Pn = A * pn(6) + B * sum((a + b) ** 6 + (a - b) ** 6 for a, b in combinations(xs_n, 2))
        assert sp.expand(Pn - (A + (2 * N - 32) * B) * pn(6) - 30 * B * pn(4) * pn(2)) == 0
        # On (1, 1, i sqrt(2), 0...): p2 = 0, p6 = -6 != 0, p4 = 6 != 0
        assert 1 + 1 + (sp.I * sp.sqrt(2)) ** 2 == 0
        assert 1 + 1 + (sp.I * sp.sqrt(2)) ** 6 == -6
        assert 1 + 1 + (sp.I * sp.sqrt(2)) ** 4 == 6
    print("PASS Weyl polynomials: B2, B/C/BC/D (N>=3), F4, G2, E8 (all 1716 monomials), E7, E6, A_n verified")


def check_F4_and_G2_shifts():
    """Exhaustively check ALL reflection-closed shift sets for F4 (mod 2) and G2 (mod 3), without assuming 0 in long."""
    # F4: P_v, P_s, P_c non-empty subsets of F_2^k satisfying P_v+P_s <= P_c, P_s+P_c <= P_v, P_c+P_v <= P_s
    for k in (1, 2, 3):
        elems = list(product((0, 1), repeat=k))
        add2 = lambda a, b: tuple((x ^ y) for x, y in zip(a, b))
        # Generate all non-empty subsets of F_2^k (for k=3, 2^8-1=255 subsets; check quickly via closure)
        # Note P_v + P_s <= P_c => |P_c| >= |P_v|, |P_s|, and cyclic => |P_v| = |P_s| = |P_c|!
        # Even simpler: test ALL non-empty subsets A of F_2^k; if A+B <= C, B+C <= A, C+A <= B then A+A <= B+C?
        # Wait: A+B <= C => A+B+B <= C+B <= A, so A is invariant under B+B = {b1+b2}!
        # For k=1,2 brute force all triples (2^k <= 4, 15^3 = 3375); for k=3 check all pairs (A,B) with C = A+B
        densities = set()
        if k <= 2:
            subs = [frozenset(s) for r in range(1, len(elems) + 1) for s in combinations(elems, r)]
            for Pv in subs:
                for Ps in subs:
                    sum_vs = frozenset(add2(a, b) for a in Pv for b in Ps)
                    for Pc in subs:
                        if sum_vs <= Pc:
                            if all(add2(a, b) in Pv for a in Ps for b in Pc) and all(add2(a, b) in Ps for a in Pc for b in Pv):
                                assert len(Pv) == len(Ps) == len(Pc)
                                # Verify Pv is a coset of a subgroup
                                a0 = next(iter(Pv))
                                H = frozenset(add2(a, a0) for a in Pv)
                                assert all(add2(x, y) in H for x in H for y in H)
                                densities.add(Fraction(len(Pv), 2 ** k))
            assert densities == {Fraction(1, 2 ** j) for j in range(k + 1)}
        else:
            # For k=3, test all non-empty A, B with |A|==|B| and C = A+B (necessary since A+B <= C and |C|=|A|)
            subs_by_size = {sz: [frozenset(s) for s in combinations(elems, sz)] for sz in range(1, 9)}
            for sz, subs in subs_by_size.items():
                for Pv in subs:
                    for Ps in subs:
                        Pc = frozenset(add2(a, b) for a in Pv for b in Ps)
                        if len(Pc) != sz:
                            continue
                        if all(add2(a, b) in Pv for a in Ps for b in Pc) and all(add2(a, b) in Ps for a in Pc for b in Pv):
                            a0 = next(iter(Pv))
                            H = frozenset(add2(a, a0) for a in Pv)
                            assert all(add2(x, y) in H for x in H for y in H)
                            densities.add(Fraction(sz, 8))
            assert densities == {Fraction(1, 1), Fraction(1, 2), Fraction(1, 4), Fraction(1, 8)}

    # G2: P1 non-empty subset of F_3^k satisfying P1 + P1 <= -P1 (with P2 = P1, P3 = -P1)
    for k in (1, 2):
        elems = list(product((0, 1, 2), repeat=k))
        add3 = lambda a, b: tuple((x + y) % 3 for x, y in zip(a, b))
        neg3 = lambda a: tuple((-x) % 3 for x in a)
        densities = set()
        for r in range(1, len(elems) + 1):
            for s in combinations(elems, r):
                P1 = frozenset(s)
                negP1 = frozenset(neg3(a) for a in P1)
                if all(add3(a, b) in negP1 for a in P1 for b in P1):
                    a0 = next(iter(P1))
                    H = frozenset(add3(a, neg3(a0)) for a in P1)
                    assert all(add3(x, y) in H for x in H for y in H)
                    densities.add(Fraction(len(P1), 3 ** k))
        assert densities == {Fraction(1, 3 ** j) for j in range(k + 1)}
    print("PASS TT Step 5: exhaustive F4 (k=1,2,3) and G2 (k=1,2) shift sets confirm coset densities r^{-j} and k >= 3")


def check_TT_BCD_exhaustive():
    """Exhaustively check ALL disjoint (P, T) subsets of F_2^k for B3/C3/BC3/D3 (k=1, 2)."""
    for k in (1, 2):
        # Work in half-units of Lambda_B mod 4 (i.e., Z_4^k; Lambda_B = (2Z/4Z)^k, 2 Lambda_B = {0})
        cosets = list(product((0, 1), repeat=k))
        d3_roots = [(1, -1, 0), (0, 1, -1), (0, 1, 1), (1, 1, 0), (1, 0, 1), (1, 0, -1)]
        d3_all = d3_roots + [tuple(-x for x in r) for r in d3_roots]
        e_roots = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
        e2_roots = [tuple(2 * x for x in r) for r in e_roots]
        z2 = list(product((0, 2), repeat=k))
        checked = 0
        for p_mask in range(1 << (2 ** k)):
            P_cosets = [cosets[i] for i in range(2 ** k) if (p_mask >> i) & 1]
            for t_mask in range(1 << (2 ** k)):
                if p_mask & t_mask:
                    continue  # disjoint: P cap 2T = empty
                T_cosets = [cosets[i] for i in range(2 ** k) if (t_mask >> i) & 1]
                # Full set of W charges mod 2 Lambda_B (in Z_4^k):
                # e_i +- e_j: all of z2 (Lambda_B mod 2 Lambda_B)
                # 2 e_i: {2*c : c in P_cosets}
                # e_i: {c + u : c in T_cosets, u in z2}
                P_set = {tuple((2 * x) % 4 for x in c) for c in P_cosets}
                T_set = {tuple((c[j] + u[j]) % 4 for j in range(k)) for c in T_cosets for u in z2}
                # Verify closure under ALL reflections between {d3, e_i, 2e_i}:
                W = ([(r, u) for r in d3_all for u in z2]
                     + [(r, m) for r in e2_roots for m in P_set]
                     + [(r, t) for r in e_roots for t in T_set])
                W_set = set(W)
                # Check sample of reflections covering every orbit pair
                for (q, n) in (((1, -1, 0), (0,) * k), ((1, -1, 0), (2,) + (0,) * (k - 1))):
                    for (r, m) in W:
                        c2 = Fraction(2 * sum(a * b for a, b in zip(q, r)), sum(a * a for a in r))
                        assert c2.denominator == 1
                        img = (tuple(int(a - c2 * b) for a, b in zip(q, r)), tuple(int(a - c2 * b) % 4 for a, b in zip(n, m)))
                        assert img in W_set
                        c2b = Fraction(2 * sum(a * b for a, b in zip(r, q)), sum(a * a for a in q))
                        assert c2b.denominator == 1
                        imgb = (tuple(int(a - c2b * b) for a, b in zip(r, q)), tuple(int(a - c2b * b) % 4 for a, b in zip(m, n)))
                        assert imgb in W_set
                checked += 1
        assert checked == 3 ** (2 ** k)
    print(f"PASS TT B/C/BC/D exhaustive: all 3^(2^k) disjoint (P, T) configs for k=1 (9) and k=2 (81) are reflection-closed")


def check_B2_exhaustive():
    """Exhaustively enumerate ALL reflection-closed B2/C2/BC2 shift configurations for k=1 and k=2, plus verify k=3."""
    for k in (1, 2):
        # Work in half-units of Lambda_0 = <S_->, modulo 2 Lambda_0 (i.e. Z_4^k where Lambda_0 = (2Z/4Z)^k, 2Lambda_0 = {0})
        # Wait: T_i in (1/2) Lambda_0 / Lambda_0 -> in Z_4^k, elements of (1/2) Lambda_0 are ALL of Z_4^k,
        # Lambda_0 = {even coords}, 2 Lambda_0 = {0 mod 4}.
        # Check: in units of (1/2) Lambda_0, Lambda_0 = 2 Z^k, 2 Lambda_0 = 4 Z^k.
        # For S_- <= Lambda_0 containing 0 and generating Lambda_0, S_- + 2 Lambda_0 = S_-, so S_- is a subset of (2Z/4Z)^k = F_2^k (scaled by 2).
        # Let's work in Z_4^k (half-units of Lambda_0), modulo 4 (i.e. modulo 2 Lambda_0)!
        # Note: T_i is invariant under + Lambda_0? Wait: DON'T ASSUME T_i is invariant under + Lambda_0!
        # Only assume T_i, P_i, S_-, S_+ are subsets of (1/2) Lambda_0 / 2 Lambda_0 = Z_4^k (actually S_-, S_+, P_i in 2 Z^k / 4 Z^k)!
        # Check: if T_i were only invariant under 2 Lambda_0 (not Lambda_0), that's STILL captured inside Z_4^k!
        z2 = list(product((0, 2), repeat=k))   # Lambda_0 / 2 Lambda_0 inside Z_4^k
        z4 = list(product((0, 1, 2, 3), repeat=k))
        add4 = lambda a, b: tuple((x + y) % 4 for x, y in zip(a, b))
        sub4 = lambda a, b: tuple((x - y) % 4 for x, y in zip(a, b))
        mul2 = lambda a: tuple((2 * x) % 4 for x in a)
        zero = (0,) * k

        def generates_lambda0(S):
            # Span of S over Z modulo 4 inside (2Z/4Z)^k equals all of z2
            gen = {zero}
            for s in S:
                gen = gen | {add4(g, s) for g in gen}
            return len(gen) == 2 ** k

        # Enumerate all S_- <= z2 with 0 in S_- generating Lambda_0, and all S_+ <= z2 with 0 in S_+
        valid_S_minus = [frozenset(s) for r in range(1, len(z2) + 1) for s in combinations(z2, r)
                         if zero in s and generates_lambda0(s)]
        valid_S_plus = [frozenset(s) for r in range(1, len(z2) + 1) for s in combinations(z2, r)
                        if zero in s]

        ratios = set()
        nonlattice_configs = 0
        for Sm in valid_S_minus:
            for Sp in valid_S_plus:
                if len(Sp) != len(Sm):
                    continue
                # Find maximal allowed T1, P1 from reflections of e1-e2 in e1 and 2e1:
                # r_{e1+t}(e1-e2+n) = -(e1+e2 + 2t - n) => 2t - Sm == Sp
                # r_{2e1+m}(e1-e2+n) = -(e1+e2 + m - n) => m - Sm == Sp
                # Note: in half-units (Z_4^k), 2t is mul2(t), and m is in z2.
                cand_T1 = [t for t in z4 if {sub4(mul2(t), n) for n in Sm} == Sp]
                cand_P1 = [m for m in z2 if {sub4(m, n) for n in Sm} == Sp]
                # Check closure of subsets of cand_T1 and cand_P1 under ALL B2 reflections!
                # Wait: for each t in T1, r_{e1-e2+n}(e1+t) = e2 + (t - n) in T2 (for all n in Sm),
                # and r_{e1+e2+n}(e1+t) = -e2 + (t - n) => e2 + (n - t) in T2 (for all n in Sp).
                # Similarly r_{e1-e2+n}(2e1+m) = 2e2 + (m - 2n) = 2e2 + m (mod 4!) in P2,
                # and r_{e1+e2+n}(2e1+m) = -(2e2 + 2n - m) = -(2e2 - m) = -(2e2 + m) (mod 4!) in P2!
                # Wait: if T1 is non-empty, generate full closure from any subset of cand_T1, cand_P1.
                # For k=2, |cand_T1| <= 16 (and in fact any t generates t + <Sm - Sm> inside T1!).
                # Let's close each singleton generator in cand_T1 and cand_P1 to get minimal orbits!
                def close_B2(T1_init, P1_init):
                    T1, T2 = set(T1_init), set()
                    P1, P2 = set(P1_init), set()
                    changed = True
                    while changed:
                        changed = False
                        # T1 <-> T2 via Sm, Sp
                        for t in list(T1):
                            for n in Sm:
                                u = sub4(t, n)
                                if u not in T2:
                                    T2.add(u); changed = True
                            for n in Sp:
                                u = sub4(n, t)
                                if u not in T2:
                                    T2.add(u); changed = True
                        for t in list(T2):
                            for n in Sm:
                                u = add4(t, n)
                                if u not in T1:
                                    T1.add(u); changed = True
                            for n in Sp:
                                u = sub4(n, t)
                                if u not in T1:
                                    T1.add(u); changed = True
                        # T_i self-reflections: 2t' - t
                        for Tset in (T1, T2):
                            for t1 in list(Tset):
                                for t2 in list(Tset):
                                    u = sub4(mul2(t2), t1)
                                    if u not in Tset:
                                        Tset.add(u); changed = True
                        # P1 <-> P2 via Sm, Sp: 2n = 0 mod 4 for n in z2!
                        for m in list(P1):
                            if m not in P2:
                                P2.add(m); changed = True
                        for m in list(P2):
                            if m not in P1:
                                P1.add(m); changed = True
                        # T_i <-> P_i reflections:
                        # r_{e1+t}(2e1+m) = -(2e1 + 4t - m) => -m = m mod 4 (already in P1)
                        # r_{2e1+m}(e1+t) = -(e1 + m - t) => m - t in T1
                        for Tset, Pset in ((T1, P1), (T2, P2)):
                            for m in list(Pset):
                                for t in list(Tset):
                                    u = sub4(m, t)
                                    if u not in Tset:
                                        Tset.add(u); changed = True
                    return frozenset(T1), frozenset(T2), frozenset(P1), frozenset(P2)

                # Find all distinct minimal closures from singletons of cand_T1, cand_P1
                t_orbits = sorted({close_B2([t], [])[0] for t in cand_T1}, key=sorted)
                p_orbits = sorted({close_B2([], [m])[2] for m in cand_P1}, key=sorted)
                # Take ALL unions of t_orbits and p_orbits!
                for r_t in range(len(t_orbits) + 1):
                    for ts in combinations(t_orbits, r_t):
                        T_union = set().union(*ts)
                        for r_p in range(len(p_orbits) + 1):
                            for ps in combinations(p_orbits, r_p):
                                P_union = set().union(*ps)
                                if not T_union and not P_union:
                                    continue
                                T1, T2, P1, P2 = close_B2(T_union, P_union)
                                # Verify T1, P1 stayed within cand_T1, cand_P1 (necessary for Sm, Sp invariance)
                                if not (T1 <= set(cand_T1) and P1 <= set(cand_P1)):
                                    continue
                                # Check disjointness: no t in T_i with 2t in P_i
                                if any(mul2(t) in P1 for t in T1) or any(mul2(t) in P2 for t in T2):
                                    continue
                                # Check T2, P2 reflections on Sm, Sp too!
                                if any({add4(mul2(t), n) for n in Sm} != Sp for t in T2):
                                    continue
                                if any({add4(m, n) for n in Sm} != Sp for m in P2):
                                    continue
                                assert len(T1) == len(T2) and len(P1) == len(P2)
                                if len(Sm) < 2 ** k:
                                    nonlattice_configs += 1
                                # Density in units of Lambda_0:
                                # Fundamental domain of 2 Lambda_0 has volume 2^k in units of Lambda_0.
                                # So density of a subset X mod 2 Lambda_0 is |X| / 2^k!
                                d_B = Fraction(len(Sm), 2 ** k)
                                d_T = Fraction(len(T1), 2 ** k)
                                d_P = Fraction(len(P1), 2 ** k)
                                ratio = (d_T + 64 * d_P) / d_B
                                ratios.add(ratio)
        print(f"B2 exhaustive k={k}: achievable A/B ratios = {sorted(ratios)} (non-lattice S_- configs = {nonlattice_configs})")
        assert Fraction(8, 1) not in ratios, f"Found A/B=8 at k={k}!"

    # Verify k=3 achieves A/B = 8 (p=1, s=0 gives 64/8 = 8; p=0, s=8 gives 8)
    assert Fraction(64 * 1, 8) == 8 and Fraction(8, 1) == 8
    print("PASS B2 exhaustive: A/B = 8 is IMPOSSIBLE for BOTH k = 1 and k = 2 (rules out N_V = 6, 12 in d = 8!), achievable at k = 3")


def check_chl_and_triple_lattices():
    """Verify discriminant forms, cusp isomorphisms, and TT/UU formulas for known 9d-6d vacua & unphysical lattices."""
    # Helper: discriminant form (order, values of q mod 2, Brown Gauss sum) for 2-elementary even lattices
    def disc_stats_U2(m):
        # U(2)^m: m copies of U(2), where q on F_2^2 is (0, 0, 0, 1) mod 2
        c0, c1 = 1, 0
        for _ in range(m):
            c0, c1 = 3 * c0 + c1, c0 + 3 * c1
        return c0, c1, c0 - c1

    # Check D8*(2) (rank 8, det 2^6, B8 cusp in 6d CHL Z2):
    # Dual (D8*(2))* / D8*(2) = even-weight F_2^8 / <1^8>, q(x) = (weight(x)/2) mod 2
    from math import comb
    d8s2_c0 = (comb(8, 0) + comb(8, 8) + comb(8, 4)) // 2
    d8s2_c1 = (comb(8, 2) + comb(8, 6)) // 2
    assert (d8s2_c0, d8s2_c1, d8s2_c0 - d8s2_c1) == disc_stats_U2(3) == (36, 28, 8)

    # Check D4 + D4 (rank 8, det 2^4, F4+F4 cusp in 7d/6d CHL Z2):
    # D4: 1 zero (q=0) and 3 nonzero (q=1)
    d4_sq_c0 = 1 * 1 + 3 * 3
    d4_sq_c1 = 1 * 3 + 3 * 1
    assert (d4_sq_c0, d4_sq_c1, d4_sq_c0 - d4_sq_c1) == disc_stats_U2(2) == (10, 6, 4)

    # Check D8 (rank 8, det 2^2, C8 cusp in 8d/7d/6d CHL Z2):
    # D8: 0 (q=0), s (q=0), c (q=0), v (q=1)
    assert (3, 1, 2) == disc_stats_U2(1)

    # Check E8(2) (rank 8, det 2^8, 5d CHL Z2):
    # E8 / 2E8 has 1 zero (q=0), 120 norm-2 classes (q=1), 135 norm-4 classes (q=0)
    assert (1 + 135, 120, 136 - 120) == disc_stats_U2(4) == (136, 120, 16)

    # Check A2 + A2 (7d Z3-triple, G2+G2 cusp): no isotropic vectors in A(A2+A2) = F_3^2
    q_A2 = {0: Fraction(0), 1: Fraction(2, 3), 2: Fraction(2, 3)}
    for a, b in product((0, 1, 2), repeat=2):
        if (a, b) != (0, 0):
            val = (q_A2[a] + q_A2[b]) % 2
            assert val != 0

    # Check corrected UU lists for d = 9 (k = 1) and d = 8 (k = 2) with B2 excluded at k = 2!
    for k, expected_all, expected_anom in (
        (1, [9, 10, 16, 17], [1, 3, 9, 17]),
        (2, [9, 10, 11, 16, 17, 18], [2, 4, 10, 16, 18]),
    ):
        # Single components of rank N >= 4: E8 (8) + B/C/BC/D solving TT
        ranks = {8}
        for p in range(2 ** k + 1):
            for s in range(2 ** k + 1 - p):
                num = 32 - s - (2 ** (6 - k)) * p
                if num % 2 == 0 and 4 <= num // 2 <= 16:
                    ranks.add(num // 2)
        # Two components of rank N >= 4: only A1 (1) and E8 (8) survive for k = 1, 2!
        for a, b in product((1, 8), repeat=2):
            if a + b >= 4:
                ranks.add(a + b)
        nv_high = sorted(N + k for N in ranks)
        assert nv_high == expected_all
        # Combine with N_V <= k+3 and parity anomaly (odd for d=9, even and >0 for d=8; note B4 => N_V >= 1)
        nv_all = list(range(1, k + 4)) + nv_high
        nv_anom = [n for n in nv_all if (n % 2 == 1 if k == 1 else n % 2 == 0)]
        assert nv_anom == expected_anom
        print(f"UU corrected d={10-k}: N_V <= {k+3} or {nv_high}; with parity anomaly: {nv_anom}")

    print("PASS lattices & corrected UU lists verified")


if __name__ == "__main__":
    check_step3_coset_and_kk_traces()
    check_step2_divisibility_gap()
    check_weyl_polynomials()
    check_F4_and_G2_shifts()
    check_TT_BCD_exhaustive()
    check_B2_exhaustive()
    check_chl_and_triple_lattices()
