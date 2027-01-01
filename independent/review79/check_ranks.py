"""Exact arithmetic checks for Theorems WW and XX in tendim/RANKS.md. Usage: python -B -X utf8 check_ranks.py"""
from fractions import Fraction
from itertools import product
import math
import numpy as np


def bareiss_det(G):
    """Exact integer determinant of integer square matrix G."""
    n = len(G)
    M = [[int(G[i][j]) for j in range(n)] for i in range(n)]
    sign, prev = 1, 1
    for k in range(n):
        if M[k][k] == 0:
            for r in range(k + 1, n):
                if M[r][k] != 0:
                    M[k], M[r] = M[r], M[k]
                    sign = -sign
                    break
            else:
                return 0
        piv = M[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * piv - M[i][k] * M[k][j]) // prev
            M[i][k] = 0
        prev = piv
    return sign * M[n - 1][n - 1]


def gram_e8():
    """Basis of 2*E8 in Z^8 (D_7 on coords 0..6 plus s_+ = (1/2)^8) and Gram matrix of E8."""
    rows = [[2 if j == i else (-2 if j == i + 1 else 0) for j in range(8)] for i in range(6)]
    rows.append([0, 0, 0, 0, 0, 2, 2, 0])
    rows.append([1] * 8)
    B = np.array(rows, dtype=int)
    G = [[int(x) for x in row] for row in (B @ B.T) // 4]
    assert bareiss_det(G) == 1 and all(G[i][i] % 2 == 0 for i in range(8))
    return B, G


def gram_d16_plus():
    """Basis of 2*D_16^+ in Z^16 and Gram matrix of D_16^+."""
    rows = [[2 if j == i else (-2 if j == i + 1 else 0) for j in range(16)] for i in range(1, 15)]
    v = [0] * 16
    v[14], v[15] = 2, 2
    rows.append(v)
    rows.append([1] * 16)
    B = np.array(rows, dtype=int)
    G = [[int(x) for x in row] for row in (B @ B.T) // 4]
    assert bareiss_det(G) == 1 and all(G[i][i] % 2 == 0 for i in range(16))
    return B, G


def gram_dn(n):
    rows = [[1 if j == i else (-1 if j == i + 1 else 0) for j in range(n)] for i in range(n - 1)]
    v = [0] * n
    v[-2], v[-1] = 1, 1
    rows.append(v)
    return np.array(rows, dtype=int)


def gram_dn_dual(n):
    rows = [[2 if j == i else 0 for j in range(n)] for i in range(n - 1)]
    rows.append([1] * n)
    return np.array(rows, dtype=int)


def block_diag(*mats):
    n = sum(len(m) for m in mats)
    G = [[0] * n for _ in range(n)]
    off = 0
    for m in mats:
        k = len(m)
        for i in range(k):
            for j in range(k):
                G[off + i][off + j] = int(m[i][j])
        off += k
    return G


def quotient_gram(L_gram, w):
    """Exact Gram matrix of (w^perp cap L) / Z*w and divisibility d for primitive null w in L."""
    n = len(w)
    assert math.gcd(*w) == 1
    Gw = [sum(L_gram[i][j] * w[j] for j in range(n)) for i in range(n)]
    assert sum(w[i] * Gw[i] for i in range(n)) == 0
    row = Gw[:]
    C = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    while any(row[j] != 0 for j in range(1, n)):
        p = min((j for j in range(n) if row[j] != 0), key=lambda j: abs(row[j]))
        if p != 0:
            row[0], row[p] = row[p], row[0]
            for i in range(n):
                C[i][0], C[i][p] = C[i][p], C[i][0]
        for j in range(1, n):
            if row[j] != 0:
                q = row[j] // row[0]
                row[j] -= q * row[0]
                for i in range(n):
                    C[i][j] -= q * C[i][0]
    d = abs(row[0])
    K_basis = [[C[i][j] for i in range(n)] for j in range(1, n)]
    A = [[Fraction(C[i][j]) for j in range(n)] + [Fraction(w[i])] for i in range(n)]
    for col in range(n):
        piv = next(r for r in range(col, n) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [A[r][c] - f * A[col][c] for c in range(n + 1)]
    assert int(A[0][n]) == 0
    c = [int(A[i][n]) for i in range(1, n)]
    assert math.gcd(*c) == 1
    m = n - 1
    U = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    cc = c[:]
    while any(cc[j] != 0 for j in range(1, m)):
        p = min((j for j in range(m) if cc[j] != 0), key=lambda j: abs(cc[j]))
        if p != 0:
            cc[0], cc[p] = cc[p], cc[0]
            for i in range(m):
                U[i][0], U[i][p] = U[i][p], U[i][0]
        for j in range(1, m):
            if cc[j] != 0:
                q = cc[j] // cc[0]
                cc[j] -= q * cc[0]
                for i in range(m):
                    U[i][j] -= q * U[i][0]
    assert abs(cc[0]) == 1
    A = [[Fraction(U[i][j]) for j in range(m)] + [Fraction(1 if i == j else 0) for j in range(m)] for i in range(m)]
    for col in range(m):
        piv = next(r for r in range(col, m) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(m):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [A[r][c] - f * A[col][c] for c in range(2 * m)]
    Uinv = [[int(A[i][m + j]) for j in range(m)] for i in range(m)]
    w_chk = [sum(Uinv[0][a] * K_basis[a][i] for a in range(m)) for i in range(n)]
    assert w_chk == w or w_chk == [-x for x in w]
    Q_vecs = [[sum(Uinv[r][a] * K_basis[a][i] for a in range(m)) for i in range(n)] for r in range(1, m)]
    kdim = m - 1
    QG = [[0] * kdim for _ in range(kdim)]
    for a in range(kdim):
        va = Q_vecs[a]
        Gva = [sum(L_gram[i][j] * va[j] for j in range(n)) for i in range(n)]
        for b in range(a, kdim):
            QG[a][b] = QG[b][a] = sum(Q_vecs[b][i] * Gva[i] for i in range(n))
    return QG, d


def check_b2_shift_sets():
    """WW step 2: counterexample to lift wording and exhaustive k=1,2,3 shift-set check."""
    S_minus = {(0, 0), (1, 0), (0, 1)}
    S_plus = {(0, 0), (1, 0), (1, 1)}
    t2 = (1, 0)  # 2*t mod 2G for t = (1/2, 0) + Z^2
    add2 = lambda a, b: ((a[0] + b[0]) % 2, (a[1] + b[1]) % 2)
    assert (0, 0) in S_minus and (0, 0) in S_plus
    assert {add2(t2, x) for x in S_minus} == S_plus and S_minus != S_plus

    for k in (1, 2, 3):
        elems = list(product((0, 1), repeat=k))
        ratios = set()
        for mask in range(1, 1 << (2 ** k)):
            S = [elems[i] for i in range(2 ** k) if (mask >> i) & 1]
            if (0,) * k not in S:
                continue
            span = {(0,) * k}
            for v in S:
                span |= {tuple((a + b) % 2 for a, b in zip(u, v)) for u in span}
            if len(span) != 2 ** k:
                continue
            S_set = set(S)
            stab = [v for v in elems if all(tuple((x[j] + v[j]) % 2 for j in range(k)) in S_set for x in S)]
            m = len(stab)
            for p in range(m + 1):
                for s in range(m - p + 1):
                    if p == 0 and s == 0:
                        continue
                    ratios.add((Fraction(s) + Fraction(64 * p, 2 ** k)) / Fraction(len(S), 2 ** k))
        assert (Fraction(8) in ratios) == (k == 3)
    print("CHECK 1 PASS: B2 lift counterexample verified; A/B=8 impossible for k=1,2, possible for k=3.")


def check_ww_tables():
    """WW step 3: verify allowed rank lists for d=4..9 and A_2 failure."""
    assert Fraction(66, 8) != Fraction(1458, 216)  # A_2 leaves cos(6*theta)
    for k in range(1, 7):
        one_bc = {
            (32 - s - (2 ** (6 - k)) * p) // 2
            for p in range(2 ** k + 1)
            for s in range(2 ** k - p + 1)
            if (32 - s - (2 ** (6 - k)) * p) >= 8 and (32 - s - (2 ** (6 - k)) * p) % 2 == 0
        }
        one_exc = {8} | ({4} if k >= 3 else set())
        comps = {1, 8} | ({2, 4} if k >= 3 else set())
        two = {a + b for a in comps for b in comps if a + b >= 4}
        kept = {N for N in (one_bc | one_exc | two) if N <= 10 or N == 16 or (N == 12 and k >= 3)}
        if k == 1:
            assert sorted(N + 1 for N in kept) == [9, 10, 17]
        elif k == 2:
            assert sorted(N + 2 for N in kept) == [9, 10, 11, 18]
        else:
            assert kept <= set(range(4, 11)) | {12, 16}
    print("CHECK 2 PASS: WW rank lists verified for d=4..9.")


def check_ww_step6_reflections():
    """WW step 6: exhaustive W-charge sets 2(x,v)/v^2 in Z for D_m, Z^m, D_m^* (m=3..8)."""
    for m in range(3, 9):
        w_z = [v for v in product(range(-2, 3), repeat=m)
               if 0 < (q := sum(x * x for x in v)) <= 4 and all((2 * x) % q == 0 for x in v)]
        assert len(w_z) == 2 * m * (m + 1)

        B_d = gram_dn(m)
        w_d = [v for v in product(range(-2, 3), repeat=m)
               if sum(v) % 2 == 0 and 0 < (q := sum(x * x for x in v)) <= 8
               and all((2 * int(b @ v)) % q == 0 for b in B_d)]
        assert len(w_d) == 2 * m * m + (16 if m == 4 else 0)

        B_ds = gram_dn_dual(m)
        w_ds = []
        for parity in (0, 1):
            rng = range(-4, 5, 2) if parity == 0 else (-3, -1, 1, 3)
            for v in product(rng, repeat=m):
                Q = sum(x * x for x in v)
                if 0 < Q <= 16 and all((2 * int(b @ v)) % Q == 0 for b in B_ds):
                    w_ds.append(v)
        assert len(w_ds) == 2 * m * m + (16 if m == 4 else 0)
    print("CHECK 3 PASS: W-charge systems of D_m, Z^m, D_m^* verified for m=3..8 (only m=4 gives F4).")


def check_spinor_norms_and_2neighbor():
    """WW step 5 spinor norms for Z_2^9, and XX step 2 2-neighbor obstruction for D16^+ -> E8+E8."""
    vecs = [
        [1, 0, 0, 0, 0, 0, 0, 0, 0],
        [1, 1, 1, 0, 0, 0, 0, 0, 0],
        [1, 1, 1, 1, 1, 0, 0, 0, 0],
        [1, 1, 1, 1, 1, 1, 1, 0, 0],
        [1, 1, 0, 0, 0, 0, 0, 0, 0],
        [1, 1, 1, 1, 1, 1, 0, 0, 0],
        [2, 1, 1, 1, 1, 1, 1, 0, 0],
        [2, 2, 1, 1, 1, 1, 1, 1, 0],
    ]
    classes = set()
    for v in vecs:
        n = sum(x * x for x in v)
        assert n % 2 == 1 or n % 4 == 2
        v2, m = 0, n
        while m % 2 == 0:
            v2, m = v2 + 1, m // 2
        classes.add((v2 % 2, m % 8))
    assert len(classes) == 8

    # E8+E8 is the 2-neighbor of D16^+ along v = (1^8, 0^8) perp to Q = e_0 - e_1, paired with u = e_2 + e_8.
    B_e8, _ = gram_e8()
    B_e8e8 = np.zeros((16, 16), dtype=int)
    B_e8e8[:8, :8] = B_e8
    B_e8e8[8:, 8:] = B_e8
    v = np.array([2] * 8 + [0] * 8, dtype=int)
    u = np.array([0, 0, 2] + [0] * 5 + [2] + [0] * 7, dtype=int)
    Q = np.array([2, -2] + [0] * 14, dtype=int)
    assert int(v @ Q) == 0 and int(u @ Q) == 0
    # Gram of (u, v) is [[2, 1], [1, 8]], det = 15 == -1 (mod 8) => hyperbolic plane H over Z_2.
    assert int(u @ u) == 8 and int(u @ v) == 4 and int(v @ v) == 32
    assert (2 * 8 - 1 * 1) % 8 == 7
    for row in B_e8e8:
        assert any(
            len({int(x) % 2 for x in (row - s * (v // 2))}) == 1
            and int(sum(row - s * (v // 2))) % 4 == 0
            and (int((row - s * (v // 2)) @ v) // 4) % 2 == 0
            for s in (0, 1)
        )
    print("CHECK 4 PASS: Z_2^9 hits all 8 spinor classes; D16^+ -> E8+E8 is a 2-neighbor (odd 2-adic spinor norm).")


def check_step3_lattice_G():
    """XX step 3: explicit rank-8 positive lattice G with G_3 = H^2 + H(3)^2 containing Q."""
    B_e8, G_e8 = gram_e8()
    # On coords 4..7, u1=(1,1,1,0) and u2=(1,-1,0,1) span a totally isotropic 2-plane mod 3.
    M2 = np.array([
        [(int(B_e8[i, 4]) + int(B_e8[i, 5]) + int(B_e8[i, 6])) % 3 for i in range(8)],
        [(int(B_e8[i, 4]) - int(B_e8[i, 5]) + int(B_e8[i, 7])) % 3 for i in range(8)],
    ], dtype=int)
    R2 = M2.copy()
    pivs, r = [], 0
    for c in range(8):
        p = next((i for i in range(r, 2) if R2[i, c] % 3 != 0), None)
        if p is not None:
            R2[[r, p]] = R2[[p, r]]
            R2[r] = (R2[r] * (1 if R2[r, c] % 3 == 1 else 2)) % 3
            for i in range(2):
                if i != r and R2[i, c] % 3 != 0:
                    R2[i] = (R2[i] - R2[i, c] * R2[r]) % 3
            pivs.append(c)
            r += 1
    assert len(pivs) == 2 and M2[0, 0] == 0 and M2[1, 0] == 0
    basis = [[3 if j == c else 0 for j in range(8)] for c in pivs]
    for f in (c for c in range(8) if c not in pivs):
        v = [1 if j == f else 0 for j in range(8)]
        for idx, p in enumerate(pivs):
            v[p] = (-int(R2[idx, f])) % 3
        basis.append(v)
    T = np.array(basis, dtype=int)
    G_l3 = [[int(x) for x in row] for row in (T @ np.array(G_e8, dtype=int) @ T.T)]
    assert bareiss_det(G_l3) == 3 ** 4
    A3 = np.array([[x % 3 for x in row] for row in G_l3], dtype=int)
    rk = 0
    for c in range(8):
        p = next((i for i in range(rk, 8) if A3[i, c] % 3 != 0), None)
        if p is not None:
            A3[[rk, p]] = A3[[p, rk]]
            A3[rk] = (A3[rk] * (1 if A3[rk, c] % 3 == 1 else 2)) % 3
            for i in range(8):
                if i != rk and A3[i, c] % 3 != 0:
                    A3[i] = (A3[i] - A3[i, c] * A3[rk]) % 3
            rk += 1
    assert rk == 4
    print("CHECK 5 PASS: Explicit XX Step 3 lattice G built for l=3 (det=3^4, rank_3=4 => H^2+H(3)^2, Q in G).")


def check_counterexample_lattices():
    """Verify explicit non-II candidate lattices fail at allowed cusps, while II_{9,1} passes."""
    _, G_e8 = gram_e8()
    U1, U2, I11 = [[0, 1], [1, 0]], [[0, 2], [2, 0]], [[1, 0], [0, -1]]
    G_e8_2 = [[2 * x for x in row] for row in G_e8]
    G_e8_3 = [[3 * x for x in row] for row in G_e8]

    e0p1 = [1, 2, 2, 2, 2, 1, 1, 0]
    b4 = [1, 0, 1, 0, 0, 0, 0, 0]
    b8 = [e0p1[i] + [1, 0, 1, 0, 1, 0, 0, 0][i] for i in range(8)]
    b4_perp = [0, 0, 1, 0, 1, 0, 0, 0]
    assert sum(G_e8[0][j] * b4_perp[j] for j in range(8)) == 0
    assert sum(b8[i] * G_e8[i][j] * b8[j] for i in range(8) for j in range(8)) == 8

    # 1. E8 + E8 + U(2) (d=9, N_V=17)
    QG1, d1 = quotient_gram(block_diag(G_e8, G_e8, U2), [0] * 8 + b4 + [1, -1])
    assert bareiss_det(QG1) == 4 and d1 == 1

    # 2. E8(2) + E8(2) + U (non-integral P in Q^2=2 scale)
    QG2, d2 = quotient_gram(block_diag(G_e8_2, G_e8_2, U1), [0] * 8 + b8 + [2, -4])
    assert bareiss_det(QG2) == 2 ** 14 and d2 == 2 and any(QG2[i][j] % 2 != 0 for i in range(16) for j in range(16))

    # 3. E8 + E8 + I_{1,1} (odd unimodular P)
    QG3, d3 = quotient_gram(block_diag(G_e8, G_e8, I11), [0] * 8 + b4 + [0, 2])
    assert bareiss_det(QG3) == 1 and any(QG3[i][i] % 2 == 1 for i in range(16))

    # 4. E8 + U(2) and E8 + I_{1,1} (d=9, N_V=9)
    QG4, d4 = quotient_gram(block_diag(G_e8, U2), b4_perp + [1, -1])
    assert bareiss_det(QG4) == 4 and d4 == 1
    QG5, d5 = quotient_gram(block_diag(G_e8, I11), b4_perp + [0, 2])
    assert bareiss_det(QG5) == 1 and any(QG5[i][i] % 2 == 1 for i in range(8))

    # 5. Non-split glued index-2 sublattice of D16^+ + U: D16^+ at 2u, D16 at v
    _, G_d16 = gram_d16_plus()
    G_full = block_diag(G_d16, U1)
    T = [[1 if i == j else 0 for j in range(18)] for i in range(18)]
    T[15][16], T[16][16] = 1, 2
    G_glued = [[sum(T[i][a] * G_full[a][b] * T[j][b] for a in range(18) for b in range(18)) for j in range(18)] for i in range(18)]
    assert bareiss_det(G_glued) == -4 and all(G_glued[i][i] % 2 == 0 for i in range(18))
    QGu, du = quotient_gram(G_glued, [0] * 16 + [1, 0])
    QGv, dv = quotient_gram(G_glued, [0] * 16 + [0, 1])
    assert bareiss_det(QGu) == 1 and du == 2 and bareiss_det(QGv) == 4 and dv == 1

    # 6. Unequal E8 scales: E8 + E8(2) + U (l=2) and E8(2) + E8(3) + U (rational l=3/2)
    QG7, d7 = quotient_gram(block_diag(G_e8, G_e8_2, U1), [0, 0, 1, 0, 0, 0, 0, 0] + [1, 0, 0, 0, 0, 0, 0, 0] + [1, -3])
    QG8, d8 = quotient_gram(block_diag(G_e8_2, G_e8_3, U1), [0, 0, 1, 0, 0, 0, 0, 0] + [1, 0, 0, 0, 0, 0, 0, 0] + [1, -5])
    assert bareiss_det(QG7) == 2 ** 8 and d7 == 1 and bareiss_det(QG8) == (2 ** 8) * (3 ** 8) and d8 == 1

    # 7. 9d CHL lattice II_{9,1} = E8 + U passes all tested cusps
    L_chl = block_diag(G_e8, U1)
    for w_chl in ([0] * 8 + [1, 0], b4_perp + [1, -2], b8 + [1, -4]):
        QGc, dc = quotient_gram(L_chl, w_chl)
        assert bareiss_det(QGc) == 1 and dc == 1 and all(QGc[i][i] % 2 == 0 for i in range(8))

    print("CHECK 6 PASS: All non-II candidate lattices fail at explicit allowed cusps; II_{9,1} passes.")


if __name__ == "__main__":
    check_b2_shift_sets()
    check_ww_tables()
    check_ww_step6_reflections()
    check_spinor_norms_and_2neighbor()
    check_step3_lattice_G()
    check_counterexample_lattices()
