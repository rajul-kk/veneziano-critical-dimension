"""Independent algebraic checks for FLAT.md (Theorem II), focusing on d=4 (n=2, k=6). Usage: python -B -X utf8 check_flat.py"""
import numpy as np
from math import sqrt
from itertools import combinations


def check_step2_step3_n2():
    print("=== 1. FLAT.md Steps 2 & 3 (n=2, d=4) ===")
    # Check span of v (x) w for v^2 = w^2 = v.w = 0 in C^n for n=2,3,4
    rng = np.random.default_rng(7)
    for n in (2, 3, 4):
        rows = []
        if n >= 4:
            for _ in range(100):
                q, _ = np.linalg.qr(rng.normal(size=(n, n)))
                for s1 in (1j, -1j):
                    for s2 in (1j, -1j):
                        u, w = q[0] + s1 * q[1], q[2] + s2 * q[3]
                        rows.append(np.kron(u, w))
        else:
            for _ in range(100):
                q, _ = np.linalg.qr(rng.normal(size=(n, n)))
                for s1 in (1j, -1j):
                    u = q[0] + s1 * q[1]
                    rows.append(np.kron(u, u))
        s = np.linalg.svd(np.array(rows), compute_uv=False)
        rk = int((s > 1e-9 * s[0]).sum())
        sym_traceless = n * (n + 1) // 2 - 1
        anti = n * (n - 1) // 2
        print(f"  n={n}: rank(v x w | null & orth) = {rk} / {n*n} (sym_traceless={sym_traceless}, anti={anti})")

    # Check Step 3 for n=2: anticommutators of 2x2 symmetric traceless matrices give ONLY trace
    s1 = np.array([[0., 1.], [1., 0.]])
    s3 = np.array([[1., 0.], [0., -1.]])
    A = np.array([[0., 1.], [-1., 0.]])
    I2 = np.eye(2)
    print("  n=2: {s1,s1}/2 = I, {s1,s3}/2 = 0, [s1,s3] = -2A; [A,s1] = 2s3, [A,s3] = -2s1")
    assert np.allclose(0.5 * (s1 @ s1 + s1 @ s1), I2)
    assert np.allclose(0.5 * (s1 @ s3 + s3 @ s1), 0)
    assert np.allclose(s1 @ s3 - s3 @ s1, -2 * A)
    assert np.allclose(A @ s1 - s1 @ A, 2 * s3)
    assert np.allclose(A @ s3 - s3 @ A, -2 * s1)

    # Verify the n=2 M=0 bracket of R_m(A) and R_{-m}(s1) has zero non-contact term (so gamma_0 = 0)
    # Using the M=0 formula from TWOLEGS.md / twolegs.py:
    J_mat = lambda a, b: np.outer(b, a) - np.outer(a, b)
    def rhs_M0(m, T, U):
        n_m = -m
        out_J = np.zeros((2, 2))
        out_L = 0.0
        I = np.eye(2)
        for i in range(2):
            for j in range(2):
                e, u = I[i], T[i]
                f, w = I[j], U[j]
                out_J += (m * n_m * ((e @ w) * J_mat(f, u) - (f @ u) * J_mat(e, w)
                                     + (e @ f) * J_mat(u, w) + (u @ w) * J_mat(e, f))
                          + m * m * (f @ w) * J_mat(e, u) - n_m * n_m * (e @ u) * J_mat(f, w))
                out_L += -(m - n_m) * (e @ u) * (f @ w)
        return out_J, out_L
    out_J, out_L = rhs_M0(3, A, s1)
    print(f"  n=2 M=0 non-contact [R_3(A), R_-3(s1)]: |J0|={np.max(np.abs(out_J)):.1e}, |L0|={abs(out_L):.1e}")

    # Verify the merged-gluon formula for [R_m(A), R_n(s1)] = mn(gamma_M - n beta_M)
    def merged_2d(m, n, T, U):
        M, out = m + n, np.zeros((2, 2))
        def label(e, v, f, w):
            V = (m * v + n * w) / M
            x = n * (e @ (w - v)) * f + m * (f @ (w - v)) * e + (e @ f) * (m * v - n * w) / 2.0
            return np.outer(x - (e @ f) * (m - n) / 2.0 * V, V)
        I, z = np.eye(2), np.zeros(2)
        for i in range(2):
            for j in range(2):
                out += label(I[i], T[i], I[j], U[j]) - label(I[i], T[i], I[j], z) - label(I[i], z, I[j], U[j])
        return out

    err = 0.0
    err_tr = 0.0
    for m, n in ((2, 3), (-1, 4), (5, -2)):
        M = m + n
        res = merged_2d(m, n, A, s1)
        sym_tl = 0.5 * (res + res.T) - 0.5 * np.trace(res) * I2
        expected = -m * n * (m + 3 * n) / (2.0 * M * M) * (A @ s1 - s1 @ A)
        err = max(err, np.max(np.abs(sym_tl - expected)))
        # [R_m(I2), R_n(s1)] merged-gluon part: sym-traceless coeff of s_M is -n(m^2 + mn + 2n^2) = -2 n^3 + ...
        res_tr = merged_2d(m, n, I2, s1)
        sym_tr = 0.5 * (res_tr + res_tr.T) - 0.5 * np.trace(res_tr) * I2
        exp_tr = -(n * (m * m + m * n + 2 * n * n) / (M * M)) * s1
        err_tr = max(err_tr, np.max(np.abs(sym_tr - exp_tr)))
    print(f"  n=2 merged-gluon [R_m(A), R_n(s1)] err = {err:.1e}, [R_m(I2), R_n(s1)] err = {err_tr:.1e} (n^3 coeff: D - 2s)")


def build_fermion_fock(sector, max_E):
    """Build exact basis of 8 free fermions (1,2 = transverse, 3..8 = scalars) in NS (o/v) or R (s/c).
    Energies are in units of 1/2 (so integer step = +2 in half-units).
    """
    if sector in ('o', 'v'):
        # NS modes r = 1/2, 3/2, ... -> half-int index 1, 3, 5, ...
        # Parity: o = even fermion number, v = odd fermion number
        # Keep states with E_half <= max_E
        modes = [(r, i) for r in range(1, max_E + 1, 2) for i in range(8)]
        states = []
        def gen(idx, rem, cur):
            states.append(cur)
            for k in range(idx, len(modes)):
                r, _ = modes[k]
                if r <= rem:
                    gen(k + 1, rem - r, cur + (modes[k],))
        gen(0, max_E, ())
        parity = 0 if sector == 'o' else 1
        basis = [s for s in states if len(s) % 2 == parity]
        # Group by level
        levels = [sum(r for r, _ in s) for s in basis]
        return basis, levels, False
    else:
        # Ramond sector: 8 zero modes psi_0^0..7 -> 16-dim Clifford module (8 in s, 8 in c)
        # Build explicit 16x16 gamma matrices for psi_0^I with {psi_0^I, psi_0^J} = delta^{IJ}
        # Represent as 4 qubits (dim 16): s = chirality +1 (8 states), c = chirality -1 (8 states)
        # Plus oscillator modes r = 1, 2, ... (in half-units: 2, 4, ...)
        modes = [(r, i) for r in range(2, max_E + 1, 2) for i in range(8)]
        osc_states = []
        def gen(idx, rem, cur):
            osc_states.append(cur)
            for k in range(idx, len(modes)):
                r, _ = modes[k]
                if r <= rem:
                    gen(k + 1, rem - r, cur + (modes[k],))
        gen(0, max_E, ())
        # Each state is (spin_idx in 0..15, osc_tuple); chirality = (-1)^(popcount(spin_idx) + len(osc))
        basis = []
        for s_idx in range(16):
            sp_par = bin(s_idx).count('1') % 2
            for osc in osc_states:
                tot_par = (sp_par + len(osc)) % 2
                if sector == 's' and tot_par == 0:
                    basis.append((s_idx, osc))
                elif sector == 'c' and tot_par == 1:
                    basis.append((s_idx, osc))
                elif sector == 'sc':
                    basis.append((s_idx, osc))
        levels = [sum(r for r, _ in osc) for _, osc in basis]
        return basis, levels, True


def ramond_gammas():
    """Eight 16x16 Hermitian matrices Gamma^I with {Gamma^I, Gamma^J} = 2 delta^{IJ},
    so psi_0^I = Gamma^I / sqrt(2) has {psi_0^I, psi_0^J} = delta^{IJ}."""
    s0 = np.eye(2)
    s1 = np.array([[0., 1.], [1., 0.]])
    s2 = np.array([[0., -1j], [1j, 0.]])
    s3 = np.array([[1., 0.], [0., -1.]])
    gam = []
    for k in range(4):
        for s in (s1, s2):
            M = np.array([[1.0]])
            for j in range(4):
                M = np.kron(M, s3 if j < k else (s if j == k else s0))
            gam.append(M)
    # Chirality operator Gamma_9 = prod_{k=0..3} (-i s1 s2) = s3 (x) s3 (x) s3 (x) s3 = diag((-1)^popcount)
    return [g / sqrt(2.0) for g in gam]


def op_on_ns(basis, idx_map, m_half, kind, i_idx=None, j_idx=None):
    """Build matrix of J_m^{ij} (kind='J') or L_m (kind='L') on an NS basis.
    m_half = 2*m is the shift in half-units (lowering by m_half, i.e., mode m lowers energy by m).
    Wait: convention [L_0, O_m] = -m O_m, so O_m lowers L_0 by m (shifts E_half by -2m).
    """
    dim = len(basis)
    M = np.zeros((dim, dim), dtype=complex)
    max_r = max((r for s in basis for r, _ in s), default=1) + abs(m_half) + 2

    def apply_psi(state, r_half, I):
        """Apply psi_{r_half/2}^I to a sorted tuple of creation modes (positive half-int).
        r_half < 0 creates mode (-r_half, I); r_half > 0 destroys mode (r_half, I).
        """
        if r_half < 0:
            op = (-r_half, I)
            if op in state:
                return None, 0.0
            k = sum(x < op for x in state)
            return tuple(sorted(state + (op,))), (-1.0) ** k
        else:
            op = (r_half, I)
            if op not in state:
                return None, 0.0
            k = state.index(op)
            return state[:k] + state[k + 1:], (-1.0) ** k

    for col, st in enumerate(basis):
        if kind == 'J':
            # J_m^{ij} = sum_{r in Z+1/2} :psi_{-r}^i psi_{r+m}^j: (i != j, no normal ordering issue!)
            # Let a = -r_half (odd), b = r_half + m_half (odd) -> a + b = m_half
            for a in range(-max_r, max_r + 1, 2):
                b = m_half - a
                # Apply psi_b^j then psi_a^i
                st1, s1 = apply_psi(st, b, j_idx)
                if st1 is None:
                    continue
                st2, s2 = apply_psi(st1, a, i_idx)
                if st2 is not None and st2 in idx_map:
                    M[idx_map[st2], col] += s1 * s2
        elif kind == 'L':
            # L_m = (1/2) sum_{I=0..7} sum_r (r + m/2) :psi_{-r}^I psi_{r+m}^I:
            # In half-units: a = -2r, b = 2r + 2m = m_half - a; weight = (b - a)/4? Wait:
            # r + m/2 = (2r + m)/2 = (b - m)/2 = (b - a)/4!
            # Normal order: if a > 0 and b < 0, swap with minus sign (only matters if a = -b, i.e., m = 0)
            for I in range(8):
                for a in range(-max_r, max_r + 1, 2):
                    b = m_half - a
                    wt = 0.5 * (b - a) / 4.0
                    if m_half == 0:
                        # Normal ordering: for a > 0 (b = -a < 0), :psi_a psi_{-a}: = -psi_{-a} psi_a
                        if a > 0:
                            st1, s1 = apply_psi(st, a, I)
                            if st1 is None:
                                continue
                            st2, s2 = apply_psi(st1, -a, I)
                            if st2 is not None and st2 in idx_map:
                                M[idx_map[st2], col] -= wt * s1 * s2
                        else:
                            st1, s1 = apply_psi(st, b, I)
                            if st1 is None:
                                continue
                            st2, s2 = apply_psi(st1, a, I)
                            if st2 is not None and st2 in idx_map:
                                M[idx_map[st2], col] += wt * s1 * s2
                    else:
                        st1, s1 = apply_psi(st, b, I)
                        if st1 is None:
                            continue
                        st2, s2 = apply_psi(st1, a, I)
                        if st2 is not None and st2 in idx_map:
                            M[idx_map[st2], col] += wt * s1 * s2
    return M


def op_on_ramond(basis, idx_map, gam, m_half, kind, i_idx=None, j_idx=None):
    """Build matrix of J_m^{ij} or L_m on Ramond basis (s, c, or sc).
    Modes are integers r = 0, +-1, +-2, ... (in half-units: even integers).
    """
    dim = len(basis)
    M = np.zeros((dim, dim), dtype=complex)
    max_r = max((r for _, osc in basis for r, _ in osc), default=0) + abs(m_half) + 2

    def apply_psi(spin_vec, osc, r_half, I):
        """Return list of (coeff, new_spin_idx, new_osc)."""
        if r_half == 0:
            # psi_0^I acts on spin_idx, with a sign (-1)^len(osc) from passing creation modes?
            # Put zero modes to the RIGHT of creation modes: osc |spin>, so psi_0 passes osc with (-1)^len(osc)
            sign = (-1.0) ** len(osc)
            col_vec = gam[I][:, spin_vec]
            out = []
            for s_new in np.nonzero(np.abs(col_vec) > 1e-14)[0]:
                out.append((sign * col_vec[s_new], int(s_new), osc))
            return out
        elif r_half < 0:
            op = (-r_half, I)
            if op in osc:
                return []
            k = sum(x < op for x in osc)
            return [((-1.0) ** k, spin_vec, tuple(sorted(osc + (op,))))]
        else:
            op = (r_half, I)
            if op not in osc:
                return []
            k = osc.index(op)
            return [((-1.0) ** k, spin_vec, osc[:k] + osc[k + 1:])]

    for col, (s_idx, osc) in enumerate(basis):
        if kind == 'J':
            for a in range(-max_r, max_r + 1, 2):
                b = m_half - a
                for c1, s1, o1 in apply_psi(s_idx, osc, b, j_idx):
                    for c2, s2, o2 in apply_psi(s1, o1, a, i_idx):
                        key = (s2, o2)
                        if key in idx_map:
                            M[idx_map[key], col] += c1 * c2
        elif kind == 'L':
            if m_half == 0:
                # L_0 = 1/2 + sum_{r>0} r psi_{-r} psi_r
                M[col, col] = 0.5 + sum(r / 2.0 for r, _ in osc)
            else:
                for I in range(8):
                    for a in range(-max_r, max_r + 1, 2):
                        b = m_half - a
                        wt = 0.5 * (b - a) / 4.0
                        if abs(wt) < 1e-14:
                            continue
                        for c1, s1, o1 in apply_psi(s_idx, osc, b, I):
                            for c2, s2, o2 in apply_psi(s1, o1, a, I):
                                key = (s2, o2)
                                if key in idx_map:
                                    M[idx_map[key], col] += wt * c1 * c2
    return M


def test_step8_bullet2():
    print("\n=== 2. FLAT.md Step 8 Bullet 2 (n=2, k=6): Exact Nullspace Test ===")
    gam = ramond_gammas()

    # Check on each module: o (levels 0, 1 -> E_half <= 2), v (levels 1/2, 3/2 -> E_half <= 3),
    # s (levels 1/2, 3/2 -> E_half <= 2), c, and combined s+c (E_half <= 2)
    configs = [
        ('o', 2),    # L0 = 0 (dim 1), L0 = 1 (dim 28) -> total 29
        ('v', 3),    # L0 = 1/2 (dim 8), L0 = 3/2 (dim 64) -> total 72
        ('s', 2),    # L0 = 1/2 (dim 8), L0 = 3/2 (dim 64) -> total 72
        ('sc', 2),   # L0 = 1/2 (dim 16), L0 = 3/2 (dim 128) -> total 144
    ]

    for sector, max_E in configs:
        basis, levels, is_R = build_fermion_fock(sector, max_E)
        idx_map = {st: i for i, st in enumerate(basis)}
        op = (lambda mh, kind, i=None, j=None: op_on_ramond(basis, idx_map, gam, mh, kind, i, j)
              if is_R else op_on_ns(basis, idx_map, mh, kind, i, j))

        # Sanity check of so(8)_1 commutators on lowest level (states where m=+-1 doesn't exit truncation)
        L0 = op(0, 'L')
        J12_0 = op(0, 'J', 0, 1)
        J12_1 = op(2, 'J', 0, 1)
        J12_m1 = op(-2, 'J', 0, 1)
        L1 = op(2, 'L')
        Lm1 = op(-2, 'L')
        X_0 = {a: (op(0, 'J', a, 0), op(0, 'J', a, 1)) for a in range(2, 8)}
        X_1 = {a: (op(2, 'J', a, 0), op(2, 'J', a, 1)) for a in range(2, 8)}
        X_m1 = {a: (op(-2, 'J', a, 0), op(-2, 'J', a, 1)) for a in range(2, 8)}

        # Find indices of level 0 (lowest) and level 1 (next)
        uniq_lv = sorted(set(levels))
        lv0 = [i for i, lv in enumerate(levels) if lv == uniq_lv[0]]
        lv1 = [i for i, lv in enumerate(levels) if lv == uniq_lv[1]]
        d0, d1 = len(lv0), len(lv1)

        # Verify [X_1^{a,1}, L_{-1}] = X_0^{a,1} on lv0 -> lv0!
        comm_check = (X_1[2][0] @ Lm1 - Lm1 @ X_1[2][0])[np.ix_(lv0, lv0)] - X_0[2][0][np.ix_(lv0, lv0)]
        # Verify [J_1^{12}, J_{-1}^{12}] = -1 on lv0 -> lv0 (if lv0 is vacuum-like; actually on lv0 J_1|lv0>=0!)
        j_check = (J12_1 @ J12_m1 - J12_m1 @ J12_1)[np.ix_(lv0, lv0)] + np.eye(d0)
        # Verify [L_1, L_{-1}] = 2 L_0 on lv0 -> lv0
        l_check = (L1 @ Lm1 - Lm1 @ L1)[np.ix_(lv0, lv0)] - 2 * L0[np.ix_(lv0, lv0)]
        print(f"  Sector '{sector}' (dims lv0={d0}, lv1={d1}): "
              f"err([X1,L-1]-X0)={np.max(np.abs(comm_check)):.1e}, "
              f"err([J1,J-1]+1)={np.max(np.abs(j_check)):.1e}, "
              f"err([L1,L-1]-2L0)={np.max(np.abs(l_check)):.1e}")

        # True sign from TWOLEGS.md Step 2 / twolegs.py: R_m(i x w) = -m J_m^{iw} + delta^{iw} L_m
        # So T_m = (1/2) R_m(p x pbar) = L_m + i m J_m^{01}, Tbar_m = L_m - i m J_m^{01}
        # Verify [T_1, X_{-1}^{a, pbar}] = 2 X_0^{a, pbar} (weight 2!) and [T_1, X_{-1}^{a, p}] = 0 (weight 0!)
        Tp_1 = (L1 + 1j * J12_1)[np.ix_(lv0, lv1)]
        Tm_1 = (L1 - 1j * J12_1)[np.ix_(lv0, lv1)]
        if sector in ('v', 's', 'sc'):
            Xp_m1 = (X_m1[2][0] + 1j * X_m1[2][1])[np.ix_(lv1, lv0)]
            Xm_m1 = (X_m1[2][0] - 1j * X_m1[2][1])[np.ix_(lv1, lv0)]
            Xp_0 = (X_0[2][0] + 1j * X_0[2][1])[np.ix_(lv0, lv0)]
            Xm_0 = (X_0[2][0] - 1j * X_0[2][1])[np.ix_(lv0, lv0)]
            print(f"    Twisted Virasoro T_m = L_m + i m J_m^01: "
                  f"|[T_1, X_-1^(pbar)] - 2 X_0^(pbar)| = {np.max(np.abs(Tp_1 @ Xm_m1 - 2 * Xm_0)):.1e}, "
                  f"|[T_1, X_-1^(p)]| = {np.max(np.abs(Tp_1 @ Xp_m1)):.1e}, "
                  f"|[Tbar_1, X_-1^(p)] - 2 X_0^(p)| = {np.max(np.abs(Tm_1 @ Xp_m1 - 2 * Xp_0)):.1e}")


def test_step8_bullet2_exact_v_and_s():
    """Exact full-space solve of Bullet 1 vs Bullet 2 on so(4)_1 (n=2, k=2) for o, v, s, sc!"""
    print("\n=== 3. Exact Full-Space Solve of Bullet 1 vs Bullet 2 on so(4)_1 (n=2, k=2) ===")
    D_f = 4  # 2 transverse (0,1) + 2 scalars (2,3)
    s0 = np.eye(2)
    s1 = np.array([[0., 1.], [1., 0.]])
    s2 = np.array([[0., -1j], [1j, 0.]])
    s3 = np.array([[1., 0.], [0., -1.]])
    gam4 = [np.kron(s1, s0) / sqrt(2), np.kron(s2, s0) / sqrt(2),
            np.kron(s3, s1) / sqrt(2), np.kron(s3, s2) / sqrt(2)]

    for sector, max_E in (('o', 2), ('v', 3), ('s', 2), ('sc', 2)):
        is_R = sector in ('s', 'sc')
        if not is_R:
            modes = [(r, i) for r in range(1, max_E + 1, 2) for i in range(D_f)]
            states = []
            def gen(idx, rem, cur):
                states.append(cur)
                for k in range(idx, len(modes)):
                    r, _ = modes[k]
                    if r <= rem:
                        gen(k + 1, rem - r, cur + (modes[k],))
            gen(0, max_E, ())
            par = 0 if sector == 'o' else 1
            basis = [s for s in states if len(s) % 2 == par]
            levels = [sum(r for r, _ in s) for s in basis]
        else:
            modes = [(r, i) for r in range(2, max_E + 1, 2) for i in range(D_f)]
            osc_states = []
            def gen(idx, rem, cur):
                osc_states.append(cur)
                for k in range(idx, len(modes)):
                    r, _ = modes[k]
                    if r <= rem:
                        gen(k + 1, rem - r, cur + (modes[k],))
            gen(0, max_E, ())
            basis = []
            for s_idx in range(4):
                sp_par = bin(s_idx).count('1') % 2
                for osc in osc_states:
                    tot_par = (sp_par + len(osc)) % 2
                    if sector == 'sc' or tot_par == 0:
                        basis.append((s_idx, osc))
            levels = [sum(r for r, _ in osc) for _, osc in basis]

        idx_map = {s: i for i, s in enumerate(basis)}
        uniq_lv = sorted(set(levels))
        lv0 = [i for i, lv in enumerate(levels) if lv == uniq_lv[0]]
        lv1 = [i for i, lv in enumerate(levels) if lv == uniq_lv[1]]
        d0, d1 = len(lv0), len(lv1)

        def op_D(m_half, kind, i_idx=None, j_idx=None):
            dim = len(basis)
            M = np.zeros((dim, dim), dtype=complex)
            max_r = max_E + abs(m_half) + 2
            if not is_R:
                def apply_psi(state, r_half, I):
                    if r_half < 0:
                        op_m = (-r_half, I)
                        if op_m in state:
                            return []
                        k = sum(x < op_m for x in state)
                        return [((-1.0) ** k, tuple(sorted(state + (op_m,))))]
                    else:
                        op_m = (r_half, I)
                        if op_m not in state:
                            return []
                        k = state.index(op_m)
                        return [((-1.0) ** k, state[:k] + state[k + 1:])]
                step = 2
                start_a = -max_r if (max_r % 2 == 1) else -(max_r - 1)
                for col, st in enumerate(basis):
                    if kind == 'J':
                        for a in range(start_a, max_r + 1, 2):
                            b = m_half - a
                            for c1, st1 in apply_psi(st, b, j_idx):
                                for c2, st2 in apply_psi(st1, a, i_idx):
                                    if st2 in idx_map:
                                        M[idx_map[st2], col] += c1 * c2
                    else:
                        if m_half == 0:
                            M[col, col] = sum(r / 2.0 for r, _ in st)
                        else:
                            for I in range(D_f):
                                for a in range(start_a, max_r + 1, 2):
                                    b = m_half - a
                                    wt = 0.5 * (b - a) / 4.0
                                    for c1, st1 in apply_psi(st, b, I):
                                        for c2, st2 in apply_psi(st1, a, I):
                                            if st2 in idx_map:
                                                M[idx_map[st2], col] += wt * c1 * c2
            else:
                def apply_psi_R(spin_vec, osc, r_half, I):
                    if r_half == 0:
                        sign = (-1.0) ** len(osc)
                        col_vec = gam4[I][:, spin_vec]
                        return [(sign * col_vec[sn], int(sn), osc) for sn in np.nonzero(np.abs(col_vec) > 1e-14)[0]]
                    elif r_half < 0:
                        op_m = (-r_half, I)
                        if op_m in osc:
                            return []
                        k = sum(x < op_m for x in osc)
                        return [((-1.0) ** k, spin_vec, tuple(sorted(osc + (op_m,))))]
                    else:
                        op_m = (r_half, I)
                        if op_m not in osc:
                            return []
                        k = osc.index(op_m)
                        return [((-1.0) ** k, spin_vec, osc[:k] + osc[k + 1:])]
                start_a = -max_r if (max_r % 2 == 0) else -(max_r - 1)
                for col, (s_idx, osc) in enumerate(basis):
                    if kind == 'J':
                        for a in range(start_a, max_r + 1, 2):
                            b = m_half - a
                            for c1, s1, o1 in apply_psi_R(s_idx, osc, b, j_idx):
                                for c2, s2, o2 in apply_psi_R(s1, o1, a, i_idx):
                                    if (s2, o2) in idx_map:
                                        M[idx_map[(s2, o2)], col] += c1 * c2
                    else:
                        if m_half == 0:
                            M[col, col] = 0.25 + sum(r / 2.0 for r, _ in osc)
                        else:
                            for I in range(D_f):
                                for a in range(start_a, max_r + 1, 2):
                                    b = m_half - a
                                    wt = 0.5 * (b - a) / 4.0
                                    if abs(wt) < 1e-14:
                                        continue
                                    for c1, s1, o1 in apply_psi_R(s_idx, osc, b, I):
                                        for c2, s2, o2 in apply_psi_R(s1, o1, a, I):
                                            if (s2, o2) in idx_map:
                                                M[idx_map[(s2, o2)], col] += wt * c1 * c2
            return M

        L1, Lm1 = op_D(2, 'L'), op_D(-2, 'L')
        J1, Jm1 = op_D(2, 'J', 0, 1), op_D(-2, 'J', 0, 1)
        X0 = {a: (op_D(0, 'J', a, 0), op_D(0, 'J', a, 1)) for a in range(2, D_f)}
        X1 = {a: (op_D(2, 'J', a, 0), op_D(2, 'J', a, 1)) for a in range(2, D_f)}
        Xm1 = {a: (op_D(-2, 'J', a, 0), op_D(-2, 'J', a, 1)) for a in range(2, D_f)}

        n0, n1 = d0 * d0, d1 * d1
        nvar = 2 * (n0 + n1)
        eqs = []
        I0, I1 = np.eye(d0), np.eye(d1)

        def add_up(Oa, Ob, ca, cb):
            M = np.zeros((d1 * d0, nvar), dtype=complex)
            M[:, 0:n0] = -ca * np.kron(Oa, I0)
            M[:, n0:2*n0] = +cb * np.kron(Ob, I0)
            M[:, 2*n0:2*n0+n1] = +ca * np.kron(I1, Oa.T)
            M[:, 2*n0+n1:] = -cb * np.kron(I1, Ob.T)
            eqs.append(M)

        def add_dn(Oa, Ob, ca, cb):
            M = np.zeros((d0 * d1, nvar), dtype=complex)
            M[:, 0:n0] = +ca * np.kron(I0, Oa.T)
            M[:, n0:2*n0] = -cb * np.kron(I0, Ob.T)
            M[:, 2*n0:2*n0+n1] = -ca * np.kron(Oa, I1)
            M[:, 2*n0+n1:] = +cb * np.kron(Ob, I1)
            eqs.append(M)

        # True sign: R_m(i x w) = -m J_m^{iw} + delta^{iw} L_m
        # Bullet 1 symmetry [A1, R_m(i x 2)] = [A2, R_m(i x 1)] gives:
        #   i=2: [A1, L_m] = +m [A2, J_m^{01}],  i=1: [A2, L_m] = -m [A1, J_m^{01}]
        add_up(Lm1[np.ix_(lv1, lv0)], Jm1[np.ix_(lv1, lv0)], 1.0, -1.0)
        add_up(Jm1[np.ix_(lv1, lv0)], Lm1[np.ix_(lv1, lv0)], 1.0, 1.0)
        add_dn(L1[np.ix_(lv0, lv1)], J1[np.ix_(lv0, lv1)], 1.0, 1.0)
        add_dn(J1[np.ix_(lv0, lv1)], L1[np.ix_(lv0, lv1)], 1.0, -1.0)
        for a in range(2, D_f):
            add_up(Xm1[a][1][np.ix_(lv1, lv0)], Xm1[a][0][np.ix_(lv1, lv0)], 1.0, 1.0)
            add_dn(X1[a][1][np.ix_(lv0, lv1)], X1[a][0][np.ix_(lv0, lv1)], 1.0, 1.0)

        M_sys = np.vstack(eqs)
        _, sv, vt = np.linalg.svd(M_sys, full_matrices=False)
        null = vt[sv < 1e-10 * sv[0]]
        max_b2_0, max_b2_1 = 0.0, 0.0
        non_scalar_0 = 0
        for v_sol in null:
            A1_0 = v_sol[0:n0].reshape(d0, d0)
            A2_0 = v_sol[n0:2*n0].reshape(d0, d0)
            A1_1 = v_sol[2*n0:2*n0+n1].reshape(d1, d1)
            A2_1 = v_sol[2*n0+n1:].reshape(d1, d1)
            if (np.max(np.abs(A1_0 - np.trace(A1_0)/d0 * I0)) > 1e-8 or
                    np.max(np.abs(A2_0 - np.trace(A2_0)/d0 * I0)) > 1e-8):
                non_scalar_0 += 1
            for a in range(2, D_f):
                X01, X02 = X0[a][0][np.ix_(lv0, lv0)], X0[a][1][np.ix_(lv0, lv0)]
                max_b2_0 = max(max_b2_0, np.max(np.abs((A1_0 @ X02 - X02 @ A1_0) - (A2_0 @ X01 - X01 @ A2_0))))
                X11, X12 = X0[a][0][np.ix_(lv1, lv1)], X0[a][1][np.ix_(lv1, lv1)]
                max_b2_1 = max(max_b2_1, np.max(np.abs((A1_1 @ X12 - X12 @ A1_1) - (A2_1 @ X11 - X11 @ A2_1))))
        print(f"  so(4)_1 sector '{sector}' (d0={d0}, d1={d1}): null dim={len(null)}, non-scalar on lv0={non_scalar_0}, "
              f"max B2 viol lv0={max_b2_0:.2e}, lv1={max_b2_1:.2e}")

        # Now ALSO check with SO(2) vector condition [J0, A1]=-A2, [J0, A2]=+A1!
        J0_0 = op_D(0, 'J', 0, 1)[np.ix_(lv0, lv0)]
        J0_1 = op_D(0, 'J', 0, 1)[np.ix_(lv1, lv1)]
        M_v0a = np.zeros((n0, nvar), dtype=complex)
        M_v0a[:, 0:n0] = np.kron(J0_0, I0) - np.kron(I0, J0_0.T)
        M_v0a[:, n0:2*n0] = np.eye(n0)
        M_v0b = np.zeros((n0, nvar), dtype=complex)
        M_v0b[:, 0:n0] = -np.eye(n0)
        M_v0b[:, n0:2*n0] = np.kron(J0_0, I0) - np.kron(I0, J0_0.T)
        M_v1a = np.zeros((n1, nvar), dtype=complex)
        M_v1a[:, 2*n0:2*n0+n1] = np.kron(J0_1, I1) - np.kron(I1, J0_1.T)
        M_v1a[:, 2*n0+n1:] = np.eye(n1)
        M_v1b = np.zeros((n1, nvar), dtype=complex)
        M_v1b[:, 2*n0:2*n0+n1] = -np.eye(n1)
        M_v1b[:, 2*n0+n1:] = np.kron(J0_1, I1) - np.kron(I1, J0_1.T)
        M_sys2 = np.vstack(eqs + [M_v0a, M_v0b, M_v1a, M_v1b])
        _, sv2, vt2 = np.linalg.svd(M_sys2, full_matrices=False)
        null2 = vt2[sv2 < 1e-10 * sv2[0]]
        max_v2_0, max_v2_1 = 0.0, 0.0
        for v_sol in null2:
            A1_0 = v_sol[0:n0].reshape(d0, d0)
            A2_0 = v_sol[n0:2*n0].reshape(d0, d0)
            A1_1 = v_sol[2*n0:2*n0+n1].reshape(d1, d1)
            A2_1 = v_sol[2*n0+n1:].reshape(d1, d1)
            for a in range(2, D_f):
                X01, X02 = X0[a][0][np.ix_(lv0, lv0)], X0[a][1][np.ix_(lv0, lv0)]
                max_v2_0 = max(max_v2_0, np.max(np.abs((A1_0 @ X02 - X02 @ A1_0) - (A2_0 @ X01 - X01 @ A2_0))))
                X11, X12 = X0[a][0][np.ix_(lv1, lv1)], X0[a][1][np.ix_(lv1, lv1)]
                max_v2_1 = max(max_v2_1, np.max(np.abs((A1_1 @ X12 - X12 @ A1_1) - (A2_1 @ X11 - X11 @ A2_1))))
        print(f"    + SO(2) vector cond: null dim={len(null2)}, max B2 viol lv0={max_v2_0:.2e}, lv1={max_v2_1:.2e}")

    # Also test 3 levels (lv0, lv1, lv2) on so(4)_1 sector 's' (dims 2, 8, 20) to verify m=+-1 kills non-scalars on lv0
    modes = [(r, i) for r in (2, 4) for i in range(D_f)]
    osc_states = []
    def gen2(idx, rem, cur):
        osc_states.append(cur)
        for k in range(idx, len(modes)):
            r, _ = modes[k]
            if r <= rem:
                gen2(k + 1, rem - r, cur + (modes[k],))
    gen2(0, 4, ())
    basis2 = [(si, osc) for si in range(4) for osc in osc_states if (bin(si).count('1') + len(osc)) % 2 == 0]
    levels2 = [sum(r for r, _ in osc) for _, osc in basis2]
    idx2 = {s: i for i, s in enumerate(basis2)}
    lvs2 = [[i for i, l in enumerate(levels2) if l == E] for E in (0, 2, 4)]
    ds2 = [len(lv) for lv in lvs2]
    ns2 = [d * d for d in ds2]
    Is2 = [np.eye(d) for d in ds2]
    off2 = [0, ns2[0], 2 * ns2[0], 2 * ns2[0] + ns2[1], 2 * (ns2[0] + ns2[1]), 2 * (ns2[0] + ns2[1]) + ns2[2]]
    nvar2 = 2 * sum(ns2)

    def op_R2(m_half, kind, ii=None, jj=None):
        M = np.zeros((len(basis2), len(basis2)), dtype=complex)
        max_r = 6 + abs(m_half)
        def app(si, osc, rh, I):
            if rh == 0:
                sg = (-1.0) ** len(osc)
                cv = gam4[I][:, si]
                return [(sg * cv[sn], int(sn), osc) for sn in np.nonzero(np.abs(cv) > 1e-14)[0]]
            elif rh < 0:
                op_m = (-rh, I)
                if op_m in osc:
                    return []
                return [((-1.0) ** sum(x < op_m for x in osc), si, tuple(sorted(osc + (op_m,))))]
            else:
                op_m = (rh, I)
                if op_m not in osc:
                    return []
                k = osc.index(op_m)
                return [((-1.0) ** k, si, osc[:k] + osc[k + 1:])]
        for col, (si, osc) in enumerate(basis2):
            if kind == 'J':
                for a in range(-max_r, max_r + 1, 2):
                    b = m_half - a
                    for c1, s1i, o1 in app(si, osc, b, jj):
                        for c2, s2i, o2 in app(s1i, o1, a, ii):
                            if (s2i, o2) in idx2:
                                M[idx2[(s2i, o2)], col] += c1 * c2
            else:
                for I in range(D_f):
                    for a in range(-max_r, max_r + 1, 2):
                        b = m_half - a
                        wt = 0.5 * (b - a) / 4.0
                        if abs(wt) < 1e-14:
                            continue
                        for c1, s1i, o1 in app(si, osc, b, I):
                            for c2, s2i, o2 in app(s1i, o1, a, I):
                                if (s2i, o2) in idx2:
                                    M[idx2[(s2i, o2)], col] += wt * c1 * c2
        return M

    eqs2 = []
    for m in (-2, -1, 1, 2):
        Lm = op_R2(2 * m, 'L')
        Jm = op_R2(2 * m, 'J', 0, 1)
        Xm = {a: (op_R2(2 * m, 'J', a, 0), op_R2(2 * m, 'J', a, 1)) for a in (2, 3)}
        for i_fr in range(3):
            i_to = i_fr - m
            if 0 <= i_to < 3:
                dt, df = ds2[i_to], ds2[i_fr]
                o1t, o2t = off2[2 * i_to], off2[2 * i_to + 1]
                o1f, o2f = off2[2 * i_fr], off2[2 * i_fr + 1]
                for Oa, Ob, ca, cb in (
                    (Lm[np.ix_(lvs2[i_to], lvs2[i_fr])], Jm[np.ix_(lvs2[i_to], lvs2[i_fr])], 1.0, m),
                    (Jm[np.ix_(lvs2[i_to], lvs2[i_fr])], Lm[np.ix_(lvs2[i_to], lvs2[i_fr])], -m, 1.0),
                    (Xm[2][1][np.ix_(lvs2[i_to], lvs2[i_fr])], Xm[2][0][np.ix_(lvs2[i_to], lvs2[i_fr])], 1.0, 1.0),
                    (Xm[3][1][np.ix_(lvs2[i_to], lvs2[i_fr])], Xm[3][0][np.ix_(lvs2[i_to], lvs2[i_fr])], 1.0, 1.0),
                ):
                    M = np.zeros((dt * df, nvar2), dtype=complex)
                    M[:, o1f:o1f + df * df] = -ca * np.kron(Oa, Is2[i_fr])
                    M[:, o2f:o2f + df * df] = +cb * np.kron(Ob, Is2[i_fr])
                    M[:, o1t:o1t + dt * dt] = +ca * np.kron(Is2[i_to], Oa.T)
                    M[:, o2t:o2t + dt * dt] = -cb * np.kron(Is2[i_to], Ob.T)
                    eqs2.append(M)
    _, sv3, vt3 = np.linalg.svd(np.vstack(eqs2), full_matrices=False)
    null3 = vt3[sv3 < 1e-10 * sv3[0]]
    _, sp3, _ = np.linalg.svd(null3[:, :2 * ns2[0]], full_matrices=False)
    X0_2 = {a: (op_R2(0, 'J', a, 0), op_R2(0, 'J', a, 1)) for a in (2, 3)}
    b2_lv0 = max(
        np.max(np.abs((v[:ns2[0]].reshape(ds2[0], ds2[0]) @ X0_2[a][1][np.ix_(lvs2[0], lvs2[0])]
                       - X0_2[a][1][np.ix_(lvs2[0], lvs2[0])] @ v[:ns2[0]].reshape(ds2[0], ds2[0]))
                      - (v[ns2[0]:2 * ns2[0]].reshape(ds2[0], ds2[0]) @ X0_2[a][0][np.ix_(lvs2[0], lvs2[0])]
                         - X0_2[a][0][np.ix_(lvs2[0], lvs2[0])] @ v[ns2[0]:2 * ns2[0]].reshape(ds2[0], ds2[0]))))
        for v in null3 for a in (2, 3))
    print(f"  so(4)_1 sector 's' across 3 levels (dims {ds2}, m=+-1,+-2): distinct lv0={int((sp3 > 1e-10).sum())}, "
          f"max B2 viol lv0={b2_lv0:.2e}")


if __name__ == '__main__':
    check_step2_step3_n2()
    test_step8_bullet2()
    test_step8_bullet2_exact_v_and_s()
