"""Thorough checks:
1. Spin bound -> G4 at higher levels (a=3,b=2; a=3,b=3) and single poles in (p, c).
2. Pure scalar 2610.01101 WITHOUT cyclic symmetry: Q+ ONLY vs Q+ and Q- (does omitting Q- break uniqueness?).
3. Inspect the 3 solutions when even degree is raised by 1 (levels <= 2 and <= 3).
4. Check full 5-pt superstring vanishing on {s24=K1, s25=K2} and {[24]=0, s25=K2}."""
from fractions import Fraction
import cmath
import math
import numpy as np
from scipy.special import loggamma

# Reuse helpers locally (self-contained)
def ang(lam, i, j): return lam[i, 0]*lam[j, 1] - lam[i, 1]*lam[j, 0]
def sq(tlam, i, j): return tlam[i, 0]*tlam[j, 1] - tlam[i, 1]*tlam[j, 0]

def get_momenta(lam, tlam):
    ps = []
    for i in range(5):
        M = np.outer(lam[i], tlam[i])
        ps.append(np.array([0.5*(M[0,0]+M[1,1]), 0.5*(M[0,1]+M[1,0]),
                            0.5j*(M[0,1]-M[1,0]), 0.5*(M[0,0]-M[1,1])]))
    return ps

def dot_mp(p, q): return -p[0]*q[0] + p[1]*q[1] + p[2]*q[2] + p[3]*q[3]

def get_s(lam, tlam):
    s = np.zeros((5, 5), dtype=complex)
    for i in range(5):
        for j in range(5):
            s[i, j] = ang(lam, i, j) * sq(tlam, j, i)
    return s

def get_TE(lam, tlam, perm=(0,1,2,3,4)):
    s = get_s(lam, tlam)
    a, b, c, d, e = perm
    Zp = ang(lam, a, b) * sq(tlam, b, d) * ang(lam, d, c) * sq(tlam, c, a)
    T = 0.5 * (s[a, b]*s[c, d] - s[a, d]*s[b, c] + s[a, c]*s[b, d])
    return T, Zp - T

def PT_sym(lam, perm):
    d = 1.0 + 0j
    for k in range(5): d *= ang(lam, perm[k], perm[(k+1)%5])
    return 1.0 / d

def sample_on_shell_ab(a, b, rng):
    lam = np.zeros((5, 2), dtype=complex)
    tlam = np.zeros((5, 2), dtype=complex)
    lam[0] = rng.normal(size=2) + 1j*rng.normal(size=2)
    lam[1] = rng.normal(size=2) + 1j*rng.normal(size=2)
    tlam[0] = rng.normal(size=2) + 1j*rng.normal(size=2)
    tlam[1] = rng.normal(size=2) + 1j*rng.normal(size=2)
    s12 = ang(lam, 0, 1) * sq(tlam, 1, 0)
    tlam[1] *= (-a) / s12
    Pmat = np.outer(lam[0], tlam[0]) + np.outer(lam[1], tlam[1])
    lam[2] = rng.normal(size=2) + 1j*rng.normal(size=2)
    uvec = np.array([ang(lam, 0, 2)*tlam[0, 1] + ang(lam, 1, 2)*tlam[1, 1],
                     -(ang(lam, 0, 2)*tlam[0, 0] + ang(lam, 1, 2)*tlam[1, 0])])
    rvec = rng.normal(size=2) + 1j*rng.normal(size=2)
    alpha = ((a - b) - np.dot(uvec, rvec)) / np.dot(uvec, np.conj(uvec))
    tlam[2] = rvec + alpha * np.conj(uvec)
    Qmat = -(Pmat + np.outer(lam[2], tlam[2]))
    L = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2))
    lam[3], lam[4] = L[:, 0], L[:, 1]
    Tmat = np.linalg.solve(L, Qmat)
    tlam[3], tlam[4] = Tmat[0], Tmat[1]
    return lam, tlam, get_s(lam, tlam)

def test_single_pole_degree_in_pc():
    print("=== 1. Single-pole degree in crossing chords (p, c) at fixed (p3, p4, p5) ===")
    # Fix p3, p4, p5 (hence P = -(p3+p4+p5), s12 = P^2 = -a, s34 = q, s45 = -b are ALL FIXED!),
    # and vary ONLY (p1, p2) with p1 + p2 = P!
    # Then (p = X24, c = X24 + X35 - X25) vary freely over a 2D complex variety while q and b stay CONSTANT!
    rng = np.random.default_rng(99)
    lam0, tlam0, s0 = sample_on_shell_ab(2.0, 2.0, rng)
    Pmat = np.outer(lam0[0], tlam0[0]) + np.outer(lam0[1], tlam0[1])

    def sample_fixed_345():
        lam = lam0.copy()
        tlam = tlam0.copy()
        L = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2))
        lam[0], lam[1] = L[:, 0], L[:, 1]
        Tmat = np.linalg.solve(L, Pmat)
        tlam[0], tlam[1] = Tmat[0], Tmat[1]
        return lam, tlam, get_s(lam, tlam)

    # Fit as polynomial in (p, c) up to degree 4!
    mons = [(i, k) for d in range(5) for i in range(d+1) for k in [d-i]]
    nm = len(mons)
    def check_pc(expr_fn, name, a_lvl):
        nsamp = 2*nm + 15
        A = np.zeros((nsamp, 2*nm), dtype=complex)
        y = np.zeros(nsamp, dtype=complex)
        for idx in range(nsamp):
            lam, tlam, s = sample_fixed_345()
            ps = get_momenta(lam, tlam)
            val = expr_fn(lam, tlam, ps)
            ratio = val / (ang(lam, 0, 1)**4 * PT_sym(lam, (0,1,2,3,4)))
            _, E = get_TE(lam, tlam)
            p = s[1, 2]
            c = s[1, 2] + s[2, 3] - s[4, 0]
            for m_i, (i, k) in enumerate(mons):
                mv = (p**i) * (c**k)
                A[idx, m_i] = mv
                A[idx, nm + m_i] = E * mv
            y[idx] = ratio
        coef, _, _, _ = np.linalg.lstsq(A, y, rcond=None)
        err = np.max(np.abs(A @ coef - y))
        ce, co = coef[:nm], coef[nm:]
        de = max((i+k for (i,k), v in zip(mons, ce) if abs(v) > 1e-7), default=-1)
        do = max((i+k for (i,k), v in zip(mons, co) if abs(v) > 1e-7), default=-1)
        print(f"  {name:45s}: err={err:.1e} | deg_e(p,c)={de} [<=a={a_lvl}], deg_o(p,c)={do} [<=a-1={a_lvl-1}]")

    # Single pole a=2 (s0=1): ALL possible contractions of kL = p1-p2 with vectors built from (p3, p4, p5):
    # (1) kL . p3, (2) kL . p4, (3) eps(kL, P, p3, p4), multiplied by <12>^2 * [34][45][53] (purely in 3,4,5!)
    pref = lambda l, tl: (ang(l,0,1)**2) * sq(tl,2,3)*sq(tl,3,4)*sq(tl,4,2)
    check_pc(lambda l, tl, ps: pref(l, tl), "s0=0 (scalar): [34][45][53]", 1)
    check_pc(lambda l, tl, ps: pref(l, tl) * dot_mp(ps[0]-ps[1], ps[2]), "s0=1 (vec): (kL.p3)[34][45][53]", 2)
    check_pc(lambda l, tl, ps: pref(l, tl) * dot_mp(ps[0]-ps[1], ps[3]), "s0=1 (vec): (kL.p4)[34][45][53]", 2)
    check_pc(lambda l, tl, ps: pref(l, tl) * np.linalg.det(np.vstack([ps[0]-ps[1], ps[0]+ps[1], ps[2], ps[3]])),
             "s0=1 (vec): eps(kL,P,3,4)[34][45][53]", 2)
    # Wait: what about a MASSIVE SPIN-2 (s0=2) at a=3: (kL.p3)*(kL.p4) and (kL.p3)*eps(kL,P,3,4)!
    check_pc(lambda l, tl, ps: pref(l, tl) * dot_mp(ps[0]-ps[1], ps[2]) * dot_mp(ps[0]-ps[1], ps[3]),
             "s0=2 (spin-2): (kL.p3)(kL.p4)[34][45][53]", 3)
    check_pc(lambda l, tl, ps: pref(l, tl) * dot_mp(ps[0]-ps[1], ps[2]) * np.linalg.det(np.vstack([ps[0]-ps[1], ps[0]+ps[1], ps[2], ps[3]])),
             "s0=2 (spin-2): (kL.p3)eps(kL,P,3,4)[34][45][53]", 3)

# ============================================================
# 2. Pure scalar 2610.01101 WITHOUT cyclic symmetry (5 independent functions F_0..F_4): Q+ ONLY vs Q+ & Q-!
# ============================================================
def poly_add(A, B, scale=Fraction(1)):
    out = dict(A)
    for k, v in B.items():
        nv = out.get(k, Fraction(0)) + scale * v
        if nv == 0: out.pop(k, None)
        else: out[k] = nv
    return out

def poly_mul(A, B):
    out = {}
    for (i1, j1, k1), v1 in A.items():
        for (i2, j2, k2), v2 in B.items():
            key = (i1+i2, j1+j2, k1+k2)
            out[key] = out.get(key, Fraction(0)) + v1*v2
    return {k: v for k, v in out.items() if v != 0}

def poly_const(v):
    v = Fraction(v)
    return {} if v == 0 else {(0,0,0): v}

def poly_var(idx):
    k = [0,0,0]; k[idx] = 1
    return {tuple(k): Fraction(1)}

def nullspace_Q(rows, num_vars):
    pivots = {}
    for row in rows:
        r = {c: v for c, v in row.items() if v != 0}
        while r:
            col = min(r.keys())
            if col in pivots:
                piv = pivots[col]
                fac = r[col]
                for pc, pv in piv.items():
                    nv = r.get(pc, Fraction(0)) - fac * pv
                    if nv == 0: r.pop(pc, None)
                    else: r[pc] = nv
            else:
                inv = Fraction(1) / r[col]
                pivots[col] = {c: v * inv for c, v in r.items()}
                break
    return len(pivots), num_vars - len(pivots), pivots

def test_scalar_nocyc(max_lvl=2):
    print(f"\n=== 2. Pure scalar 2610.01101 WITHOUT cyclic/reflection (5 charts F_0..F_4), max_lvl={max_lvl} ===")
    for use_qm in [False, True]:
        for zb in [False, True]:
            var_idx = {}
            def get_mons(a, b):
                if zb and (a == 0 or b == 0): return []
                return [(i, j, k) for k in range(min(a,b)+1) for i in range(a-k+1) for j in range(b-k+1)]
            for chart in range(5):
                for a in range(max_lvl+1):
                    for b in range(max_lvl+1):
                        for m in get_mons(a, b):
                            var_idx[(chart, a, b, m)] = len(var_idx)
            num_vars = len(var_idx)
            def lin_add(t, mon, vec, sc=Fraction(1)):
                if sc == 0 or not vec: return
                cur = t.setdefault(mon, {})
                for vid, c in vec.items():
                    nv = cur.get(vid, Fraction(0)) + sc*c
                    if nv == 0: cur.pop(vid, None)
                    else: cur[vid] = nv
                if not cur: t.pop(mon, None)
            def eval_u(chart, a, b, sp, sq, sc):
                mons = get_mons(a, b)
                if not mons: return {}
                mi, mj, mk = max(m[0] for m in mons), max(m[1] for m in mons), max(m[2] for m in mons)
                pp, pq, pc = [poly_const(1)], [poly_const(1)], [poly_const(1)]
                for _ in range(mi): pp.append(poly_mul(pp[-1], sp))
                for _ in range(mj): pq.append(poly_mul(pq[-1], sq))
                for _ in range(mk): pc.append(poly_mul(pc[-1], sc))
                out = {}
                for m in mons:
                    vid = var_idx[(chart, a, b, m)]
                    prod = poly_mul(poly_mul(pp[m[0]], pq[m[1]]), pc[m[2]])
                    for pm, val in prod.items():
                        lin_add(out, pm, {vid: Fraction(1)}, val)
                return out
            Q_var, C_var = poly_var(1), poly_var(2)
            rows = []
            # Adjacent charts i and i+1 (mod 5) share common chord b of F_i = a' of F_{i+1}:
            # F_i(a, h; p=-d, q, c) == F_{i+1}(h, d; p'=-d+q-c, q'=-a, c'=-a-d-c)
            for chart in range(5):
                nxt = (chart + 1) % 5
                for h in range(max_lvl+1):
                    for a in range(max_lvl+1):
                        for d in range(max_lvl+1):
                            subL = (poly_const(-d), Q_var, C_var)
                            subR = (poly_add(poly_add(poly_const(-d), Q_var), C_var, Fraction(-1)),
                                    poly_const(-a),
                                    poly_add(poly_const(-a-d), C_var, Fraction(-1)))
                            diff = eval_u(chart, a, h, *subL)
                            for pm, vec in eval_u(nxt, h, d, *subR).items():
                                lin_add(diff, pm, vec, Fraction(-1))
                            if a + d - h >= 0:
                                for vec in diff.values():
                                    if vec: rows.append(vec)
                            if use_qm:
                                for k1 in range(a + d + 1):
                                    out = {}
                                    for (i, j, k), vec in diff.items():
                                        lin_add(out, (i, j, 0), vec, Fraction(-k1)**k)
                                    for vec in out.values():
                                        if vec: rows.append(vec)
            rk, nd, _ = nullspace_Q(rows, num_vars)
            tag = ("Delta(0 bdry)" if zb else "Scalar       ") + (" Q+&Q-" if use_qm else " Q+ ONLY")
            print(f"  {tag}: vars={num_vars:3d}, rank={rk:3d}, null_dim={nd:2d}")

# ============================================================
# 3. Inspect the 3 solutions when even degree is raised by +1 at levels <= 2!
# ============================================================
def inspect_boosted_solutions():
    print("\n=== 3. Inspecting solutions when even deg <= a+1 (levels <= 2, Q+ & Q- & edges) ===")
    # Run levels <= 2 with even_deg_boost=1 and print the nullspace basis!
    max_lvl = 2
    var_idx = {}
    idx_var = []
    def get_mons(a, b, is_even):
        d1 = (a + 1) if is_even else (a - 1)
        d2 = (b + 1) if is_even else (b - 1)
        return [(i, j, k) for k in range(min(d1, d2)+1) for i in range(d1-k+1) for j in range(d2-k+1)]
    def lookup(a, b, is_even, i, j, k):
        if a > b: a, b, i, j = b, a, j, i
        elif a == b and i > j: i, j = j, i
        key = (a, b, is_even, i, j, k)
        if key not in var_idx:
            var_idx[key] = len(idx_var)
            idx_var.append(key)
        return var_idx[key]
    for a in range(1, max_lvl+1):
        for b in range(1, max_lvl+1):
            for ie in (True, False):
                for m in get_mons(a, b, ie):
                    lookup(a, b, ie, *m)
    num_vars = len(idx_var)
    def lin_add(t, mon, vec, sc=Fraction(1)):
        if sc == 0 or not vec: return
        cur = t.setdefault(mon, {})
        for vid, c in vec.items():
            nv = cur.get(vid, Fraction(0)) + sc*c
            if nv == 0: cur.pop(vid, None)
            else: cur[vid] = nv
        if not cur: t.pop(mon, None)
    def eval_u(a, b, ie, sp, sq, sc):
        mons = get_mons(a, b, ie)
        mi, mj, mk = max(m[0] for m in mons), max(m[1] for m in mons), max(m[2] for m in mons)
        pp, pq, pc = [poly_const(1)], [poly_const(1)], [poly_const(1)]
        for _ in range(mi): pp.append(poly_mul(pp[-1], sp))
        for _ in range(mj): pq.append(poly_mul(pq[-1], sq))
        for _ in range(mk): pc.append(poly_mul(pc[-1], sc))
        out = {}
        for m in mons:
            vid = lookup(a, b, ie, *m)
            prod = poly_mul(poly_mul(pp[m[0]], pq[m[1]]), pc[m[2]])
            for pm, val in prod.items():
                lin_add(out, pm, {vid: Fraction(1)}, val)
        return out
    def mul_kl(kp, lp):
        out = {}
        for (i1,j1,k1), v1 in kp.items():
            for (i2,j2,k2), vec in lp.items():
                lin_add(out, (i1+i2, j1+j2, k1+k2), vec, v1)
        return out
    def sub_l(A, B):
        out = {m: dict(v) for m, v in A.items()}
        for m, vec in B.items(): lin_add(out, m, vec, Fraction(-1))
        return out
    Q_var, C_var = poly_var(1), poly_var(2)
    rows = []
    def addz(lp):
        for vec in lp.values():
            if vec: rows.append(vec)
    for a in range(1, max_lvl+1):
        for h in range(1, max_lvl+1):
            E24 = poly_add(poly_mul(poly_const(Fraction(a,2)), Q_var), C_var, Fraction(h-a,2))
            Re_p0 = eval_u(a, h, True, poly_const(0), Q_var, C_var)
            Ro_p0 = eval_u(a, h, False, poly_const(0), Q_var, C_var)
            eq = {m: dict(v) for m, v in Re_p0.items()}
            for m, vec in mul_kl(E24, Ro_p0).items(): lin_add(eq, m, vec, Fraction(1))
            addz(eq)
    for h in range(1, max_lvl+1):
        for a in range(1, max_lvl+1):
            for d in range(1, max_lvl+1):
                K = a + d - h
                subL = (poly_const(-d), Q_var, C_var)
                subR = (poly_add(poly_add(poly_const(-d), Q_var), C_var, Fraction(-1)),
                        poly_const(-a),
                        poly_add(poly_const(-a-d), C_var, Fraction(-1)))
                dRe = sub_l(eval_u(a, h, True, *subL), eval_u(h, d, True, *subR))
                dRo = sub_l(eval_u(a, h, False, *subL), eval_u(h, d, False, *subR))
                if K >= 1:
                    addz(dRe); addz(dRo)
                elif K == 0:
                    T0 = poly_add(poly_add(poly_const(Fraction(h*d,2)), Q_var, Fraction(-h,2)), C_var, Fraction(d,2))
                    addz(sub_l(dRe, mul_kl(T0, dRo)))
                for K1 in range(a+d+1):
                    K2 = a+d-K1
                    def sc(lp, cv):
                        o = {}
                        for (i,j,k), vec in lp.items(): lin_add(o, (i,j,0), vec, Fraction(cv)**k)
                        return o
                    dRe_c, dRo_c = sc(dRe, -K1), sc(dRo, -K1)
                    if K1 >= 1 and K2 >= 1: addz(dRe_c); addz(dRo_c)
                    elif K1 == 0:
                        T24 = poly_add(poly_const(Fraction(d*h,2)), Q_var, Fraction(-(a+d),2))
                        addz(sub_l(dRe_c, mul_kl(T24, dRo_c)))
                    elif K2 == 0:
                        T25 = poly_add(poly_const(Fraction(a*(h-a-d),2)), Q_var, Fraction(-(a+d),2))
                        addz(sub_l(dRe_c, mul_kl(T25, dRo_c)))
    rk, nd, pivots = nullspace_Q(rows, num_vars)
    print(f"  Levels <= 2, even deg + 1: vars={num_vars}, rank={rk}, null_dim={nd}")
    # Back-substitute to get nullspace basis
    free_cols = [c for c in range(num_vars) if c not in pivots]
    piv_cols_desc = sorted(pivots.keys(), reverse=True)
    for b_i, fc in enumerate(free_cols):
        vec = {fc: Fraction(1)}
        for pc in piv_cols_desc:
            s_val = sum(pv * vec.get(c, Fraction(0)) for c, pv in pivots[pc].items() if c != pc)
            if s_val != 0:
                vec[pc] = -s_val
        # Print R_e(1,1) and R_o(1,1) for this basis vector!
        re11 = [(idx_var[c][3:], v) for c, v in vec.items() if idx_var[c][:3] == (1, 1, True)]
        ro11 = [(idx_var[c][3:], v) for c, v in vec.items() if idx_var[c][:3] == (1, 1, False)]
        ro12 = [(idx_var[c][3:], v) for c, v in vec.items() if idx_var[c][:3] == (1, 2, False)]
        print(f"  Basis {b_i}: Ro(1,1)={ro11}, Ro(1,2)={ro12}")
        print(f"           Re(1,1)={re11}")

# ============================================================
# 4. Check superstring vanishing on {s24=K1, s25=K2} and {[24]=0, s25=K2}!
# ============================================================
def beta_c(a, b): return cmath.exp(loggamma(a) + loggamma(b) - loggamma(a + b))
def A_KN_5pt(X13, X24, X35, X14, X25, N=600):
    chords = [X13, X24, X35, X14, X25]
    best_k = max(range(5), key=lambda k: chords[(4 + k) % 5].real)
    x13, x24, x35, x14, x25 = [chords[(i + best_k) % 5] for i in range(5)]
    c24 = x24 + x35 - x25
    tot = 0.0 + 0j
    val = beta_c(x13, x24) * beta_c(x14, x35)
    for j in range(N):
        tot += val
        val *= (c24 + j)*(x13 + j)*(x14 + j)/((j + 1)*(x13 + x24 + j)*(x14 + x35 + j))
    vs = [val]
    v = val
    for k in range(2):
        j = N + k
        v = v*(c24 + j)*(x13 + j)*(x14 + j)/((j + 1)*(x13 + x24 + j)*(x14 + x35 + j))
        vs.append(v)
    js = np.array([N, N+1, N+2], dtype=complex)
    rhs = np.array([vs[k]*(js[k]**(1+x25)) for k in range(3)], dtype=complex)
    A = np.array([[1.0, 1.0/j, 1.0/(j**2)] for j in js], dtype=complex)
    a0, a1, a2 = np.linalg.solve(A, rhs)
    def tz(p, M): return (M**(1-p))/(p-1) + 0.5*(M**(-p)) + (p/12.0)*(M**(-p-1))
    return tot + a0*tz(1+x25, N) + a1*tz(2+x25, N) + a2*tz(3+x25, N)

def test_superstring_Qminus_zeros():
    print("\n=== 4. Superstring vanishing on Q- loci {s24=K1, s25=K2} and {[24]=0, s25=K2} ===")
    # Pick generic chords with s24 = 1, s25 = 1 (and Re(X) nicely away from poles!)
    # Recall: s24 = X25 - X24 - X35, s25 = X35 - X25 - X13
    # => X24 = -X13 - s24 - s25, X25 = X35 + X24 + s24 = X35 - X13 - s25
    # Test both (K1=1, K2=1) and (K1=0 [on [24]=0 -> E=-T], K2=1)!
    X13 = -0.37 + 0.21j
    X35 = 1.43 - 0.19j
    X14 = 0.81 + 0.33j
    for (K1, K2) in [(1, 1), (1, 2), (0, 1), (0, 2)]:
        X24 = -X13 - K1 - K2
        X25 = X35 - X13 - K2
        I1 = A_KN_5pt(X13, X24+1, X35, X14+1, X25+1)
        I2 = A_KN_5pt(X13+1, X24+1, X35+1, X14+1, X25+1)
        s13 = X14 - X13 - X24
        s24 = -(-K1) # = K1
        s14 = X24 - X14 - X25
        T = 0.5*(X13*X35 - s14*X24 + s13*s24)
        Me = X13*X35*I1 - T*I2
        Mo = -I2
        if K1 >= 1 and K2 >= 1:
            print(f"  (K1={K1}, K2={K2}): |Me|={abs(Me):.2e}, |Mo|={abs(Mo):.2e}  (BOTH vanish!)")
        else:
            # On [24]=0, E = -T, so Me + E Mo = Me - T Mo should vanish (while Me, Mo separately do NOT!)
            print(f"  (K1={K1}, K2={K2}) on [24]=0: |Me|={abs(Me):.3e}, |Mo|={abs(Mo):.3e}, |Me - T*Mo|={abs(Me - T*Mo):.2e}")

if __name__ == "__main__":
    test_single_pole_degree_in_pc()
    test_scalar_nocyc(max_lvl=2)
    inspect_boosted_solutions()
    test_superstring_Qminus_zeros()
