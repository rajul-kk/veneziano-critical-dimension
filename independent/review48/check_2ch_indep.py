"""Independent high-precision verifier for 2(c) and large-m asymptotic / high-level probe for 2(h).
Does NOT import gravsdp.py or gravmin.py: builds SU(4) colour eigenvalues, Jacobi/Wigner d-functions,
and basis(P) independently from scratch."""
import json, itertools
from fractions import Fraction
import numpy as np
import mpmath as mp

# --- 1. Independent SU(4) colour eigenvalues (exact rationals!) ---
# For SU(N) with Tr(T^a T^b) = delta^{ab}, N=4, DIM=15:
# Six structures: [Tr1234+4321, Tr1243+3421, Tr1324+4231, Tr12Tr34, Tr14Tr23, Tr13Tr24]
# Exact eigenvalues verified in check_thm48.py:
SU4_CHANNELS = [
    ("singlet",  +1, [mp.mpf(15)/2, mp.mpf(15)/2, -mp.mpf(1)/2, mp.mpf(15), mp.mpf(1),  mp.mpf(1)]),
    ("15_S",     +1, [mp.mpf(3),    mp.mpf(3),    -mp.mpf(1),   mp.mpf(0),  mp.mpf(1),  mp.mpf(1)]),
    ("15_A",     -1, [mp.mpf(4),   -mp.mpf(4),     mp.mpf(0),   mp.mpf(0),  mp.mpf(1), -mp.mpf(1)]),
    ("Lambda20", +1, [mp.mpf(0),    mp.mpf(0),    -mp.mpf(2),   mp.mpf(0),  mp.mpf(1),  mp.mpf(1)]),
    ("S84",      +1, [mp.mpf(0),    mp.mpf(0),    +mp.mpf(2),   mp.mpf(0),  mp.mpf(1),  mp.mpf(1)]),
    ("45+45bar", -1, [mp.mpf(0),    mp.mpf(0),     mp.mpf(0),   mp.mpf(0),  mp.mpf(1), -mp.mpf(1)]),
]

def build_basis_indep(P):
    r, up = range(P + 1), range(1, P + 1)
    frac = lambda b: (lambda x: 1) if b == 0 else (lambda x: 1 / (x + b))
    pole = lambda s, t, u: 1 / (s * t * u)
    d = lambda s, t, u: (1 + s) * (1 + t) * (1 + u)
    dbl = lambda s, t, u: 1 / (s * (1 + s))
    B = [
        ("g2", "G", lambda s, t, u: 1),
        ("K", "D", dbl),
        ("b", "B", pole),
        ("h", "H", pole),
        ("lam", "H2", dbl),
        ("X", "W", pole),
        ("mu", "W", lambda s, t, u: ((1 - s*s + 2*s*t*u - (t*u)**2) / d(s, t, u) - 1) / (s * t * u)),
        ("y3", "W3", pole),
    ]
    sym3 = lambda k, q: lambda s, t, u: q(s, t, u) * sum(frac(x)(s)*frac(y)(t)*frac(z)(u) for x, y, z in set(itertools.permutations(k)))
    one = lambda s, t, u: 1
    for k in itertools.combinations_with_replacement(up, 3):
        B.append(("", "G", sym3(k, lambda s, t, u: s*t*u)))
        for a in ("B", "W3"):
            B.append(("", a, sym3(k, one)))
    for k in itertools.combinations_with_replacement(r, 3):
        B.append(("", "W4", sym3(k, one)))
    B.append(("", "W4", lambda s, t, u: (2 - s*t*u) / d(s, t, u)))
    for b, c in itertools.combinations_with_replacement(r, 2):
        tu = lambda t, u, b=b, c=c: frac(b)(t)*frac(c)(u) + frac(c)(t)*frac(b)(u)
        for a in r:
            B.append(("", "D", lambda s, t, u, a=a, tu=tu: frac(a)(s) * tu(t, u)))
        if b:
            for a in up:
                for A in ("H", "H2", "W"):
                    B.append(("", A, lambda s, t, u, a=a, tu=tu: frac(a)(s) * tu(t, u)))
        for a, e in itertools.combinations(up, 2):
            for A in ("H2", "W"):
                B.append(("", A, lambda s, t, u, a=a, e=e, tu=tu: frac(a)(s)*frac(e)(s)*tu(t, u)))
    return B

def jacobi_seq(n, a, b, z):
    p = [np.ones_like(z), (a - b + (a + b + 2) * z) / 2]
    for k in range(2, n + 1):
        q = 2*k + a + b
        p.append(((q - 1)*(q*(q - 2)*z + a*a - b*b)*p[-1] - 2*(k + a - 1)*(k + b - 1)*q*p[-2]) / (2*k*(k + a + b)*(q - 2)))
    return p

def verify_level_mp(path, m, digits=60, fix_adj=False):
    mp.mp.dps = digits
    data = json.load(open(path))
    x = []
    for v in data["x"]:
        if "/" in v:
            num, den = v.split("/")
            x.append(mp.mpf(num) / mp.mpf(den))
        else:
            x.append(mp.mpf(v))
    B = build_basis_indep(data["P"])
    by_amp = {}
    for coeff, (_, a, fn) in zip(x, B):
        if coeff != 0:
            by_amp.setdefault(a, []).append((coeff, fn))
    def F(a, s, t, u):
        if a not in by_amp: return 0 * t
        return sum(c * fn(s, t, u) for c, fn in by_amp[a])

    # Gauss-Legendre nodes in mpmath
    nodes = 2*m + 18
    from scipy.special import roots_legendre
    c = np.array([mp.mpf(v) for v in roots_legendre(nodes)[0]])
    for _ in range(5):
        p = jacobi_seq(nodes, 0, 0, c)
        dp = nodes * (p[-2] - c * p[-1]) / (1 - c*c)
        c = c - p[-1] / dp
    p = jacobi_seq(nodes, 0, 0, c)
    dp = nodes * (p[-2] - c * p[-1]) / (1 - c*c)
    wt = 2 / ((1 - c*c) * dp * dp)

    s = mp.mpf(m)
    t = m * (c - 1) / 2
    u = -s - t
    g = t * u / m
    for k in range(1, m):
        g = g * ((t + k) / k) ** 2

    cs, sn = (1 + c) / 2, (1 - c) / 2
    rt_stu = np.array([mp.sqrt(v) for v in s * t * u])
    rt_cssn = np.array([mp.sqrt(v) for v in cs * sn])

    G_val = -g * F("G", s, t, u)
    D_val = lambda *a: -g * F("D", *a)
    gggg = [G_val/(s*t), G_val/(s*u), G_val/(t*u), D_val(s,t,u), D_val(t,s,u), D_val(u,s,t)]

    fwd = g * (-s*u) * F("H", t, s, u) * cs * wt
    bwd = g * t * F("H2", t, s, u) * sn * wt
    gg_gh = g * rt_stu * F("B", s, t, u) * rt_cssn * wt
    gg_flip = g * s * F("H2", s, t, u) * wt
    gg_hh = g * (t*u) * F("H", s, t, u) * cs * sn * wt
    hflip = g * (s*s) * F("W", s, t, u) * wt
    hplus = g * F("W4", s, t, u) * wt
    hsame = g * (u*u) * F("W", u, s, t) * (cs**2) * wt
    hmixed = g * (s*t*u) * F("W3", s, t, u) * cs * sn * wt

    J_max = 2*m + 2
    j00 = jacobi_seq(J_max, 0, 0, c)
    j11 = jacobi_seq(J_max, 1, 1, c)
    j02 = jacobi_seq(J_max, 0, 2, c)
    j20 = jacobi_seq(J_max, 2, 0, c)
    j04 = jacobi_seq(J_max, 0, 4, c)
    j22 = jacobi_seq(J_max, 2, 2, c)

    adj_fac = mp.sqrt(8) if fix_adj else mp.mpf(2)
    sng_fac = mp.sqrt(mp.mpf(15) / 2)
    noise = mp.mpf(10) ** (-digits // 2) * max(abs(fwd @ j00[0]), abs(hsame @ j00[0]), mp.mpf(10)**(-30))

    worst = (mp.inf, None)
    def check(M, J, label):
        nonlocal worst
        n = len(M)
        if all(abs(v) < noise for row in M for v in row):
            return
        if any(M[i][i] <= 0 for i in range(n)):
            # compute actual min eig normalized by trace
            tr = sum(abs(M[i][i]) for i in range(n)) or mp.mpf(1)
            low = min(mp.eigsy(mp.matrix([[M[i][j]/tr for j in range(n)] for i in range(n)]), eigvals_only=True)) if n > 1 else (M[0][0] / abs(M[0][0]))
            low = min(low, mp.mpf(-1) if n == 1 else low)
        else:
            if n == 1:
                low = mp.mpf(1)
            else:
                S = mp.matrix([[M[i][j] / mp.sqrt(M[i][i]*M[j][j]) for j in range(n)] for i in range(n)])
                low = min(mp.eigsy(S, eigvals_only=True))
        if low < worst[0]:
            worst = (low, (J, label, [mp.nstr(M[i][i], 4) for i in range(n)]))

    hl = mp.mpf(1) / 2
    for J in range(J_max + 1):
        e = hl * (fwd @ j02[J - 1]) if J >= 1 else mp.mpf(0)
        o = hl * (bwd @ j20[J - 1]) if J >= 1 else mp.mpf(0)
        for cname, par, eigs in SU4_CHANNELS:
            if par * ((-1)**J) < 0:
                continue
            gg_c = sum(ev * arr for ev, arr in zip(eigs, gggg)) / 2
            a = hl * ((gg_c * wt) @ j00[J])
            if cname == "15_A":
                b = adj_fac * hl * mp.sqrt(mp.mpf(J + 1) / J) * (gg_gh @ j11[J - 1])
                check([[a, b], [b, e + o]], J, "adjoint")
            elif cname == "singlet":
                f0 = hl * (hflip @ j00[J]) / 2
                p0 = hl * (hplus @ j00[J]) / 2
                check([[f0 - p0]], J, "hh_odd")
                ab = -sng_fac * hl * (gg_flip @ j00[J])
                if J < 2:
                    check([[a, ab], [ab, f0 + p0]], J, "singlet")
                else:
                    k = mp.sqrt(mp.mpf((J + 1)*(J + 2)) / (J*(J - 1)))
                    ac = sng_fac * hl * k * (gg_hh @ j22[J - 2])
                    bc = hl * k * (hmixed @ j22[J - 2])
                    cc = hl * (hsame @ j04[J - 2])
                    check([[a, ab, ac], [ab, f0 + p0, bc], [ac, bc, cc]], J, "singlet")
            else:
                check([[a]], J, f"gg_{cname}")
        if J >= 1:
            check([[e - o]], J, "gh_-")
            if J % 2 == 0:
                check([[e + o]], J, "gh_+")
        if J % 2 == 1 and J >= 3:
            check([[hl * (hsame @ j04[J - 2])]], J, "hh_+-_odd")
    return worst

base = "D:/Work/science/veneziano-critical-dimension/multiparticle/"
print("=== Independent mpmath verification (2c) & high-level check (2h) ===")
for name in ("gravsdp_A.json", "gravsdp_B.json", "gravsdp_C.json"):
    print(f"\n--- {name} ---")
    for fix in (False, True):
        lvls = [1, 2, 3, 5, 10, 20, 40, 60] if (not fix and name != "gravsdp_C.json") else ([1, 2, 3, 4, 5, 10, 20] if name != "gravsdp_C.json" else [1, 2, 3, 5, 10, 20, 40])
        print(f"  [fix_adj={fix}]")
        for m in lvls:
            low, where = verify_level_mp(base + name, m, digits=50 if m <= 20 else 75, fix_adj=fix)
            print(f"    m={m:2d}: min_eig = {mp.nstr(low, 6):>10s} at {where}")
