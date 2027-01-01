"""Item D Part 2 (2c & 2h): Independent mpmath verification of CURRENT A, B, C, D
(completely independent of gravsdp.py), including spin truncation check J > 2m,
tracking worst (J, channel) up to m = 60, and probing B's falling margin!"""
import json, itertools
import numpy as np
import mpmath as mp
from scipy.special import roots_legendre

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
        for a in ("B", "W3"): B.append(("", a, sym3(k, one)))
    for k in itertools.combinations_with_replacement(r, 3):
        B.append(("", "W4", sym3(k, one)))
    B.append(("", "W4", lambda s, t, u: (2 - s*t*u) / d(s, t, u)))
    for b, c in itertools.combinations_with_replacement(r, 2):
        tu = lambda t, u, b=b, c=c: frac(b)(t)*frac(c)(u) + frac(c)(t)*frac(b)(u)
        for a in r: B.append(("", "D", lambda s, t, u, a=a, tu=tu: frac(a)(s) * tu(t, u)))
        if b:
            for a in up:
                for A in ("H", "H2", "W"): B.append(("", A, lambda s, t, u, a=a, tu=tu: frac(a)(s) * tu(t, u)))
        for a, e in itertools.combinations(up, 2):
            for A in ("H2", "W"): B.append(("", A, lambda s, t, u, a=a, e=e, tu=tu: frac(a)(s)*frac(e)(s)*tu(t, u)))
    return B

def jacobi_seq(n, a, b, z):
    p = [np.ones_like(z), (a - b + (a + b + 2) * z) / 2]
    for k in range(2, n + 1):
        q = 2*k + a + b
        p.append(((q - 1)*(q*(q - 2)*z + a*a - b*b)*p[-1] - 2*(k + a - 1)*(k + b - 1)*q*p[-2]) / (2*k*(k + a + b)*(q - 2)))
    return p

def verify_level_mp(path, m, digits=55):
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

    nodes = 2*m + 14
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

    J_max = 2*m + 3
    j00 = jacobi_seq(J_max, 0, 0, c)
    j11 = jacobi_seq(J_max, 1, 1, c)
    j02 = jacobi_seq(J_max, 0, 2, c)
    j20 = jacobi_seq(J_max, 2, 0, c)
    j04 = jacobi_seq(J_max, 0, 4, c)
    j22 = jacobi_seq(J_max, 2, 2, c)

    adj_fac = mp.sqrt(8)  # TRUE sqrt(2*N)
    sng_fac = mp.sqrt(mp.mpf(15) / 2)
    scale_ref = max(abs(fwd @ j00[0]), abs(hsame @ j00[0]), mp.mpf(10)**(-30))
    noise = mp.mpf(10) ** (-digits // 2) * scale_ref

    worst = (mp.inf, None)
    max_high_J = mp.mpf(0)

    def check(M, J, label):
        nonlocal worst, max_high_J
        n = len(M)
        mx = max(abs(v) for row in M for v in row)
        if J > 2*m:
            max_high_J = max(max_high_J, mx / scale_ref)
        if mx < noise:
            return
        if any(M[i][i] <= 0 for i in range(n)):
            low = mp.mpf(-1)
        elif n == 1:
            low = mp.mpf(1)
        else:
            S = mp.matrix([[M[i][j] / mp.sqrt(M[i][i]*M[j][j]) for j in range(n)] for i in range(n)])
            low = min(mp.eigsy(S, eigvals_only=True))
        if low < worst[0]:
            worst = (low, (J, label))

    hl = mp.mpf(1) / 2
    for J in range(J_max + 1):
        e = hl * (fwd @ j02[J - 1]) if J >= 1 else mp.mpf(0)
        o = hl * (bwd @ j20[J - 1]) if J >= 1 else mp.mpf(0)
        for cname, par, eigs in SU4_CHANNELS:
            if par * ((-1)**J) < 0: continue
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
            if J % 2 == 0: check([[e + o]], J, "gh_+")
        if J % 2 == 1 and J >= 3:
            check([[hl * (hsame @ j04[J - 2])]], J, "hh_+-_odd")
    return worst, max_high_J

if __name__ == "__main__":
    base = "D:/Work/science/veneziano-critical-dimension/multiparticle/"
    for name, lvls in [
        ("gravsdp_A.json", [1, 2, 3, 5, 10, 20, 40, 60]),
        ("gravsdp_B.json", [1, 2, 3, 5, 7, 10, 20, 40, 60]),
        ("gravsdp_C.json", [1, 2, 3, 5, 10, 20]),
        ("gravsdp_D.json", [1, 2, 3, 5, 10, 20, 40, 60]),
    ]:
        print(f"\n=== {name} ===")
        for m in lvls:
            dps = 45 if m <= 20 else 65
            (low, where), hiJ = verify_level_mp(base + name, m, digits=dps)
            print(f"  m={m:2d}: min_eig = {mp.nstr(low, 6):>10s} at {str(where):22s} | max(J>2m) = {mp.nstr(hiJ, 3)}", flush=True)
