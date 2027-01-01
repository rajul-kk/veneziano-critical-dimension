import numpy as np
from scipy.special import eval_gegenbauer, roots_gegenbauer
import sys

def su(n):
    out = []
    for i in range(n):
        for j in range(i):
            for x in (1, 1j):
                m = np.zeros((n, n), complex)
                m[i, j], m[j, i] = x, np.conj(x)
                out.append(m / 2 ** 0.5)
    for k in range(1, n):
        out.append(np.diag([1.0] * k + [-k] + [0] * (n - k - 1)).astype(complex) / (k * (k + 1)) ** 0.5)
    return np.array(out)

def colour_mats(T):
    # Structures for (1,2) -> (4,3):
    # 0: Tr(1234)+Tr(4321), 1: Tr(1243)+Tr(3421), 2: Tr(1324)+Tr(4231)
    # 3: Tr(12)Tr(34), 4: Tr(14)Tr(23), 5: Tr(13)Tr(24)
    d = len(T)
    TT = np.einsum("aij,bjk->abik", T, T)
    tr1234 = np.einsum("abij,cdji->abcd", TT, TT)
    s0 = tr1234 + tr1234.transpose(3, 2, 1, 0)
    s1 = s0.transpose(0, 1, 3, 2)
    s2 = s0.transpose(0, 2, 1, 3)
    I = np.eye(d)
    d0 = np.einsum("ab,cd->abcd", I, I)
    d1 = np.einsum("ad,bc->abcd", I, I)
    d2 = np.einsum("ac,bd->abcd", I, I)
    raw = [s0, s1, s2, d0, d1, d2]
    return [r.transpose(0, 1, 3, 2).reshape(d*d, d*d).real for r in raw]

def check_colour_eigs(n):
    T = su(n)
    C = colour_mats(T)
    d = len(T)
    swap = np.eye(d*d).reshape(d, d, d, d).transpose(0, 1, 3, 2).reshape(d*d, d*d)
    rng = np.random.default_rng(42)
    M = sum(w * c for w, c in zip(rng.normal(size=6), C)) + 1.37 * swap
    M = (M + M.T) / 2
    vals, vecs = np.linalg.eigh(M)
    rounded = np.round(vals, 5)
    uniq, counts = np.unique(rounded, return_counts=True)
    print(f"=== SU({n}) colour channels (dim adj = {d}, total = {d*d}) ===")
    chan = []
    for u, cnt in zip(uniq, counts):
        idx = np.argmin(np.abs(vals - u))
        v = vecs[:, idx]
        eigs = [float(v @ c @ v) for c in C]
        par = float(v @ swap @ v)
        chan.append((cnt, par, eigs))
        print(f"  mult={cnt:3d}, parity={par:+.1f}, eigs=[s0={eigs[0]:+6.2f}, s1={eigs[1]:+6.2f}, s2={eigs[2]:+6.2f}, d0={eigs[3]:+6.2f}, d1={eigs[4]:+6.2f}, d2={eigs[5]:+6.2f}]")
    return chan

chan4 = check_colour_eigs(4)
check_colour_eigs(5)

# Now test the infinite-spin toy model at m_1 = 1!
# G = 1 + alpha * s*t*u / ((1-s)*(1-t)*(1-u))
# a1234 = -G/(s*t), a1243 = -G/(s*u), a1324 = -G/(t*u)
# d(t|s,u) = beta * (1/((1-s)*(1-t)) + 1/((1-u)*(1-t)))
# Wait: check residue at s = 1 in 1/(1-s) convention!
# Res_{1-s} G = alpha * 1 * t * u / ((1-t)*(1-u))
# Res_{1-s} a1234 = -alpha * u / ((1-t)*(1-u))
# Res_{1-s} a1243 = -alpha * t / ((1-t)*(1-u))
# Res_{1-s} a1324 = -alpha / ((1-t)*(1-u))
# Res_{1-s} d(s|t,u) = beta * (1/(1-t) + 1/(1-u))
# Res_{1-s} d(t|s,u) = beta / (1-t)
# Res_{1-s} d(u|s,t) = beta / (1-u)

alpha = 1.0
beta = 2.0
for D in (4, 10):
    al = (D - 3) / 2
    x, w = roots_gegenbauer(80, al)
    t = (x - 1) / 2
    u = -1 - t
    r = [
        -alpha * u / ((1 - t) * (1 - u)),
        -alpha * t / ((1 - t) * (1 - u)),
        -alpha / ((1 - t) * (1 - u)),
        beta * (1 / (1 - t) + 1 / (1 - u)),
        beta / (1 - t),
        beta / (1 - u),
    ]
    min_pw = 1e9
    for l in range(30):
        p = eval_gegenbauer(l, al, x)
        norm = (w * p * p).sum()
        c = [(w * p * y).sum() / norm for y in r]
        for cnt, par, eigs in chan4:
            if par * ((-1) ** l) > 0:
                val = sum(a * b for a, b in zip(c, eigs))
                min_pw = min(min_pw, val)
    print(f"Infinite-spin toy model (alpha={alpha}, beta={beta}) D={D} SU(4) l=0..29: min partial wave = {min_pw:.6e}")
