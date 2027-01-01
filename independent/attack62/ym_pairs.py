"""Two-gluon operator Gamma_2 from the Yang-Mills Hamiltonian on S^3 (Coulomb gauge), all helicities: python ym_pairs.py [Emax]"""
import sys, itertools
from math import factorial, sqrt, pi
import numpy as np

EMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 6
H = lambda n: sum(1 / r for r in range(1, n + 1))
c1 = lambda k: -H(k) + 1 / 4 + 1 / (2 * k)

# quadrature on S^3: z1 = cos x e^{i th}, z2 = sin x e^{i ph}, dV = du dth dph / 2, u = sin^2 x
nt, nu = 2 * EMAX + 5, EMAX + 3
u, wu = np.polynomial.legendre.leggauss(nu); u = (u + 1) / 2; wu = wu / 2
ang = 2 * pi * np.arange(nt) / nt
U, T, P = [q.ravel() for q in np.meshgrid(u, ang, ang, indexing='ij')]
W = (np.repeat(wu, nt * nt) * (2 * pi / nt) ** 2) / 2
al, be = np.sqrt(1 - U) * np.exp(1j * T), np.sqrt(U) * np.exp(1j * P)

def Dmat(p):
    """Spin p/2 matrix D_{mn}(g) on the grid, g = [[al, be], [-be*, al*]]."""
    out = np.zeros((p + 1, p + 1, len(al)), complex)
    for n in range(p + 1):           # column n: image of x^{p-n} y^n / sqrt((p-n)! n!)
        for i in range(p - n + 1):
            for j in range(n + 1):
                m = i + j            # number of y
                cf = factorial(p - n) / factorial(i) / factorial(p - n - i) * factorial(n) / factorial(j) / factorial(n - j)
                cf *= sqrt(factorial(p - m) * factorial(m) / factorial(p - n) / factorial(n))
                out[m, n] += cf * al ** (p - n - i) * (-be.conj()) ** i * be ** (n - j) * al.conj() ** j
    return out

def spin(p):
    j = p / 2; m = j - np.arange(p + 1)
    Jp = np.diag(np.sqrt(j * (j + 1) - m[1:] * (m[1:] + 1)), 1).astype(complex)
    return np.array([(Jp + Jp.T) / 2, (Jp - Jp.T) / 2j, np.diag(m)])

eps = np.zeros((3, 3, 3))
for a, b, c in itertools.permutations(range(3)): eps[a, b, c] = np.linalg.det(np.eye(3)[[a, b, c]])

modes, lab, scal, sk = [], [], [], []       # transverse modes (3, grid) with curl eigenvalue lab; scalar harmonics
K = EMAX + 1
for p in range(K + 1):
    D, J = Dmat(p), spin(p)
    curl = 2 * np.eye(3 * (p + 1)) + 2 * sum(np.kron(1j * eps[:, b, :], J[b]) for b in range(3))
    assert np.allclose(curl, curl.conj().T)
    w, v = np.linalg.eigh(curl)
    for q in range(len(w)):
        k = int(round(w[q])); assert abs(w[q] - k) < 1e-9
        if k and 2 <= abs(k) <= K:
            f = np.einsum('mng,an->mag', D, v[:, q].reshape(3, p + 1)) * sqrt((p + 1) / (2 * pi ** 2))
            for m in range(p + 1): modes.append(f[m]); lab.append(k)
    for m in range(p + 1):
        for n in range(p + 1): scal.append(D[m, n] * sqrt((p + 1) / (2 * pi ** 2))); sk.append(p * (p + 2))
modes, lab, scal, sk = np.array(modes), np.array(lab), np.array(scal), np.array(sk)
G = modes.reshape(len(modes), -1); W3 = np.tile(W, 3)
low = np.where(abs(lab) <= 3)[0]
assert np.allclose((G[low].conj() * W3) @ G[low].T, np.eye(len(low))), "orthonormality"

ext = {h * k: np.where(lab == h * k)[0] for h in (1, -1) for k in range(2, EMAX - 1)}
for h, ix in ext.items(): assert len(ix) == h * h - 1

def pair(f1, f2):
    """Overlaps of f1 x f2 with conj transverse modes, and of f1.f2 with conj scalars; plus the same with unconjugated ones."""
    B = np.cross(f1[:, None], f2[None], axis=2).reshape(-1, 3 * len(W)) * W3
    S = np.einsum('iag,jag->ijg', f1, f2).reshape(-1, len(W)) * W
    return B, S
def proj(B, S, cj):
    m, s = (G.conj(), scal.conj()) if cj else (G, scal)
    return B @ m.T, S @ s.T

def channel(L, R, h, om, shape):
    """Channel function g_{ij|kl}: contact + transverse exchange + Coulomb; L uses conj modes, R plain ones. h = curls, om = signed frequencies."""
    (Bl, Sl), (Br, Sr) = L, R
    Om = om[0] + om[1]; den = lab ** 2 - Om ** 2
    v = (h[0] + h[1] + lab) * (h[2] + h[3] + lab)
    res = np.abs(Bl).max(0) * np.abs(Br).max(0)
    assert np.all(res[den == 0] < 1e-9), "resonant exchange"
    fac = np.where(den == 0, 0, 1 - v / np.where(den == 0, 1, den))
    with np.errstate(divide='ignore', invalid='ignore'):
        fs = np.where(sk == 0, 0, ((h[0] - h[1]) * (h[2] - h[3]) - (om[1] - om[0]) * (om[3] - om[2])) / np.where(sk == 0, 1, sk))
    return ((Bl * fac) @ Br.T + (Sl * fs) @ Sr.T).reshape(shape)

def block(E, hin, hout):
    """K(3,4;1,2) = coefficient of f^{e13}f^{e24} in <34|Gamma_2|12>/g^2 (s-channel removed by Jacobi), times 4 pi^2."""
    ins = [(hin[0] * k, hin[1] * (E - k)) for k in range(2, E - 1)]
    outs = [(hout[0] * k, hout[1] * (E - k)) for k in range(2, E - 1)]
    rows = []
    for (c, d) in outs:
        row = []
        for (a, b) in ins:
            f1, f2, f3, f4 = modes[ext[a]], modes[ext[b]], modes[ext[c]].conj(), modes[ext[d]].conj()
            n1, n2, n3, n4 = map(len, (f1, f2, f3, f4)); oa, ob, oc, od = abs(a), abs(b), -abs(c), -abs(d)
            gt = channel(proj(*pair(f1, f3), True), proj(*pair(f2, f4), False), (a, c, b, d), (oa, oc, ob, od), (n1, n3, n2, n4))
            gs = channel(proj(*pair(f1, f2), True), proj(*pair(f3, f4), False), (a, b, c, d), (oa, ob, oc, od), (n1, n2, n3, n4))
            M = np.einsum('acbd->cdab', gt) + np.einsum('abcd->cdab', gs)
            row.append(M.reshape(n3 * n4, n1 * n2) / sqrt(16 * abs(a * b * c * d)) * 4 * pi ** 2)
        rows.append(row)
    return np.block(rows), ins, outs

def verma(E, D, j, jp, short):
    dim = lambda l, D0, a, b: sum((2 * J + 1) * (2 * Jp + 1) for q in range(l % 2, l + 1, 2)
                                  for J in np.arange(abs(a - q / 2), a + q / 2 + .1) for Jp in np.arange(abs(b - q / 2), b + q / 2 + .1))
    l = E - D
    return 0 if l < 0 else int(dim(l, D, j, jp) - (dim(l - 1, D, j - .5, jp - .5) if short and l > 0 else 0))

def show(x): return dict(zip(*[q.tolist() for q in np.unique(np.round(x, 5), return_counts=True)]))

if __name__ == '__main__':
    for E in range(4, EMAX + 1):
        M, ins, outs = block(E, (1, 1), (1, 1))
        one = np.concatenate([np.full((a * a - 1) * (b * b - 1), c1(abs(a)) + c1(abs(b))) for a, b in ins])
        assert np.allclose(M, M.conj().T)
        ev = np.linalg.eigvalsh(M - np.diag(one))
        want = [2 * H(r) for r in range(3) for _ in range(verma(E, 4, 0, r, False))] + [2 * H(n + 2) for n in range(1, E) for _ in range(verma(E, 4 + n, n / 2, 2 + n / 2, True))]
        print(f"E={E} ++ -> ++ : max |eig - 2H_r| = {abs(ev - np.sort(want)).max():.1e}", show(ev))
        # opposite helicities: 1=+, 2=-; stay 3=+,4=- ; swap: colour 1 -> the - gluon
        St, ins, _ = block(E, (1, -1), (1, -1)); Sw, _, outs = block(E, (1, -1), (-1, 1))
        # reorder swap rows from (3=-,4=+) to (+,-)
        idx, off = {}, 0
        for (c, d) in outs: idx[(d, c)] = (off, len(ext[c]), len(ext[d])); off += len(ext[c]) * len(ext[d])
        Sw2 = np.vstack([Sw[idx[p][0]:idx[p][0] + idx[p][1] * idx[p][2]].reshape(idx[p][1], idx[p][2], -1).transpose(1, 0, 2).reshape(idx[p][1] * idx[p][2], -1) for p in ins])
        one = np.concatenate([np.full((a * a - 1) * (b * b - 1), c1(abs(a)) + c1(abs(b))) for a, b in ins])
        St0 = St - np.diag(one)
        w1, w2 = [], []
        for n in range(E - 3):
            s = 6 / ((n + 1) * (n + 2) * (n + 3) * (n + 4)); m = verma(E, 4 + n, 1 + n / 2, 1 + n / 2, True)
            w1 += [H(n) + H(n + 4)] * m; w2 += [H(n) + H(n + 4) - (-1) ** n * s] * m
        e1, e2 = np.linalg.eigvalsh(St0), np.linalg.eigvalsh(St0 + Sw2)
        print(f"E={E} +- -> +- stay: max |eig - (H_n+H_n+4)| = {abs(e1 - np.sort(w1)).max():.1e}", show(e1))
        print(f"E={E} +- stay + swap (colour-symmetric, e.g. singlet): max |eig - (H_n+H_n+4 -(-1)^n 6/..)| = {abs(e2 - np.sort(w2)).max():.1e}", show(e2),
              f"[stay,swap] = {abs(St0 @ Sw2 - Sw2 @ St0).max():.1e}")
        # helicity violating blocks must vanish
        X, _, _ = block(E, (1, 1), (1, -1)); Y, _, _ = block(E, (1, 1), (-1, -1))
        print(f"E={E} ++ -> +-: {abs(X).max():.1e}   ++ -> --: {abs(Y).max():.1e}")
