"""Signs of Theorem V, steps 2 to 5, on string-type trees with delta != 0. Usage: python -B -X utf8 signs.py"""
import mpmath as mp
mp.mp.dps = 40
S = lambda x: mp.sin(mp.pi * x)
eps = mp.mpf(10) ** -15
LEG = [(0, 0, 1), (1, 0, '.7'), (0, 1, '-.4'), (2, 1, '.3'), (1, 2, '1.1')]


def trees(a, b, d):
    """F12, F21, G for exponents a, b and c = d - a - b, overall signs fixed by factorisation; Gbar from step 2 applied to F21."""
    F12 = F21 = G = 0
    for i, j, r in LEG:
        x, y, r = a - i, b - j, mp.mpf(r)
        F12 += r * mp.beta(x, y)
        F21 -= r * (-1) ** j * mp.beta(1 - x - y, y)
        G -= r * (-1) ** i * mp.beta(x, 1 - x - y)
    return F12, F21, G, -S(d - b) / S(a) * F21


if __name__ == '__main__':
    for d in (0, 1, 2, -3):
        a, b = mp.mpc('.37', '.21'), mp.mpc('1.61', '-.3')
        c = d - a - b
        F12, F21, G, Gb = trees(a, b, d)
        print('delta %2d: F12 = -(s_c/s_a+c) G  %.0e;  X1  %.0e;  K = Gbar-(-1)^delta G  %.0e' % (
            d, abs(F12 + S(c) / S(a + c) * G), abs(S(a) * F12 + S(a + b) * F21), abs(Gb - (-1) ** d * G)))
        # residues at a = -m of F12 and G: opposite-edge sign -(-1)^m
        rs = []
        for m in range(0, 4):
            f, g = [trees(-m + eps, b, d)[k] * eps for k in (0, 2)]
            rs.append(mp.nstr(g / f, 6))
        print('   Res G / Res F12 at a = -m, m = 0..3:', *rs)
    # delta not an integer: the exchange formula puts b-poles in G (step 3)
    d, a = mp.mpf('.3'), mp.mpf('.37')
    G = lambda b: -S(d - b) / S(d - a - b) * mp.beta(a, b)
    print('delta = .3: residue of G at b = 0, -1:', *(mp.nstr(G(-n + eps) * eps, 6) for n in (0, 1)), '(not allowed)')
