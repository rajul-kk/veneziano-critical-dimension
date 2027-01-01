"""The six-scalar amplitude at m^2 = -1 lifted from its residues (Theorem 21), levels 0 and 1 of the family: python lift6.py low, or six <chord>, direct <chord>, regge <chord> <seed> <log10 of lambda>; chords as 02

States: 'f' (phi, level 0), 'S' and 'V' (massless scalar and vector, level 1). Metric mostly plus, P^2 = 1 + Y, sum over V polarisations = metric.
A leg is (type, momentum, eps); a residue on a set of chords is the product of the cell amplitudes, summed over states.
"""
import random
import sys
from functools import lru_cache
from itertools import combinations, product
from mpmath import expjpi, gamma, log, loggamma, exp, matrix, lu_solve, mp, mpf, sqrt
from lift5 import CUT, gate, power

mp.dps = 40
r = mpf(1)
h, q = 1/(1 + r), r/(1 + r)                                          # coupling^2 of V and of S
gV, gS = sqrt(h/2), sqrt(q)
LEVEL = {'f': 0, 'S': 1, 'V': 1}


@lru_cache(200000)
def dress(y, lam):
    """Pole 1/y, next pole at y = -2, ~ lam^-y for large lam."""
    return power(y, lam) + lam*power(y + 1, lam)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def lin(*terms):
    """Sum of scalar times vector."""
    return [sum(c*v[i] for c, v in terms) for i in range(len(terms[0][1]))]


def field(k, e, p):
    """The vector F p, F = k eps - eps k."""
    return lin((dot(e, p), k), (-dot(k, p), e))


def gg(x, y, z):
    """G(x) G(y)/G(z); also at large positive arguments."""
    if max(abs(x), abs(y), abs(z)) < 50:
        return gamma(x)*gamma(y)/gamma(z)
    return exp(loggamma(x) + loggamma(y) - loggamma(z))


def soft(z, y):
    """(cz, cy): A = cz eps.pz + cy eps.py is gauge invariant, k.pz = z/2, k.py = y/2, with only the poles 2/z and -2/y."""
    a, b = 2*dress(z, y), -2*dress(y, z)
    e, g = gate(z + y)
    w = (z*a + y*b)/2
    wy, wz = 1 - y*dress(y, mpf(0)), z*dress(z, mpf(0)) - 1          # w at z = 0 and at y = 0
    bz = (e*(w - wy)/z + e*wz/z)/2
    by = (e*wy/y + e*(w - wz)/y)/2
    return a - 2*(g*w + bz), b - 2*(g*w + by)


def cell3(t, k, e):
    if t in ('fff', 'ffS', 'ffV'):
        return {'f': mpf(1), 'S': gS, 'V': gV*dot(e[2], lin((1, k[0]), (-1, k[1]))) if t == 'ffV' else 0}[t[2]]
    if t == 'fVV':
        return 2*dot(field(k[1], e[1], k[0]), e[2])
    if t == 'SSV':
        return gV*dot(e[2], lin((1, k[0]), (-1, k[1])))
    if t == 'VVV':
        a, b, c = dot(e[0], k[1]), dot(e[1], k[2]), dot(e[2], k[0])  # Yang-Mills plus the string's F^3 term
        return 2*gV*(dot(e[0], e[1])*c + dot(e[1], e[2])*a + dot(e[2], e[0])*b + 2*a*b*c)
    return mpf(0)


def cell4(t, k, e):
    x, y = (dot(p, p) - 1 for p in (lin((1, k[0]), (1, k[1])), lin((1, k[1]), (1, k[2]))))
    X, Y = (lambda n: dress(x + n, y)), (lambda n: dress(y + n, x))
    if t == 'ffff':
        return X(0) + Y(0) + (1 + r - y)*h*X(1) + (1 + r - x)*h*Y(1)
    if t == 'Sfff':
        return gS*(X(0) + Y(0))
    if t == 'SfSf':
        return q*(X(0) + Y(0))
    if t == 'SSff':                                                  # x = (SS): V; y = (S phi): phi
        return q*Y(0) + h/2*dot(lin((1, k[0]), (-1, k[1])), lin((1, k[2]), (-1, k[3])))*X(1)
    if t == 'Vfff':                                                  # string
        kp, ep = [dot(k[0], p) for p in k], [dot(e[0], p) for p in k]
        return -4*gV*(kp[2]*ep[1] - kp[1]*ep[2])*gg(x, y, x + y + 1)
    if t == 'VSff':
        c = soft(x + 1, y)
        return gV*gS*(c[0]*dot(e[0], k[1]) + c[1]*dot(e[0], k[3]))
    if t == 'VfSf':
        c = soft(x, y)
        return gV*gS*(c[0]*dot(e[0], k[1]) + c[1]*dot(e[0], k[3]))
    F = lambda i, p: field(k[i], e[i], p)
    pp = dot(k[0], k[1])
    if t == 'VVff':
        M1 = pp*dot(e[0], e[1]) - dot(e[0], k[1])*dot(e[1], k[0])
        M2 = -dot(F(0, k[2]), F(1, k[2]))
        a, b = 2*gg(x, y + 1, x + y + 1), -4*gg(x + 1, y, x + y + 2)
        return (h*a + 2*q*(X(0) + Y(1)))*M1 + (h*b + 4*q*Y(1))*M2
    if t == 'VfVf':
        M1 = dot(k[0], k[2])*dot(e[0], e[2]) - dot(e[0], k[2])*dot(e[2], k[0])
        M2 = -dot(F(0, k[1]), F(2, k[1]))
        a, b = 2*gg(x + 1, y + 1, x + y + 2), -4*gg(x, y, x + y + 1)
        return (h*a + 2*q*(X(1) + Y(1)))*M1 + (h*b + 4*q*(X(1) + Y(1)))*M2
    raise KeyError(t)


THREE = ('fff', 'ffS', 'ffV', 'fVV', 'SSV', 'VVV', 'fSS', 'fSV', 'fVS', 'SVV', 'SSS')
FOUR = ('ffff', 'Sfff', 'SfSf', 'SSff', 'Vfff', 'VSff', 'VfSf', 'VVff', 'VfVf')


def cell(legs):
    """Amplitude of a cell, brought to a listed word by rotation, or by reversal with one sign per vector."""
    n = len(legs)
    if n == 5:
        while legs[0][0] == 'f' and any(l[0] != 'f' for l in legs):
            legs = legs[1:] + legs[:1]
        t = ''.join(l[0] for l in legs)
        Y = {c: dot(p, p) - 1 for c in chords(5) for p in [lin(*((1, legs[i][1]) for i in range(*c)))]}
        if t == 'Vffff':
            return dot(legs[0][2], lin(*((c, l[1]) for c, l in zip(vector5(Y), legs[1:]))))
        return lift(t, Y)
    for sign, word in ((1, legs), ((-1)**sum(l[0] == 'V' for l in legs), legs[::-1])):
        for i in range(n):
            w = word[i:] + word[:i]
            t = ''.join(l[0] for l in w)
            if t in (THREE if n == 3 else FOUR):
                return sign*(cell3 if n == 3 else cell4)(t, [l[1] for l in w], [l[2] for l in w])
    raise KeyError(''.join(l[0] for l in legs))


def chords(n):
    """Chord (i, j): the legs i, ..., j-1."""
    return [(i, j) for i in range(n) for j in range(i + 2, n) if (i, j) != (0, n - 1)]


def cross(a, b):
    (i, j), (k, l) = sorted((a, b))
    return i < k < j < l


def momenta(types, Y):
    """Explicit complex vectors with the given planar invariants; legs that are phi span the space."""
    n = len(types)

    def X(i, j):
        i, j = sorted((i % n, j % n))
        if i == j:
            return mpf(0)
        if (j - i) % n in (1, n - 1):
            return mpf(types[i if j == i + 1 else j] == 'f')
        return 1 + Y[i, j]
    G = lambda i, j: (X(i, j + 1) + X(i + 1, j) - X(i, j) - X(i + 1, j + 1))/2 if i != j else X(i, i + 1)
    base = [i for i in range(n) if types[i] == 'f'][-(n - 1):]
    A = {(i, j): G(*sorted((i, j))) for i in base for j in base}
    P, left = {i: [] for i in base}, list(base)
    while left:                                                      # G = L L^T with the largest pivot: two phi joining to a V are degenerate
        b = max(left, key=lambda i: abs(A[i, i]))
        root = mp.sqrt(A[b, b])
        for i in base:
            P[i].append(A[i, b]/root if i in left else mpf(0))
        left.remove(b)
        for i in left:
            for j in left:
                A[i, j] -= P[i][-1]*P[j][-1]
    if len(base) < n:
        rest = (set(range(n)) - set(base)).pop()
        P[rest] = [-sum(p[c] for p in P.values()) for c in range(len(base))]
    return [P[i] for i in range(n)]


def residue(types, cuts, Y):
    """Residue at Y_c = -level for every chord c in cuts (dict): cell amplitudes joined by sums over states.
    With an external V (leg 0): coefficients of eps.p_j, j = 1..n-1, last one 0."""
    n = len(types)
    P = momenta(types, {**Y, **{c: mpf(-m) for c, m in cuts.items()}})
    unit = [[mpf(i == j) for i in range(len(P[0]))] for j in range(len(P[0]))]

    def inside(lo, hi, state, eps):
        """The part of the polygon on legs lo..hi-1, with this state on its base: a scalar for f and S, a vector for V."""
        options, i = [], lo
        while i < hi:
            j = max((c[1] for c in cuts if c[0] == i and c[1] <= hi and c != (lo, hi)), default=i + 1)
            p = lin(*((1, P[x]) for x in range(i, j)))
            if j == i + 1:
                options.append([(1, (types[i], p, eps if types[i] == 'V' else None))])
            else:
                val = {s: inside(i, j, s, eps) for s in ('SV' if cuts[i, j] else 'f')}
                options.append([(1, (s, p, v)) if s == 'V' else (v, (s, p, None)) for s, v in val.items()])
            i = j
        back = lin(*((-1, P[x]) for x in range(lo, hi)))
        base = [[(state, back, u)] for u in unit] if state == 'V' else [[(state, back, None)] if state else []]
        out = [sum(mp.fprod(c[0] for c in w)*cell([c[1] for c in w] + b)
                   for w in product(*options) if all(c[0] != 0 for c in w)) for b in base]
        return out if state == 'V' else out[0]
    if types[0] != 'V':
        return inside(0, n, None, None)
    A = matrix([[P[j][i] for j in range(1, n)] for i in range(n - 1)])
    c = lu_solve(A, matrix([inside(0, n, None, u) for u in unit]))
    return [c[j] - c[n-2] for j in range(n - 1)]


def lift(types, Y):
    """Inclusion-exclusion over the sets of compatible chords, levels 0 and 1; values as in residue."""
    ch, terms = chords(len(types)), []
    I = {(c, m): dress(Y[c] + m, sum(Y[d] for d in ch if cross(c, d))) for c in ch for m in (0, 1)}
    for size in range(1, len(types) - 2):
        for S in combinations(ch, size):
            if any(cross(a, b) for a, b in combinations(S, 2)):
                continue
            for lev in product((0, 1), repeat=size):
                w = (-1)**(size + 1)*mp.fprod(I[c, m] for c, m in zip(S, lev))
                if abs(w) > mpf(10)**-60:
                    terms.append((w, residue(types, dict(zip(S, lev)), Y)))
    return lin(*terms) if types[0] == 'V' else sum(w*v for w, v in terms)


def ring(f, n=6, rad=mpf('.01')):
    """f(0) for f regular at 0 with singular terms."""
    return sum(f(rad*expjpi(mpf(2*i + 1)/n)) for i in range(n))/n


def vector5(Y):
    """Gauge-repaired coefficients of A(V phi^4), as in lift5, symmetrised in the order of the two last quotients."""
    a1, x12, x23, x34, a4 = (0, 2), (1, 3), (2, 4), (0, 3), (1, 4)   # chords V1, 12, 23, 34, 4V
    c = lift('Vffff', Y)
    v, u, d, mid = Y[a1], Y[a4], Y[x12] - Y[x34], (Y[x12] + Y[x34])/2
    kp = lambda Z: (Z[a1]/2, (Z[x34] - Z[x12] - Z[a1])/2, (Z[x12] - Z[x34] - Z[a4])/2, Z[a4]/2)

    def W(u, v, d):
        Z = {a1: v, a4: u, x12: mid + d/2, x34: mid - d/2, x23: Y[x23]}
        return dot(lift('Vffff', Z), kp(Z))
    e, g = gate(u + v)
    w = dot(c, kp(Y))
    b1 = b4 = g*w
    bd = 0
    if abs(e) > mpf(10)**-40:
        w0 = W(u, v, mpf(0))
        bd = e*(w - w0)/d
        u0, v0 = ring(lambda t: W(t, v, mpf(0))), ring(lambda t: W(u, t, mpf(0)))
        b4 += e*((w0 - u0)/u + v0/u)/2
        b1 += e*((w0 - v0)/v + u0/v)/2
    return [c[0] - 2*b1 + bd, c[1] + bd, c[2] - bd, c[3] - 2*b4 - bd]


def draw(R, n):
    return {c: mpf(R.uniform(.1, .9)) for c in chords(n)}


def contour(f, a, m, Y):
    """Residue of f at Y_a = -m: four points on a circle, two of them by complex conjugation (all other Y are real)."""
    pts = [mpf('.005')*expjpi(mpf(2*i + 1)/4) for i in range(2)]
    vals = [f({**Y, a: -m + z}) for z in pts]
    part = lambda v: sum(mp.re(z*x) for z, x in zip(pts, v))/2
    return [part(v) for v in zip(*vals)] if isinstance(vals[0], list) else part(vals)


def gap(a, b):
    a, b = (x if isinstance(x, list) else [x] for x in (a, b))
    return float(max(abs(x - y) for x, y in zip(a, b))/(1 + max(map(abs, b))))


def consistency(types, first=None, seed=1):
    """Every residue on a set S of chords has, on each further compatible chord and level, the residue on S + chord."""
    n, R, worst = len(types), random.Random(seed), {}
    ch = chords(n)
    for size in range(1, n - 3):
        for S in combinations(ch, size):
            if first and S[0] != first or any(cross(a, b) for a, b in combinations(S, 2)):
                continue
            for lev in product((0, 1), repeat=size):
                cuts, Y = dict(zip(S, lev)), draw(R, n)
                for a in ch:
                    if a not in S and not any(cross(a, b) for b in S):
                        for m in (0, 1):
                            d = gap(contour(lambda Z: residue(types, cuts, Z), a, m, Y), residue(types, {**cuts, a: m}, Y))
                            if d > 1e-8:
                                print('  MISMATCH', types, cuts, a, m, d)
                            worst[size] = max(worst.get(size, 0), d)
    print(types, first or '', 'chords cut -> worst mismatch on one more chord:', worst)


def direct(a, seed=2):
    """The lifted A_6 itself: residues at levels 0 and 1 on chord a, and its value after a rotation and a reflection."""
    R = random.Random(seed)
    Y = draw(R, 6)
    d = max(gap(contour(lambda Z: lift('ffffff', Z), a, m, Y), residue('ffffff', {a: m}, Y)) for m in (0, 1))
    move = lambda g: {c: Y[tuple(sorted((g(c[0]) % 6, g(c[1]) % 6)))] for c in Y}
    A = lift('ffffff', Y)
    print(a, 'residues of A_6:', d, ' rotation, reflection:', gap(lift('ffffff', move(lambda i: i + 1)), A), gap(lift('ffffff', move(lambda i: -i)), A))


def regge(a, seed, top, trials=3):
    """Worst exponent + Re Y_a of A_6 in channel a, read off between 10^(top-1) and 10^top."""
    R, worst = random.Random(seed), -9
    for _ in range(trials):
        Y0 = draw(R, 6)
        eta = {b: mpf(R.uniform(.5, 2)) for b in Y0 if cross(a, b)}
        lo, hi = (abs(lift('ffffff', {**Y0, **{b: eta[b]*mpf(10)**e for b in eta}})) for e in (top - 1, top))
        worst = max(worst, float(log(hi/lo)/log(10) + Y0[a]))
    print(a, f'seed {seed}, lambda = 1e{top}: worst exponent + Re Y_a = {worst:.3f}')


if __name__ == '__main__':
    part, *arg = sys.argv[1:]
    chord = tuple(map(int, arg[0])) if arg else None
    if part == 'low':
        for t in ('fffff', 'Sffff', 'Vffff'):
            consistency(t)
    elif part == 'six':
        consistency('ffffff', chord)
    elif part == 'direct':
        direct(chord)
    else:
        regge(chord, int(arg[1]), int(arg[2]))
