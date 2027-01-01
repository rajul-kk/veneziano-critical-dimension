"""Lift of all poles of A(A phi^4), levels 0 to 2, with gauge repair (Theorem 20): python lift5.py poles four|<chord>, or regge repaired|bare <chord> <seed> <log10 of lambda>

Notation of softblock.py. A vector-valued function is a list (c1, c2, c3, c4), meaning eps.(c1 p1 + ... + c4 p4), modulo a common shift.
"""
import random
import sys
from functools import lru_cache
from mpmath import exp, expjpi, factorial, hyp1f1, log, mp, mpc, mpf
from softblock import CH, CROSS, P, kp

mp.dps = 30
CUT, TOP, r = mpf(2)/3, 2, mpf(1)                                    # dressing cut-off, highest level, family parameter
h = 1/(1 + r)
PAIRS = (('A1', '34'), ('A1', '23'), ('4A', '12'), ('4A', '23'), ('12', '34'))
MIRROR = {'A1': '4A', '4A': 'A1', '12': '34', '34': '12', '23': '23'}


def power(y, lam):
    """int_0^CUT x^(y-1) e^(-x lam) dx, continued in y."""
    if mp.im(y) == 0 == mp.im(lam) and mp.re(y) > 0 and mp.re(lam) > 0 and max(mp.re(y), mp.re(lam)) > 50:
        return P(mp.re(y), mp.re(lam))
    return CUT**y/y*hyp1f1(y, y + 1, -CUT*lam)


@lru_cache(None)
def dress(y, lam):
    """Pole 1/y, next pole at y = -3, ~ lam^-y for large lam: the damping e^-t (1 + t + t^2/2) is flat to order t^3."""
    return sum(lam**i/factorial(i)*power(y + i, lam) for i in range(TOP + 1))


def gate(s):
    """(e, g): e = s int_0^CUT x^(s-1) dx = CUT^s, g = (1 - e)/s, both entire."""
    e = CUT**s
    return e, ((1 - e)/s if abs(s) > 1e-12 else -log(CUT))


def rho(m, y):
    """Residue of Delta = A_4 - h K_4 at level m."""
    a = b = mpf(1)
    for i in range(m):
        a *= (1 - y + r + i)/(1 + r + i)
        b *= (1 - y + i)/(1 + i)
    return a - h*b


def add(*terms):
    """Sum of scalar times vector."""
    return [sum(x*v[j] for x, v in terms) for j in range(4)]


def field(a, b, k):
    """a F b = (k.a)(eps.b) - (eps.a)(k.b) for momenta a, b given by their components along p1..p4."""
    ka, kb = (sum(x*y for x, y in zip(v, k)) for v in (a, b))
    return [ka*y - kb*x for x, y in zip(a, b)]


p1, p2, p3, p4 = ([mpf(i == j) for i in range(4)] for j in range(4))
P12, K34, K23 = add((1, p1), (1, p2)), add((.5, p3), (-.5, p4)), add((.5, p2), (-.5, p3))


def falling(m, y):
    """Residue of G(x)G(y)/G(x+y+1) at x = -m."""
    out = mpf(-1)**m/factorial(m)
    for i in range(1, m):
        out *= y - i
    return out


def flip(Y):
    return {MIRROR[a]: v for a, v in Y.items()}


def double(a, m, b, n, Y, k=None):
    """Double residue at Y_a = -m, Y_b = -n. Fixed by the family amplitude if a level is 0 or a = 12, b = 34; otherwise test data within the spin bounds.
    k: the products k.p_j, if not those of the double pole."""
    if (a, b) not in PAIRS:
        return double(b, n, a, m, Y)
    if a == '4A':
        return [-x for x in double('A1', m, MIRROR[b], n, flip(Y))[::-1]]
    Y = {**Y, a: mpf(-m), b: mpf(-n)}
    k = k or kp(Y)
    if a == '12':
        if m == n:
            return add((2*rho(m, Y['23']), P12))
        if m == 0:
            return add((-4*(1 - h)*falling(n, Y['4A']), field(P12, p3, k)))
        if n == 0:
            return [-x for x in double(a, n, b, m, flip(Y))[::-1]]
        return [mpf(0)]*4
    if m == 0:
        return add((2*rho(n, Y['23' if b == '34' else '34']), p1))
    if b == '34' and n == 0:
        return add((-4*(1 - h)*falling(m, Y['12']), field(p1, p2, k)))
    if b == '23' and n == 0:
        return add((-4*(1 - h)*falling(m, Y['4A']), field(p1, add((1, p2), (1, p3)), k)))
    x, z, w = (Y['12'], Y['4A'], Y['23']) if b == '34' else (Y['4A'], Y['12'], Y['34'])
    left, right = 1 + (m - 1)*x/3, 1 + (n - 1)*w/4                   # z crosses both chords: one power of each spin
    both = left*right + (m - 1)*(n - 1)*z/7
    if b == '34':
        return add((both, field(p1, K34, k)), (left*mpf(3)/7, field(p1, p2, k)))
    return add((both, field(p1, K23, k)), (left*mpf(2)/5, field(p1, p4, k)))


def dot(c, k):
    return sum(x*y for x, y in zip(c, k))


def ring(f, n=6, rad=mpf('.01')):
    """f(0) of a function regular at 0 whose terms are not: mean over a circle, small against 1/log(lambda)."""
    return sum(f(rad*expjpi(mpf(2*i + 1)/n)) for i in range(n))/n


def quotient(f, x):
    """(f(x) - f(0))/x."""
    return (f(x) - ring(f))/x


def single(a, m, Y):
    """Residue at Y_a = -m as a function of the other four variables: gauge invariant, poles in the two chords that do not cross a."""
    if a in ('4A', '34'):
        return [-x for x in single(MIRROR[a], m, flip(Y))[::-1]]
    Y = {**Y, a: mpf(-m)}

    def raw(Y):
        k = kp(Y) if a == 'A1' else None                             # keeps p1 F p_j gauge invariant off the second pole
        b, c = [x for x in CH if x != a and x not in CROSS[a]]
        return add(*((dress(Y[x] + n, Y[y]), double(a, m, x, n, Y, k)) for x, y in ((b, c), (c, b)) for n in range(TOP + 1)))
    if a == 'A1':
        return raw(Y)                                                # sums of p1 F p_j; at level 0 eps.p1 times the scalar amplitude
    if a == '12':
        u, d = Y['4A'], -m - Y['34']                                 # k.p4 = -u/2, k.(p1+p2) = d/2, q = k.(p1-p2)/2
        q = -Y['A1']/2 - d/4
        Pp3 = lambda u: (-u - 1 - m)/2
        qq = (1 - Pp3(u) - 2*q - Y['23'])/2

        def W(q, u, d):
            Z = {'12': mpf(-m), '4A': u, '34': -m - d, 'A1': -2*q - d/2, '23': 1 - Pp3(u) - 2*qq - 2*q}
            return dot(raw(Z), kp(Z))
        e, g = gate(u - d)
        w = W(q, u, d)
        b4, b12, bq = g*w, -g*w, 0
        if abs(e) > 1e-30:
            bq = e*(w - W(0, u, d))/q
            b4 += e*quotient(lambda t: W(0, t, d), u)
            b12 += e*ring(lambda t: W(0, t, d))/d
        return add((1, raw(Y)), (2*b4, p4), (-2*b12, P12), (-bq/2, p1), (bq/2, p2))
    u, v, d = Y['4A'], Y['A1'], Y['12'] - Y['34']                    # a = 23: q = k.(p2-p3)/2, 12 = 34 at u = v = q = 0
    q = d/2 + (v - u)/4
    Pp4 = lambda v: (-v - 1 - m)/2
    qq = (Y['34'] - 1 + Pp4(v))/2

    def W(q, u, v):
        y34 = 1 - Pp4(v) + 2*qq
        Z = {'23': mpf(-m), '4A': u, 'A1': v, '34': y34, '12': y34 + 2*q - (v - u)/2}
        return dot(raw(Z), kp(Z))
    e, g = gate(u + v)
    w = W(q, u, v)
    b4 = b1 = g*w
    bq = 0
    if abs(e) > 1e-30:
        bq = e*(w - W(0, u, v))/q
        b4 += e*quotient(lambda t: W(0, t, v), u)
        b1 += e*ring(lambda t: W(0, t, v))/v
    return add((1, raw(Y)), (2*b4, p4), (2*b1, p1), (-bq/2, p2), (bq/2, p3))


def lifted(Y):
    """Inclusion-exclusion over compatible chords: right residues at every pole, not yet gauge invariant."""
    I = {(a, m): dress(Y[a] + m, sum(Y[b] for b in CROSS[a])) for a in CH for m in range(TOP + 1)}
    small = lambda x: abs(x) < mpf(10)**-200
    return add(*((I[a, m], single(a, m, Y)) for a in CH for m in range(TOP + 1) if not small(I[a, m])),
               *((-I[a, m]*I[b, n], double(a, m, b, n, Y)) for a, b in PAIRS for m in range(TOP + 1) for n in range(TOP + 1)))


def amplitude(Y, repair=True):
    """The lifted function minus an entire vector that carries its Ward defect W = k.A."""
    c = lifted(Y)
    if not repair:
        return c
    u, v, d, mid = Y['4A'], Y['A1'], Y['12'] - Y['34'], (Y['12'] + Y['34'])/2

    def W(u, v, d):
        Z = {'4A': u, 'A1': v, '23': Y['23'], '12': mid + d/2, '34': mid - d/2}
        return dot(lifted(Z), kp(Z))
    e, g = gate(u + v)
    w = dot(c, kp(Y))
    b4 = b1 = g*w
    bd = 0
    if abs(e) > 1e-30:
        w0 = W(u, v, mpf(0))
        bd = e*(w - w0)/d
        at0 = ring(lambda t: W(t, v, mpf(0)))
        b4 += e*(w0 - at0)/u
        b1 += e*at0/v
    return add((1, c), (2*b4, p4), (2*b1, p1), (-bd, p1), (-bd, p2), (bd, p3), (bd, p4))


def canon(c):
    return [c[j] - c[2] for j in (0, 1, 3)]


def size(c):
    return max(abs(x) for x in canon(c))


def poles(part, seed=2):
    """Gauge invariance, all residues, the double residues inside them, and the polynomial degree in the exchanged relative momentum."""
    R = random.Random(seed)
    rnd = lambda: {a: mpf(R.uniform(.1, .9)) for a in CH}
    gap = lambda a, b: float(size(add((1, a), (-1, b)))/size(b))
    ward = lambda c, Y: float(abs(dot(c, kp(Y)))/(size(c)*max(map(abs, kp(Y)))))

    def residue(f, a, m, Y, n=6, rad=mpf('.013')):
        pts = [rad*expjpi(mpf(2*i + 1)/n) for i in range(n)]
        return add(*((z/n, f({**Y, a: -m + z})) for z in pts))
    out = {}
    note = lambda key, v: out.update({key: max(out.get(key, 0), float(v))})
    if part == 'four':
        for a, b in PAIRS:
            for m in range(TOP + 1):
                for n in range(TOP + 1):
                    Y = {**rnd(), a: mpf(-m), b: mpf(-n)}
                    note('ward of the data', abs(dot(double(a, m, b, n, Y), kp(Y))))
        for a in CH:
            for m in range(TOP + 1):
                Y = {**rnd(), a: mpf(-m)}
                c = single(a, m, Y)
                note('ward 4pt', ward(c, Y))
                for b in CH:
                    if b != a and b not in CROSS[a]:
                        for n in range(TOP + 1):
                            got, want = residue(lambda Z: single(a, m, Z), b, n, Y), double(a, m, b, n, Y)
                            note('double residue', size(add((1, got), (-1, want)))/(1 + size(want)))
                if a in ('12', '23'):                                # order m+1 differences along the crossing variables
                    step = {x: mpf(R.uniform(-1, 1)) for x in CROSS[a]}
                    D = add(*(((-1)**i*mp.binomial(m + 1, i), single(a, m, {**Y, **{x: Y[x] + i*step[x] for x in step}})) for i in range(m + 2)))
                    note('spin above the level', size(D)/size(c))
    else:
        Y = rnd()
        note('ward 5pt', ward(amplitude(Y), Y))
        for m in range(TOP + 1):
            note('residue', gap(residue(amplitude, part, m, Y), single(part, m, Y)))
    print(part, 'largest relative errors:', {k: f'{float(v):.0e}' for k, v in out.items()})


def regge(repair, a, seed, top, trials=4):
    """Worst (exponent + Re Y_a) of the canonical coefficients in channel a."""
    R, worst = random.Random(seed), -9
    for _ in range(trials):
        Y0 = {b: mpf(R.uniform(.05, .95)) for b in CH}
        eta = {b: mpf(R.uniform(.5, 2)) for b in CROSS[a]}
        lo, hi = (size(amplitude({**Y0, **{b: eta[b]*lam for b in eta}}, repair)) for lam in (mpf(10)**(top - 1), mpf(10)**top))
        worst = max(worst, float(log(hi/lo)/log(10) + Y0[a]))
    print(a, 'repaired' if repair else 'bare', 'worst exponent + Re Y_a:', round(worst, 3))


if __name__ == '__main__':
    if sys.argv[1] == 'poles':
        poles(sys.argv[2])
    else:
        regge(sys.argv[2] == 'repaired', sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))
