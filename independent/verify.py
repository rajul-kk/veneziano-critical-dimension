"""Second verifier of both theorems, sharing no code with the other scripts. usage: verify.py family [procs] [i0 i1] | veneziano [i0 i1] | scalars | lines | truth | control

Unknowns: j, X, Y >= 0; m^2 = m0+(m1-m0)v; G = g^2. T(k=2P+e, j) = sum_u G^u/(2u+e)! h_(P-u) has the sign of coefficient (j+k, j).
P < q: h_p from the explicit series of (z/sinh z)^c and 0F1, no recurrence. P >= q: recurrence for h_p.
Sign on a box: substitute v = a/(1+a), G = (G0+G1 b)/(1+b), clear denominators, look at all coefficients.
"""
import random
import sys
from fractions import Fraction as Fr
from math import comb, factorial
from multiprocessing import Pool
from flint import fmpq, fmpq_mat, fmpq_mpoly_ctx, Ordering

LOW, QTOP = 12, 13
ring = fmpq_mpoly_ctx.get(["j", "X", "Y", "v", "G"], Ordering.degrevlex)
j_, X_, Y_, v_, G_ = ring.gens()
one, nil = ring.constant(1), ring.constant(0)
fq = lambda x: fmpq(Fr(x).numerator, Fr(x).denominator)

def log_series(n):
    """l_i with log(z/sinh z) = sum_i l_i z^(2i)."""
    s = [Fr(1, factorial(2*i + 1)) for i in range(n + 1)]
    lg = [Fr(0)]*(n + 1)
    for i in range(1, n + 1):
        lg[i] = s[i] - sum((m*lg[m]*s[i - m] for m in range(1, i)), Fr(0))/i
    return [fq(-x) for x in lg]

LOGS = log_series(QTOP + 1)

def signs(p, G0, G1):
    """{(j,X,Y) exponents: matrix of coefficients in (a,b)} of p on the box."""
    d = p.to_dict()
    if not d:
        return {}
    nv, ng = max(e[3] for e in d), max(e[4] for e in d)
    A = fmpq_mat(nv + 1, nv + 1, [comb(nv - i, r - i) if r >= i else 0 for r in range(nv + 1) for i in range(nv + 1)])
    B = []
    for k in range(ng + 1):  # (G0+G1 b)^k (1+b)^(ng-k)
        B += [sum((comb(k, x)*G1**x*G0**(k - x)*comb(ng - k, r - x) for x in range(max(0, r - ng + k), min(k, r) + 1)), fmpq(0)) for r in range(ng + 1)]
    B, rows = fmpq_mat(ng + 1, ng + 1, B), {}
    for e, c in d.items():
        rows.setdefault(e[:3], {})[e[3], e[4]] = c
    return {k: (A*fmpq_mat(nv + 1, ng + 1, [t.get((r, s), 0) for r in range(nv + 1) for s in range(ng + 1)])*B).entries() for k, t in rows.items()}

def nonneg(p, G0, G1):
    return all(x >= 0 for t in signs(p, G0, G1).values() for x in t)

def fixed_k(k, mu, d, j=j_):
    """T(k, j) times the positive factor prod_(i<P) (j+d/2+i), from the explicit series."""
    P, e, c, kap = k//2, k % 2, j + k + 1, j + k - 3*mu
    b = [one]
    for i in range(1, P + 1):
        b.append(c*sum((b[i - m]*LOGS[m]*m for m in range(1, i + 1)), nil)*fmpq(1, i))
    tail = [one]*(P + 1)
    for i in reversed(range(P)):
        tail[i] = tail[i + 1]*(j + d*fmpq(1, 2) + i)
    out, power = nil, one
    for l in range(P + 1):
        out += power*tail[l]*sum((G_**u*b[P - u - l]*fmpq(1, factorial(2*u + e)) for u in range(P - l + 1)), nil)
        power *= kap*kap*fmpq(1, 4*(l + 1))
    return out

def weight(p, r, c, kap, w):
    """Factor of 2^(2r-1)/(2r)! h_(p+1-r) in 2p(2p-1+w) h_p, from the Bessel equation times sinh^2 z."""
    m = p + 1 - r
    return ((kap - c)*(kap + c)*r*(2*r - 1)*fmpq(1, 2) - c*c - c + 2*c*c*r - c*w*(r - 1)
            - 2*m*(2*m - 1) - 4*c*m*(r - 1) - 2*m*w)

def inner(q, e, mu, d):
    """Weights for p <= P-q: r = 2+X, m = Y, P-q-p = G (G only borrowed as a slack >= 0)."""
    r, p = X_ + 2, X_ + Y_ + 1
    n = j_ + 2*(p + q + G_) + e
    return weight(p, r, n + 1, n - 3*mu, 2*j_ + d - 1)

def inner_ok(q, e, mu, d):
    """Nonnegative for all slacks and v in [0,1]."""
    rows = {}
    for x, c in inner(q, e, mu, d).to_dict().items():
        rows.setdefault((x[0], x[1], x[2], x[4]), {})[x[3]] = c
    for t in rows.values():
        n = max(t)
        if any(sum((comb(n - i, r - i)*c for i, c in t.items() if i <= r), fmpq(0)) < 0 for r in range(n + 1)):
            return False
    return True

def edge(q, e, mu, d, G=G_):
    """E_R times a positive factor, R = q+X, P = R+Y: coefficient of h_(P-R) after eliminating h_P..h_(P-q+1)."""
    R, P = X_ + q, X_ + Y_ + q
    n, w = j_ + 2*P + e, 2*j_ + d - 1
    c, kap = n + 1, n - 3*mu
    den = [2*(P - u)*(2*(P - u) - 1 + w) for u in range(q)]
    pend = [G**a*fmpq(1, factorial(2*a + e)) for a in range(q)]  # numerators over den[0]..den[u-1]
    total = nil
    for u in range(q):
        ratio = one*fmpq(1, 4**u)
        for i in range(2*u):
            ratio *= 2*R + 2 - i
        f = pend[u]
        total = total*den[u] + f*weight(P - u, R - u + 1, c, kap, w)*ratio
        for a in range(u + 1, q):
            r = a - u + 1
            pend[a] = pend[a]*den[u] + f*weight(P - u, one*r, c, kap, w)*fmpq(2**(2*r - 1), factorial(2*r))
    return total

def coefs(n, m2, g, D):
    """Coefficients (n,0..n) by expanding the product residue with x C_j = ((j+1)C_(j+1)+(j+2a-1)C_(j-1))/(2(j+a)); D > 3."""
    a, k, p = (D - 3)/2, n - 3*m2, [1]
    for i in range(1, n + 1):
        s = g/2 + i - type(g)(n + 1)/2
        p = [s*x + k/2*y for x, y in zip(p + [0], [0] + p)]
    out = [0]
    for t in reversed(p):
        new = [t] + [0]*len(out)
        for i, y in enumerate(out):
            new[i + 1] += y*(i + 1)/(2*(i + a))
            if i:
                new[i - 1] += y*(i + 2*a - 1)/(2*(i + a))
        out = new
    return out[:n + 1]

def d_float(m2, g):
    """Float estimate of D_c from levels <= LOW and the coefficients (k, j) negative just above it."""
    lo, hi, bad = 3.0001, 90.0, []
    for _ in range(26):
        D = (lo + hi)/2
        neg = [(n - j, j) for n in range(1, LOW + 1) for j, c in enumerate(coefs(n, m2, g, D)) if c < -1e-13]
        lo, hi, bad = (lo, D, neg) if neg else (D, hi, bad)
    return hi, bad

def low_set(q, mu, d, G0, G1, first):
    """(k, j), level >= first, k < 2q, not certified >= 0 on the box; None if no j-threshold found."""
    left = []
    for k in range(2*q):
        start = max(0, first - k)
        p, shift = fixed_k(k, mu, d), start
        while not nonneg(p.compose(j_ + shift, X_, Y_, v_, G_), G0, G1):
            shift += 1 + shift//2
            if shift > 400:
                return None
        left += [(k, i) for i in range(start, shift) if not nonneg(p.compose(one*i, X_, Y_, v_, G_), G0, G1)]
    return left

def negative_somewhere(cands, mu, d, G0, G1):
    """A coefficient (k, j) certified < 0 on the whole box."""
    for k, i in cands:
        if k % 2 and G0 == 0:
            continue
        t = signs(fixed_k(k, mu, d, one*i), G0, G1).get((0, 0, 0))
        if t and max(t) < 0:
            return k, i

def solve_box(m0, m1, g0, g1, extra=0):
    """'ok', 'below3' or the step that failed."""
    mu, G0, G1 = one*m0 + (m1 - m0)*v_, g0*g0, g1*g1
    ends = [d_float(float(m), float(g)) for m in (m0, m1) for g in (g0, g1)]
    cands = list(dict.fromkeys(c for _, b in ends for c in b))
    if negative_somewhere(cands, mu, 2*one, G0, G1):
        return "below3", 0
    A, B = max(ends[0][0], ends[1][0]) - 1, max(ends[2][0], ends[3][0]) - 1
    for pad in (0.03, 0.12, 0.3):
        a, b = (fmpq(int((z + pad)*500) + 1, 500) + extra for z in (A, B))
        d = one*a + (b - a)*v_
        if negative_somewhere(cands, mu, d, G0, G1):
            break
    else:
        return "sharp", 0
    top = 0
    for e in (0, 1):
        mid = [m0*fmpq(1, 2) + m1*fmpq(1, 2), (a + b)/2, ((g0 + g1)/2)**2]
        for q in range(2, QTOP):
            if (inner_ok(q, e, one*mid[0], one*mid[1]) and all(c >= 0 for c in edge(q, e, one*mid[0], one*mid[1], one*mid[2]).coeffs())
                    and inner_ok(q, e, mu, d) and nonneg(edge(q, e, mu, d), G0, G1)):
                break
        else:
            return "edge", 0
        top = max(top, q)
    left = low_set(top, mu, d, G0, G1, LOW + 1)
    return ("ok", top) if left == [] else ("fixed-k", 0)

def cell(i):
    """Cell i of a 16 x 33 grid in (m^2, g), split where needed. Returns (i, boxes, below3, failures, width)."""
    a, b = divmod(i, 33)
    todo, n, n3, bad, width = [(fmpq(a - 12, 12), fmpq(a - 11, 12), fmpq(2*b, 33), fmpq(2*b + 2, 33), 0)], 0, 0, [], 0
    while todo:
        m0, m1, g0, g1, depth = todo.pop()
        r, w = solve_box(m0, m1, g0, g1)
        width = max(width, w)
        if r in ("ok", "below3"):
            n, n3 = n + 1, n3 + (r == "below3")
        elif depth == 9:
            bad.append((str(m0), str(m1), str(g0), str(g1), r))
        elif depth % 2:
            h = (m0 + m1)/2
            todo += [(m0, h, g0, g1, depth + 1), (h, m1, g0, g1, depth + 1)]
        else:
            h = (g0 + g1)/2
            todo += [(m0, m1, g0, h, depth + 1), (m0, m1, h, g1, depth + 1)]
    return i, n, n3, bad, width

def on_curve(k, i, mu, d, g):
    """T(k, i) as a polynomial in v along a curve g(v), d(v)."""
    return fixed_k(k, mu, d, one*i).compose(j_, X_, Y_, v_, g*g)

def low_levels(d_of, g_of, m0, m1, depth=0, maxdepth=7):
    """(k, j) of level 1..LOW not certified >= 0 for m^2 in [m0, m1] along a curve."""
    mu = one*m0 + (m1 - m0)*v_
    g, d = g_of(mu), d_of(mu)
    bad = {(k, i) for k in range(LOW + 1) for i in range(LOW + 1 - k) if k + i and not (k % 2 and g == nil)
           and not nonneg(on_curve(k, i, mu, d, g), fmpq(0), fmpq(0))}
    if not bad or depth == maxdepth:
        return bad
    h = (m0 + m1)/2
    return low_levels(d_of, g_of, m0, h, depth + 1, maxdepth) | low_levels(d_of, g_of, h, m1, depth + 1, maxdepth)

def dc_formula(m2):
    """min(D2, D3, D4, D5) as in README, floats."""
    b, out = (1 + m2)/2, [1 + 27*(1 - m2)/(3 + m2)]
    A = lambda n: (n + 3)/2 - 3*b
    def root(x, y, z):  # smaller root of x d(d+2) + y (d+2) + z = 0
        s = (2*x + y)**2 - 4*x*(2*y + z)
        return 1 + (-(2*x + y) - s**.5)/(2*x) if s >= 0 else 1e9
    if m2 < 0:
        out += [1 + (2 - 3*m2)**2/(-m2*(2 + m2)), root((b*b - .25)*(b*b - 2.25), (6*b*b - 2.5)*A(4)**2, 3*A(4)**4)]
    return min(out + [root((1 - b*b)*(4 - b*b), (10*b*b - 15)*A(5)**2, 15*A(5)**4)])

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "family":
        cells = range(*map(int, sys.argv[3:5])) if len(sys.argv) > 4 else range(16*33)
        res = []
        with Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 2, maxtasksperchild=8) as pool:
            for r in pool.imap_unordered(cell, cells):
                res.append(r)
                print(*r, flush=True)
        print(f"{len(res)}/{len(cells)} cells, {sum(r[1] for r in res)} boxes ({sum(r[2] for r in res)} below D=3), "
              f"failed {[b for r in res for b in r[3]]}, widest {max(r[4] for r in res)}")
    elif mode == "truth":  # every polynomial used, against the product residue
        random.seed(11)
        ev = lambda p, j=0, X=0, Y=0, v=0, G=0: Fr(str(p.compose(*(one*fq(x) for x in (j, X, Y, v, G))).to_dict().get((0,)*5, 0)))
        for _ in range(250):
            m2, g, D = Fr(random.randint(-60, 20), 60), Fr(random.randint(1, 80), 40), Fr(random.randint(13, 200), 4)
            q, e, j, P = random.randint(1, 5), random.randint(0, 1), random.randint(0, 9), random.randint(1, 9)
            P, mu, d = max(P, q), one*fq(m2), one*fq(D - 1)
            n, w = j + 2*P + e, 2*j + D - 2
            # h_p at level n from the explicit series
            b = [Fr(1)]
            for i in range(1, P + 1):
                b.append(Fr(n + 1, i)*sum(b[i - m]*m*Fr(str(LOGS[m])) for m in range(1, i + 1)))
            def F01(l):
                x = Fr(1)
                for i in range(l):
                    x *= ((n - 3*m2)**2/4)/((i + 1)*(j + (D - 1)/2 + i))
                return x
            h = [sum(b[p - l]*F01(l) for l in range(p + 1)) for p in range(P + 1)]
            T = sum(g**(2*u)/factorial(2*u + e)*h[P - u] for u in range(P + 1))
            # (1) the definition: coefficient (n,j) = n! 2^(-k) kappa^j / prod_(i<j)(2 (a+i)) ... * g^e T
            a = (D - 3)/2
            norm = Fr(factorial(n), 2**(n - j))*((n - 3*m2)/2)**j
            for i in range(j):
                norm /= a + i
            assert coefs(n, m2, g, D)[j] == norm/2**j*g**e*T, "definition"
            # (2) fixed_k
            x = T
            for i in range(P):
                x *= j + (D - 1)/2 + i
            assert ev(fixed_k(2*P + e, mu, d), j=j, G=g*g) == x, "fixed_k"
            # (3) elimination: T = sum_(R>=q) (E_R + G_R) h_(P-R)
            clear, s = Fr(1), Fr(0)
            for u in range(q):
                clear *= 2*(P - u)*(2*(P - u) - 1 + w)
            E = edge(q, e, mu, d)
            for R in range(q, P + 1):
                s += (ev(E, j=j, X=R - q, Y=P - R, G=g*g)*Fr(2**(2*R + 1), factorial(2*R + 2))/clear + g**(2*R)/factorial(2*R + e))*h[P - R]
            assert s == T, "edge"
            # (4) inner weights reproduce the recurrence at p <= P-q
            for p in range(1, P - q + 1):
                I = inner(q, e, mu, d)
                assert 2*p*(2*p - 1 + w)*h[p] == sum(ev(I, j=j, X=r - 2, Y=p + 1 - r, G=P - q - p)*Fr(2**(2*r - 1), factorial(2*r))*h[p + 1 - r] for r in range(2, p + 2)), "inner"
        print("truth: 250 exact points, all four identities hold")
    elif mode == "lines":  # part 3 for levels <= LOW; the family run gives the rest
        third = fmpq(1, 3)
        print("g=0, uncertified:", low_levels(lambda m: (2 - 3*m)*(2 - 3*m), lambda m: nil, fmpq(-1), third))
        print("g=1, uncertified:", low_levels(lambda m: 9*(1 - m)*(1 - m), lambda m: one, fmpq(-2, 3), third))
        p = on_curve(5, 0, v_, 9*(1 - v_)*(1 - v_), one)
        print("(5,0) on g=1:", p.factor())
        for n, g, curve in ((2, nil, lambda m: (2 - 3*m)*(2 - 3*m)), (3, one, lambda m: 9*(1 - m)*(1 - m))):
            q = fixed_k(n, v_, Y_, nil).compose(j_, X_, Y_, v_, g*g)  # Y stands for d
            print(f"({n},0), Y=d:", q.factor())
    elif mode == "veneziano":  # Theorem 1 for levels <= LOW; the family run gives the rest
        free, low = set(), 0
        for i in range(*(map(int, sys.argv[2:4]) if len(sys.argv) > 3 else (0, 400))):
            m0, m1 = fmpq(i - 300, 300), fmpq(i - 299, 300)
            d0, d1 = (fmpq(int((dc_formula(float(m)) - 1)*10**4) + 2, 10**4) for m in (m0, m1))
            curve = lambda m: d0 + (d1 - d0)*(m - m0)/(m1 - m0)
            # a chord may dip below a concave stretch of D_c: lift it until it clears the formula at 20 interior points
            lift = max(0, max(dc_formula(float(m0 + (m1 - m0)*fmpq(x, 20))) - 1 - float(curve(m0 + (m1 - m0)*fmpq(x, 20))) for x in range(21)))
            up = fmpq(int(lift*10**4) + 8, 10**4) if lift else fmpq(0)
            chord = lambda m: d0 + up + (d1 - d0)*(m - m0)*(1/(m1 - m0))
            free |= low_levels(chord, lambda m: 1 + m, m0, m1, 0, 3)
            for x in range(16):  # some scalar of level 2..5 is <= 0 on each sixteenth, so the chord is >= D_c
                lo, hi = m0 + (m1 - m0)*fmpq(x, 16), m0 + (m1 - m0)*fmpq(x + 1, 16)
                mu = one*lo + (hi - lo)*v_
                low += not any(nonneg(-on_curve(n, 0, mu, chord(mu), 1 + mu), fmpq(0), fmpq(0)) for n in (2, 3, 4, 5))
        print("chord pieces not certified above D_c:", low)
        print("levels 1..12, 400 chords at or above D_c; not certified there (k, j):", sorted(free))
    elif mode == "scalars":  # closed forms of README; v is m^2 or b, Y is d
        half = lambda n, k: fixed_k(k, 2*v_ - 1, Y_, one*(n - k)).compose(j_, X_, Y_, v_, 4*v_*v_)
        b, a4, a5 = v_, fmpq(7, 2) - 3*v_, 4 - 3*v_
        forms = {(2, 0): (2 - 3*(2*b - 1))*(2 - 3*(2*b - 1)) + (2*b - 1)*(2*b + 1)*Y_,
                 (3, 0): (2 - 2*b)*(27*(2 - 2*b) - (2 + 2*b)*Y_),
                 (4, 0): (b*b - fmpq(1, 4))*(b*b - fmpq(9, 4))*Y_*(Y_ + 2) + (6*b*b - fmpq(5, 2))*a4*a4*(Y_ + 2) + 3*a4*a4*a4*a4,
                 (5, 0): (1 - b*b)*(4 - b*b)*Y_*(Y_ + 2) + (10*b*b - 15)*a5*a5*(Y_ + 2) + 15*a5*a5*a5*a5}
        for (n, i), f in forms.items():
            print((n, i), "is a constant times the README form:", (half(n, n)/f).is_constant())
        for n, lead, m, e in ((4, (b*b - fmpq(1, 4))*(b*b - fmpq(9, 4)), (6*b*b - fmpq(5, 2))*a4*a4, 3*a4*a4*a4*a4),
                              (5, (1 - b*b)*(4 - b*b), (10*b*b - 15)*a5*a5, 15*a5*a5*a5*a5)):
            disc = (2*lead + m)*(2*lead + m) - 4*lead*(2*m + e)
            print("discriminant", n, disc.factor(), "[sign at b=k/24]", ["+" if fmpq(str(disc.compose(j_, X_, Y_, one*fmpq(k, 24), G_))) > 0 else "-" for k in range(17)])
        mu = v_
        c31 = fixed_k(2, mu, Y_, one).compose(j_, X_, Y_, v_, (1 + mu)*(1 + mu))
        print("(3,1):", c31.factor())
        at = c31.compose(j_, X_, one, v_, G_), c31.compose(j_, X_, nil, v_, G_)
        print("(3,1) times -m^2(2+m^2) at D2:", ((at[0] - at[1])*(2 - 3*mu)*(2 - 3*mu) - mu*(2 + mu)*at[1]).factor())
    elif mode == "control":  # must fail when d is raised by 4
        for a, b in ((0, 3), (2, 9), (7, 16), (13, 25)):
            box = (fmpq(a - 12, 12), fmpq(a - 11, 12), fmpq(2*b, 33), fmpq(2*b + 1, 33))
            print(box, solve_box(*box), solve_box(*box, extra=4))
