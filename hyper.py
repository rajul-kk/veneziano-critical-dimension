"""All-level certificate for the hypergeometric amplitude, -1<=m^2<=1/3, 0<=g=1+m^2+2r<=2 (HYPERGEOMETRIC.md).
usage: hyper.py cover [procs=4] [i0 i1] | lines | dc M2 R | check

For every box in (m^2, g) it finds D at which a coefficient of level <=L is <0 and every level >L is >=0,
or shows that a level <=L is already negative at D=3.
Floats only choose d and the split; every certificate is exact.
"""
import random
import sys
from fractions import Fraction
from math import comb, factorial
from multiprocessing import Pool
from flint import fmpq, fmpq_mpoly_ctx, fmpq_poly, Ordering
from certify import level

L, QMAX = 12, 13
ctx = fmpq_mpoly_ctx.get(["j", "X", "Y", "Q", "v"], Ordering.lex)
J, X, Y, Q, V = ctx.gens()
ONE, ZERO = ctx.constant(1), ctx.constant(0)
E = [level(n) for n in range(41)]

def alpha(r):
    return fmpq(2**(2*r - 1), factorial(2*r))

def M(p, r, c, s, w):
    """Recurrence numerator, s=kappa-c=-1-3m^2."""
    m = p + 1 - r
    return (s*(2*c + s)*r*(2*r - 1)*fmpq(1, 2) + c*(c*(2*r - 1) - 1 - w*(r - 1))
            - 2*m*(2*m - 1 + 2*c*(r - 1) + w))

def bulk(q, eps, s, d):
    """M(p,r) for p<=P-q, slacks X=P-q-p, Y=r-2, Q=m."""
    r, p = Y + 2, Y + Q + 1
    return M(p, r, J + 2*(p + q + X) + eps + 1, s, 2*J + d - 1)

def strip(q, eps, s, d):
    """[W_0..W_(q-1)] with E_R * prod_v den_v / alpha_(R+1) = sum_u g^(2u) W_u, slacks X=R-q, Y=P-R."""
    R, P = X + q, X + Y + q
    c, w = J + 2*P + eps + 1, 2*J + d - 1
    den = [(P - u)*2*(2*(P - u) - 1 + w) for u in range(q)]
    B = [None]*q
    for u in reversed(range(q)):
        B[u] = M(P - u, R - u + 1, c, s, w)*fmpq(1, 4**u)
        for f in [2*R + 2 - v for v in range(2*u)] + den[u + 1:]:
            B[u] *= f
        for a in range(u + 1, q):
            x = B[a]*M(P - u, ONE*(a - u + 1), c, s, w)*alpha(a - u + 1)
            for f in den[u + 1:a]:
                x *= f
            B[u] += x
    out, pre = [], ONE
    for u in range(q):
        out.append(B[u]*pre*fmpq(1, factorial(2*u + eps)))
        pre *= den[u]
    return out

def trajectory(k, s, d):
    """[T_0..T_P] with coefficient(j+k,j) = positive * g^eps * sum_u g^(2u) T_u."""
    P, eps, c, w = k//2, k % 2, J + k + 1, 2*J + d - 1
    den = [None] + [2*i*(2*i - 1 + w) for i in range(1, P + 1)]
    H = [ONE]
    for p in range(1, P + 1):
        x, pre = ZERO, ONE
        for r in range(2, p + 2):
            x += M(ONE*p, ONE*r, c, s, w)*alpha(r)*H[p + 1 - r]*pre
            pre *= den[p + 1 - r] if r <= p else 1
        H.append(x)
    out, pre = [], ONE
    for u in range(P + 1):
        out.append(H[P - u]*pre*fmpq(1, factorial(2*u + eps)))
        pre *= den[P - u] if u < P else 1
    return out

def bernstein(rows, g0, g1):
    """Bernstein coefficients, over v in [0,1] and g^2 in [g0^2,g1^2], of sum_u g^(2u) rows[u](v)."""
    q, split = len(rows), []
    for p in rows:
        by_v = {}
        for e, c in p.to_dict().items():
            by_v.setdefault(e[4], {})[e[:4] + (0,)] = c
        split.append(by_v)
    deg = max((i for by_v in split for i in by_v), default=0)
    split = [[ctx.from_dict(by_v.get(i, {})) for i in range(deg + 1)] for by_v in split]
    for z in range(q):
        mix = [ZERO]*(deg + 1)
        for u in range(q):
            beta = (fmpq_poly([g0*g0, g1*g1])**u*fmpq_poly([1, 1])**(q - 1 - u))[z]
            mix = [m + p*beta for m, p in zip(mix, split[u])]
        for k in range(deg + 1):
            yield sum((mix[i]*comb(deg - i, k - i) for i in range(k + 1)), ZERO)

def positive(polys):
    return all(c >= 0 for p in polys for c in p.coeffs())

def exceptions(k, s, d, g0, g1):
    """Spins j whose coefficient (j+k,j) is not certified >=0 on the box; None if undecided."""
    ps = []
    for p in bernstein(trajectory(k, s, d), g0, g1):
        by_j = {e[0]: c for e, c in p.to_dict().items()}
        ps.append(fmpq_poly([by_j.get(i, 0) for i in range(max(by_j, default=0) + 1)]))
    j0 = 0
    while not all(c >= 0 for p in ps for c in p(fmpq_poly([j0, 1])).coeffs()):
        j0 = 2*j0 + 1
        if j0 > 300:
            return None
    return [j for j in range(j0) if any(p(j) < 0 for p in ps)]

def negative(pairs, s, d, g0, g1):
    """First of the given coefficients (n,j) that is <0 on the whole box, or None."""
    for n, j in pairs:
        at_j = [p.subs({"j": fmpq(j)}).to_dict().get((0,)*5, 0) for p in bernstein(trajectory(n - j, s, d), g0, g1)]
        if max(at_j) < 0:
            return n, j

def coefficient(n, j, g, mu, d):
    """Coefficient (n,j) up to a positive factor, straight from the product form of the residue."""
    y, s, w = E[n](fmpq_poly([g/2, (n - 3*mu)/2])), fmpq(0), fmpq(1)
    for k in range((n - j)//2 + 1):
        s += y[j + 2*k]*w
        w *= fmpq((j + 2*k + 1)*(j + 2*k + 2), 4*(k + 1))/(j + k + d/2)
    return s

def dc(g, mu, steps=18):
    """(upper end of a bisection bracket for D_c, coefficients negative there), from levels <=L."""
    lo, hi, neg = fmpq(1), fmpq(100), []
    levels = range(1, L + 1)
    for _ in range(steps):
        d = (lo + hi)/2
        bad = [(n, j) for n in levels for j in range(n) if coefficient(n, j, g, mu, d) < 0]
        if bad:  # whole levels, not single coefficients, stay violated as D grows
            hi, neg, levels = d, bad, sorted({n for n, _ in bad})
        else:
            lo = d
    return float(hi) + 1, neg

def certify_box(m0, m1, g0, g1, raise_d=0):
    """(widths, negative coefficient, uncertified coefficients of level <=L), or the step that failed; widths 0 if D_c<3."""
    s, ends, near = ONE*(-1 - 3*m0) - 3*(m1 - m0)*V, [], []
    for mu in (m0, m1):
        D, neg = dc(g1, mu)
        ends.append(max(fmpq(int(D*1000) + 1, 1000) - 1, fmpq(1)))
        near += neg + dc(g0, mu)[1]
    near = [(n, j) for n, j in dict.fromkeys(near) if g0 > 0 or (n - j) % 2 == 0]
    witness = negative(near, s, 2*ONE, g0, g1)
    if witness:
        return [0, 0], witness, []
    for up in (fmpq(1, 50), fmpq(1, 10), fmpq(1, 4)):
        d = ONE*(ends[0] + up + raise_d) + (ends[1] - ends[0])*V
        witness = negative(near, s, d, g0, g1)
        if witness:
            break
    else:
        return "witness"
    mid, widths, open_ = {"v": fmpq(1, 2)}, [], set()
    for eps in (0, 1):
        sm, dm, G = s.subs(mid), d.subs(mid), ((g0 + g1)/2)**2
        guess = next((q for q in range(2, QMAX) if positive([bulk(q, eps, sm, dm)])
                      and positive([sum((p*G**u for u, p in enumerate(strip(q, eps, sm, dm))), ZERO)])), QMAX)
        for q in range(guess, min(guess + 3, QMAX)):
            if positive(bernstein([bulk(q, eps, s, d)], g0, g1)) and positive(bernstein(strip(q, eps, s, d), g0, g1)):
                break
        else:
            return "strip"
        widths.append(q)
        for k in range(eps, 2*q, 2):
            js = exceptions(k, s, d, g0, g1)
            if js is None or any(j + k > L for j in js):
                return "trajectory"
            open_ |= {(j + k, j) for j in js}
    return widths, witness, sorted(open_)

def cover(i):
    """Certify cell i of the 20 x 40 grid, halving boxes that fail. Returns (cell, boxes, failures, max width, open set, witnesses)."""
    a, b = divmod(i, 40)
    todo = [(fmpq(a - 15, 15), fmpq(a - 14, 15), fmpq(b, 20), fmpq(b + 1, 20), 0)]
    done, bad, width, open_, wit = 0, [], 0, set(), set()
    while todo:
        m0, m1, g0, g1, depth = todo.pop()
        r = certify_box(m0, m1, g0, g1)
        if not isinstance(r, str):
            done, width, open_ = done + 1, max(width, *r[0]), open_ | set(r[2])
            wit.add(r[1])
        elif depth == 8:
            bad.append((str(m0), str(m1), str(g0), str(g1), r))
        elif depth % 3 == 2 or (r == "witness" and depth % 2):
            h = (m0 + m1)/2
            todo += [(h, m1, g0, g1, depth + 1), (m0, h, g0, g1, depth + 1)]
        else:
            h = (g0 + g1)/2
            todo += [(m0, m1, h, g1, depth + 1), (m0, m1, g0, h, depth + 1)]
    return i, done, bad, width, sorted(open_), sorted(wit)

def line(g, curve, m0, m1, depth=0):
    """Coefficients of level <=L not certified >=0 on the line g at D=1+curve(m^2), m^2 in [m0,m1]."""
    mu = ONE*m0 + (m1 - m0)*V
    d, bad = curve(mu), set()
    for k in range(0, L + 1, 1 if g else 2):
        for p in bernstein(trajectory(k, -1 - 3*mu, d), g, g):
            bad |= {(j + k, j) for j in range(k == 0, L + 1 - k) if fmpq(p.subs({"j": fmpq(j)}).to_dict().get((0,)*5, 0)) < 0}
    if not bad or depth == 7:
        return bad
    h = (m0 + m1)/2
    return line(g, curve, m0, h, depth + 1) | line(g, curve, h, m1, depth + 1)

def lines():
    """D_c=1+(2-3m^2)^2 at g=0 and 1+9(1-m^2)^2 at g=1, m^2>=-2/3 (with cover, for every level)."""
    print("g=0, -1<=m^2<=1/3, uncertified:", line(fmpq(0), lambda mu: (2 - 3*mu)*(2 - 3*mu), fmpq(-1), fmpq(1, 3)))
    curve = lambda mu: 9*(1 - mu)*(1 - mu)
    square = sum(trajectory(5, -1 - 3*V, curve(V)), ZERO).subs({"j": fmpq(0)})
    assert square == 2*(3*V - 4)*(3*V - 2)*(3*V + 1)*(3*V + 1)/3
    print("g=1, -2/3<=m^2<=1/3, uncertified:", line(fmpq(1), curve, fmpq(-2, 3), fmpq(1, 3)), "with (5,0) = 2/3 (3m^2-4)(3m^2-2)(3m^2+1)^2 >= 0")

def check():
    """The polynomials against direct elimination and against the product form, at random exact points."""
    random.seed(2)
    for _ in range(300):
        mu, g, d = fmpq(random.randint(-60, 20), 60), fmpq(random.randint(0, 80), 40), fmpq(random.randint(4, 180), 4)
        q, eps, j, x, y = random.randint(1, 6), random.randint(0, 1), random.randint(0, 12), random.randint(0, 5), random.randint(0, 5)
        s, P, R = -1 - 3*mu, x + y + q, x + q
        c, w = fmpq(j + 2*P + eps + 1), 2*j + d - 1
        den = lambda p: 2*p*(2*p - 1 + w)
        C = lambda p, r: alpha(r)*M(fmpq(p), fmpq(r), c, s, w)/den(p)
        F, clear = [], 1/alpha(R + 1)
        for a in range(q):
            F.append(g**(2*a)/factorial(2*a + eps) + sum(F[u]*C(P - u, a - u + 1) for u in range(a)))
            clear *= den(P - a)
        at = {"j": fmpq(j), "X": fmpq(x), "Y": fmpq(y), "Q": fmpq(0), "v": fmpq(0)}
        value = lambda polys: sum(g**(2*u)*fmpq(p.subs(at).to_dict().get((0,)*5, 0)) for u, p in enumerate(polys))
        assert value(strip(q, eps, ONE*s, ONE*d)) == clear*sum(F[u]*C(P - u, R - u + 1) for u in range(q))
        k = 2*min(P, 9) + eps
        pre = fmpq(factorial(j)*2**k, factorial(j + k))
        for i in range(k//2):
            pre *= 2*(i + 1)*(2*i + 1 + w)
        assert ((j + k - 3*mu)/2)**j*g**eps*value(trajectory(k, ONE*s, ONE*d)) == pre*coefficient(j + k, j, g, mu, d)
    print("300 random points: strip = eliminated E_R, trajectories = product form")
    for mu, g, D in ((-1, 0, 26), (fmpq(-1, 3), 0, 10), (0, 1, 10), (0, 0, 5), (fmpq(1, 3), fmpq(4, 3), 6.4)):
        assert abs(dc(fmpq(g), fmpq(mu))[0] - D) < 0.002
    print("known critical dimensions 26, 10, 10, 5, 32/5 recovered")
    count = 0
    for _ in range(60):
        mu, g = fmpq(random.randint(-60, 20), 60), fmpq(random.randint(0, 80), 40)
        d = fmpq(int(dc(g, mu)[0]*1000) - 2, 1000) - 1
        for n in range(1, 41):
            for j in range(n + 1):
                assert d <= 1 or coefficient(n, j, g, mu, d) >= 0, (n, j, g, mu)
                count += 1
    print(count, "direct coefficients >= 0 just below D_c, levels <= 40, 60 random points")
    for _ in range(40):  # Bernstein coefficients against values inside the box
        k, m0, g0 = random.randint(0, 9), fmpq(random.randint(-15, 4), 15), fmpq(random.randint(0, 39), 20)
        d, box, x, y = fmpq(random.randint(8, 160), 4), (g0, g0 + fmpq(1, 20)), fmpq(random.randint(0, 9), 9), fmpq(random.randint(0, 9), 9)
        rows, G = trajectory(k, -1 - 3*m0 - V/5, ONE*d), box[0]**2*(1 - x) + box[1]**2*x
        coeffs, j = list(bernstein(rows, *box)), random.randint(0, 20)
        value = lambda p, v: fmpq(p.subs({"j": fmpq(j), "v": v}).to_dict().get((0,)*5, 0))
        q, deg = len(rows), len(coeffs)//len(rows) - 1
        mixed = sum(x**z*(1 - x)**(q - 1 - z)*y**i*(1 - y)**(deg - i)*value(coeffs[z*(deg + 1) + i], fmpq(0)) for z in range(q) for i in range(deg + 1))
        assert mixed == sum(G**u*value(r, y) for u, r in enumerate(rows))
        js = exceptions(k, -1 - 3*m0 - V/5, ONE*d, *box)
        mu, g = m0 + y/15, box[0] + (box[1] - box[0])*x
        assert all(coefficient(i + k, i, g, mu, d) >= 0 for i in range(25) if i + k and js is not None and i not in js)
        assert not negative([(3 + k, 3)], -1 - 3*m0 - V/5, ONE*d, *box) or g == 0 or coefficient(3 + k, 3, g, mu, d) < 0
    print("40 random boxes: Bernstein form, exceptions() and negative() agree with direct values")
    boxes = [(fmpq(a, 15), fmpq(a + 1, 15), fmpq(b, 20), fmpq(b + 1, 20)) for a, b in ((-15, 3), (-8, 14), (-3, 20), (2, 30))]
    print("negative control, d raised by 0 / 4:", [[isinstance(certify_box(*b, raise_d=u), tuple) for u in (0, 4)] for b in boxes])

if __name__ == "__main__":
    if sys.argv[1] == "dc":
        mu, r = (fmpq(Fraction(a).numerator, Fraction(a).denominator) for a in sys.argv[2:4])
        D, neg = dc(1 + mu + 2*r, mu, 40)
        print(f"D_c = {D:.9f}, first negative coefficients (level, spin): {neg}")
    elif sys.argv[1] in ("check", "lines"):
        globals()[sys.argv[1]]()
    else:
        cells = range(*map(int, sys.argv[3:5])) if len(sys.argv) > 4 else range(800)
        boxes, bad, width, open_, wit = 0, [], 0, set(), set()
        with Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 4, maxtasksperchild=10) as pool:
            for i, n, b, q, o, w in pool.imap_unordered(cover, cells):
                boxes, bad, width, open_, wit = boxes + n, bad + b, max(width, q), open_ | set(o), wit | set(w)
                print("cell", i, "boxes", n, "failed", b, "width", q, "witness", w, flush=True)
        print(f"{len(cells)} cells, {boxes} boxes certified, {len(bad)} failed {bad}, widest strip {width}, "
              f"levels >{L} all >=0; left to levels <={L}: {sorted(open_)}; witnesses {sorted(wit)}")
