"""Ball-arithmetic certificates for CRITERION.md section 8. usage: linear.py lower [i n] (part i of n) | upper | zero"""
import cmath
import sys
import numpy as np
from flint import acb, arb, ctx, fmpq

C = arb(5)  # lower: D = 2 C g
HALF = arb.pi()/2
EDGES = [k/64 for k in range(65)]
GRID = np.linspace(.01, 1, 100)

def ball(lo, hi):
    return arb((lo + hi)/2, (hi - lo)/2*(1 + 1e-12) + 1e-300)

def cothm1(z):
    return 2/((2*z).exp() - 1)

def root(u):
    """sqrt(1+u), Re >= 0, for u = y^2/z^2 with z in the closed first quadrant (so Im <= 0)."""
    v = 1 + u
    if v.real > 0 or v.imag < 0:
        return v.sqrt()
    if v.real < 0:
        return acb(0, -1)*(-v).sqrt()
    m = arb(abs(v).upper()).sqrt()
    return acb(m*arb(.5, .5), -m*arb(.5, .5))

def slope(z, y2, G):
    """Psi'(z), each term small when z is large."""
    u = y2/z**2
    r = root(u)
    return (u/(r + 1) if r.real > 0 else r - 1) - cothm1(z) + G*(1 - C/z)

def curv(z, y2, G):
    q = 1/z
    return -y2*q**3/root(y2*q*q) + 1/z.sinh()**2 + C*G*q*q

def third(z, y2, G):
    q, p = 1/z, 1/root(y2/z**2)
    return 3*y2*q**4*p - y2*y2*q**6*p**3 - 2*z.coth()/z.sinh()**2 - 2*C*G*q**3

def descend(paths, y2, G):
    """Psi(a) - Re Psi > 0 along the paths (t -> z, z', z'' on [0,len]), the first of which leaves the saddle at t = 0."""
    drop, rate = arb(0), arb(0)  # lower bounds of the drop and, on the first path, of its derivative
    for part, (path, length) in enumerate(paths):
        for f0, f1 in zip(EDGES, EDGES[1:]):
            step = length*(arb(f1) - arb(f0))
            z, dz, ddz = path(length*arb(f0))
            here = arb(0) if part == f0 == 0 else -(slope(z, y2, G)*dz).real
            z, dz, ddz = path(length*ball(f0, f1))
            s, k = slope(z, y2, G), curv(z, y2, G)
            bend = -(k*dz*dz + s*ddz).real
            first = here.lower() if here.is_finite() else arb("-inf")
            if part == 0 and rate > first:
                first = rate
            low = (-(s*dz).real).lower()
            if bend.is_finite() and first.is_finite():
                rate = (first + bend.lower()*step).lower()
                gain = first*step + bend.lower()*step**2/2
                gain = max(gain.lower(), (low*step).lower(), key=float)
            else:
                rate, gain = arb("-inf"), (low*step).lower()
            drop = (drop + gain).lower()
            if not drop > 0 and not (part == f0 == 0 and bend > 0):
                return False
    return True

def y_squared(a, G):
    e = cothm1(a) + G*(C/a - 1)
    return e, a*a*e*(2 + e)

def ellipse(b):
    """a cos t + i b sin t, 0 < t <= pi/2, as (t, a) -> z, z_t, z_tt, z_a and the length."""
    def path(t, a):
        c, s = t.cos(), t.sin()
        return acb(a*c, b*s), acb(-a*s, b*c), acb(-a*c, -b*s), c
    return [(path, HALF)]

def rectangle(h):
    """a + i t, t <= h, then a(1-t) + i h, t <= 1."""
    return [(lambda t, a: (acb(a, t), acb(0, 1), acb(0), arb(1)), h),
            (lambda t, a: (acb(a*(1 - t), h), acb(-a), acb(0), 1 - t), arb(1))]

def spread(paths, a, G):
    """Psi(a) - Re Psi > 0 off the saddle: convexity near it, then centre value plus gradient bounds."""
    e, y2 = y_squared(a, G)
    if not y2 > 0:
        return False
    da, dG, ac, Gc = arb(0, a.rad()), arb(0, G.rad()), arb(a.mid()), arb(G.mid())
    y, yc2, s = y2.sqrt(), y_squared(ac, Gc)[1], a*(1 + e)
    ha, hG = s*(a.coth() - a/a.sinh()**2 - G) - a, s*(C - a)  # half the gradient of y^2
    y2 = yc2 + 2*ha*da + 2*hG*dG
    if not y2 > 0:
        return False
    yc = yc2.sqrt()
    log = lambda z, y: (z/(y + z*root((y/z)**2))).log()
    phase = lambda z: z*root((yc/z)**2) + yc*log(z, yc) - z.sinh().log() + Gc*z - C*Gc*z.log()
    top, la, convex = phase(acb(ac)).real, log(acb(a), y), True
    for path, length in paths:
        for f0, f1 in zip(EDGES, EDGES[1:]):
            t = length*ball(f0, f1)
            m, dt = arb(t.mid()), arb(0, t.rad())
            z, dz, ddz, za = path(t, a)
            zc = path(m, ac)[0]
            k, sl, k3, q, p = curv(z, y2, G), slope(z, y2, G), third(z, y2, G), 1/z, 1/root(y2/z**2)
            if k3.is_finite():  # mean-value forms in (a, gamma, t)
                ky, sy = y2*q**5*p**3/2 - q**3*p, q*q*p/2
                k = curv(zc, yc2, Gc) + k3*(dz*dt + za*da) + 2*ky*(ha*da + hG*dG) + C*q*q*dG
                sl = slope(zc, yc2, Gc) + k*(dz*dt + za*da) + 2*sy*(ha*da + hG*dG) + (1 - C/z)*dG
            if convex and (k*dz*dz + sl*ddz).real < 0:
                continue
            if convex and f0 == 0:
                return False
            convex = False
            dl = la - log(z, y)
            change = (sl*dz).real*dt + (dl*ha/y - sl*za).real*da + (dl*hG/y + a - z - C*(a.log() - z.log())).real*dG
            if not top - phase(zc).real + change > 0:
                return False
        convex = False
    return True

def far_rectangle(a, h, y2, G):
    """a + i t, t <= h, then a - t + i h, t <= a."""
    return descend([(lambda t: (acb(a, t), acb(0, 1), acb(0)), h), (lambda t: (acb(a - t, h), acb(-1), acb(0)), a)], y2, G)

def small(a, G):
    """The product bound of step 5 on the circle |z| = a."""
    s = a*(1 + cothm1(a)) + G*(C - a)
    return s > 0 and (a*a/s + G*a)/2 - (a.sinh()/a.sin()).log() > 0

def pick(a, G):
    """Floating-point choice of the contour with the largest margin; the choice is certified afterwards."""
    c = float(C)
    y = max((a/np.tanh(a) + G*(c - a))**2 - a*a, (c*G)**2)**.5

    def phase(z):
        s = np.sqrt(z*z + y*y + 0j)
        s = np.where(s.real < 0, -s, s)
        return (s + y*np.log(z/(y + s)) - np.log(np.sinh(z)) + G*z - c*G*np.log(z)).real
    top, q, best = phase(np.array(a)), GRID*np.pi/2, []
    for b in (.9, 1.2, 1.35, 1.5, 1.65, 1.8, 1.95, 2.1, 2.4) if a < 2.9 else ():  # penalty: branch point i y on the contour
        best.append((((top - phase(a*np.cos(q) + 1j*b*np.sin(q)))/q**2).min()*min(1, 5*abs(b - y)), "e", b))
    for h in (1.5708, 1.8, 2.0, 2.2):
        z = np.r_[a + 1j*h*GRID, a*(1 - GRID) + 1j*h]
        best.append((((top - phase(z))/np.r_[GRID**2, 1 + 0*GRID]).min()/h**2, "r", h))
    return max(best)

def solve(a0, a1, g0, g1):
    """Name of a contour that works on the whole box, 'void' if no saddle is there, or None."""
    a, G = ball(a0, a1), ball(g0, g1)
    e, y2 = y_squared(a, G)
    lo, hi = (C*arb(g0))**2, (1 + C*arb(g1))**2
    if e < 0 or y2 < lo or y2 > hi:
        return "void"
    if a1 < 1.9 and small(a, G):
        return "circle*"
    if not y2 > lo:
        y2 = lo.union(y2.upper())
    if a1 - a0 > .05 or g1 - g0 > .07 or a1 < .8:
        return None
    m, kind, b = pick((a0 + a1)/2, (g0 + g1)/2) if a1 < 6 else (1, "r", 1.5708)
    if m > 0 and (spread(ellipse(arb(b)) if kind == "e" else rectangle(arb(b)), a, G) or (a0 > 2 and kind == "r" and far_rectangle(a, arb(b), y2, G))):
        return kind, b

def lower(i=0, n=1):
    """Every (a, gamma) in [0.15,8] x [0,1] has a contour or no saddle."""
    ctx.prec = 64
    cells = [(0.15*(8/.15)**(k/96), 0.15*(8/.15)**((k + 1)/96), m/8, (m + 1)/8) for k in range(96) for m in range(8)][i::n]
    todo, count, worst = [(*c, 0) for c in cells], {}, 0
    while todo:
        a0, a1, g0, g1, depth = todo.pop()
        r = solve(a0, a1, g0, g1)
        if r:
            count[r], worst = count.get(r, 0) + 1, max(worst, depth)
            continue
        if depth > 46:
            sys.exit(f"FAILED at a in [{a0},{a1}], gamma in [{g0},{g1}] after {count}")
        # relative sizes: gamma matters on the scale of coth(a)-1
        scale = float(cothm1(arb(a0)))
        if a1 - a0 > (g1 - g0)/min(1, scale):
            m = (a0 + a1)/2
            todo += [(a0, m, g0, g1, depth + 1), (m, a1, g0, g1, depth + 1)]
        else:
            m = (g0 + g1)/2
            todo += [(a0, a1, g0, m, depth + 1), (a0, a1, m, g1, depth + 1)]
    print(f"part {i} of {n}: all covered, depth {worst},", {str(k): v for k, v in count.items()})

def upper():
    """D = 11.06 g, n = 3.22 g, j = 1.471 g: a complex saddle pair z0 dominates every other point of a closed contour."""
    ctx.prec = 128
    c, G = arb("5.53"), arb(fmpq(100, 322))
    d, y = c*G, G*(arb("1.471") + c)
    rt = lambda z: z*(1 + (y/z)**2).sqrt()
    phase = lambda z: rt(z) + y*(z/(y + rt(z))).log() - z.sinh().log() + G*z - d*z.log()
    d1 = lambda z: (1 + (y/z)**2).sqrt() - z.coth() + G - d/z
    d2 = lambda z: -(y*y/z**3)/(1 + (y/z)**2).sqrt() + 1/z.sinh()**2 + d/z**2

    def newton(z):
        """Interval Newton: a ball proved to hold a zero of d1."""
        for _ in range(60):
            z = z - d1(z)/d2(z)
            z = acb(z.real.mid(), z.imag.mid())
        box = acb(arb(z.real.mid(), 1e-20), arb(z.imag.mid(), 1e-20))
        z = z - d1(z)/d2(box)
        assert box.contains(z)
        return z

    def on(p, q, test, depth=0):
        """test on the segment from p to q."""
        m, r = (p + q)/2, (q - p)/2
        if test(acb(m.real, m.imag) + acb(r.real, r.imag)*arb(0, 1)):
            return True
        return depth < 18 and on(p, m, test, depth + 1) and on(m, q, test, depth + 1)

    z0, a = newton(acb(0.754, 2.013)), newton(acb(3.6))
    h, mid = phase(z0).real, complex(float(z0.real), float(z0.imag))
    w = d2(z0)
    e = cmath.exp(0.5j*(cmath.pi - cmath.phase(complex(float(w.real), float(w.imag)))))
    e = e if e.real > 0 else -e
    low = lambda z: phase(z).real < h
    axis = lambda z: (z - z.sinh().log() + G*z - d*z.log()).real < h  # |I_nu(Z)| <= 2 e^(Re Z)
    assert on(-.25 + 0j, .25 + 0j, lambda t: (d2(z0 + t.real*acb(e.real, e.imag))*acb(e.real, e.imag)**2).real < 0)
    x = float(a.real)
    assert on(mid + .25*e, complex(x, 1.5), low) and on(complex(x, 1.5), complex(x, 0), low)
    assert on(mid - .25*e, .03 + 2.2j, low) and on(.03 + 2.2j, 2.2j, axis)
    turn = 2*(z0/(y + rt(z0))).log().imag
    assert 0 < turn < arb.pi()
    print("z0 =", z0.str(6), " height above the real saddle:", (h - phase(a).real).str(3), " phase per step j -> j+2:", turn.str(5))

def zero():
    """alpha <= 0: a negative coefficient at every level 3m^2 < n <= 40, exact."""
    from check import product_form
    seen = 0
    for m2, r in ((2, fmpq(1, 2)), (3, fmpq(1, 2)), (fmpq(7, 3), fmpq(-1, 6)), (fmpq(1, 3), fmpq(-2, 3)), (1, fmpq(0))):
        for D in (3, 4, 26, 200):
            for n in range(1, 41):
                if n > 3*m2:
                    assert min(product_form(n, 1 + m2 + 2*r, fmpq(m2), fmpq(D - 1))) < 0
                    seen += 1
    print(seen, "levels, each with a negative coefficient")

if __name__ == "__main__":
    {"lower": lower, "upper": upper, "zero": zero}[sys.argv[1]](*map(int, sys.argv[2:]))
