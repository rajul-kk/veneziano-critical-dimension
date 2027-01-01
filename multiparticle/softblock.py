"""Gauge-invariant soft block of A(A phi^4) and A(A phi^5) with Regge behaviour in every channel (Lemma 19): python softblock.py

Five points: legs A(k, eps), 1, 2, 3, 4 in this order; Y = -(P^2 + 1), so phi poles at Y = 0. A = eps.(c1 p1 + c2 p2 + c3 p3 + c4 p4).
"""
import random
from math import prod
import sympy as sp
from mpmath import beta, mp, mpf, log

mp.dps = 30
CH = ('A1', '12', '23', '34', '4A')
CROSS = {'A1': ('12', '4A'), '12': ('A1', '23'), '23': ('12', '34'), '34': ('23', '4A'), '4A': ('34', 'A1')}


def coefficients(Y, A4, P, weighted=True):
    """(c1, c2, c3, c4); weighted=False gives the Low completion, with undressed poles."""
    U, V = A4(Y['34'], Y['23']), A4(Y['12'], Y['23'])
    DD = (U - V)/(Y['34'] - Y['12'])
    P1, P4 = P(Y['A1'], Y['12'] + Y['4A']), P(Y['4A'], Y['34'] + Y['A1'])
    if not weighted:
        P1, P4 = 1/Y['A1'], 1/Y['4A']
    e1, e4 = Y['A1']*P1, Y['4A']*P4
    g1, g4 = 1/Y['A1'] - P1, 1/Y['4A'] - P4
    return (2*(P1*U + e4*g1*V) - e1*e4*DD, -e1*e4*DD, e1*e4*DD, -2*(P4*V + e1*g4*U) + e1*e4*DD)


def kp(Y):
    """k.p_j from the five invariants."""
    return (-Y['A1']/2, (Y['12'] + Y['A1'] - Y['34'])/2, (Y['34'] + Y['4A'] - Y['12'])/2, -Y['4A']/2)


def exact():
    """Gauge invariance and the two phi poles next to the vector, with U, V, P1, P4 left as free symbols."""
    Y = dict(zip(CH, sp.symbols('Y_A1 Y_12 Y_23 Y_34 Y_4A')))
    U, V, P1, P4 = sp.symbols('U V P1 P4')
    c = coefficients(Y, lambda s, t: U if s == Y['34'] else V, lambda y, lam: P1 if y == Y['A1'] else P4)
    assert sp.simplify(sum(x*y for x, y in zip(c, kp(Y)))) == 0
    reg = {P1: 1/Y['A1'] + sp.Symbol('r1'), P4: 1/Y['4A'] + sp.Symbol('r4')}  # P = 1/Y + regular
    res = [sp.limit(sp.simplify(x.subs(reg))*Y['A1'], Y['A1'], 0) for x in c]
    assert [sp.simplify(x) for x in res] == [2*U, 0, 0, 0]
    res = [sp.limit(sp.simplify(x.subs(reg))*Y['4A'], Y['4A'], 0) for x in c]
    assert [sp.simplify(x) for x in res] == [0, 0, 0, -2*V]
    print('exact: k.A = 0 identically; residues 2 eps.p1 U at Y_A1 = 0 and -2 eps.p4 V at Y_4A = 0, nothing else')


def P(y, lam):
    """Dressed phi propagator: int_0^(2/3) x^(y-1) e^(-x lam) dx, pole 1/y, ~ G(y) lam^-y for large lam, (2/3)^y for large y."""
    from math import exp as fexp, log as flog
    from scipy.special import gammainc as reg, gammaln
    y, lam = float(y), float(lam)
    b, p = 2*lam/3, reg(float(y), 2*lam/3)
    if p > 1e-280:
        return mp.exp(gammaln(y) + flog(p) - y*flog(lam))
    term, tot, n = 1.0, 1.0, 0                                      # far tail, b << y: series of gamma(y, b)
    while term > 1e-17*tot:
        n += 1
        term *= b/(y + n)
        tot += term
    return mp.exp(y*flog(b) - b - flog(y) + flog(tot) - y*flog(lam))


def regge(weighted, trials=40, seed=3):
    """Worst exponent of the canonical coefficients c_j - c3 in each channel limit, relative to lambda^(-Y_a)."""
    R, worst = random.Random(seed), {}
    for a in CH:
        w = -1e9
        for _ in range(trials):
            fixed = {b: mpf(R.uniform(.05, .95)) for b in CH}
            eta = {b: mpf(R.uniform(.5, 2)) for b in CROSS[a]}

            def coef(lam):
                Y = {b: eta[b]*lam if b in eta else fixed[b] for b in CH}
                c = coefficients(Y, beta, P, weighted)
                return [abs(c[j] - c[2]) for j in (0, 1, 3)]
            lo, hi = coef(mpf(10)**4), coef(mpf(10)**5)
            w = max([w] + [float(log(y/x)/log(10)) + float(fixed[a]) for x, y in zip(lo, hi) if x])
        worst[a] = w
    return worst


def crosses(S, T, legs):
    """Two chords, given as sets of consecutive legs, cross."""
    return all((S & T, S - T, T - S, set(legs) - S - T))


def chords(legs):
    """Chords of the polygon as frozensets, one representative per chord (not containing the last leg)."""
    n, out = len(legs), []
    for size in range(2, n - 1):
        for i in range(n):
            S = frozenset(legs[(i + j) % n] for j in range(size))
            if legs[-1] in S:
                S = frozenset(legs) - S
            if S not in out:
                out.append(S)
    return out


def toy5(Y):
    """phi^3 graphs of the pentagon 1..5 with dressed propagators: Regge in every channel (Theorem 14), Y keyed by chord."""
    legs, tot = '12345', 0
    ch = chords(legs)
    for i, a in enumerate(ch):
        for b in ch[i+1:]:
            if not crosses(a, b, legs):
                tot += prod(P(Y[c], sum(Y[d] for d in ch if crosses(c, d, legs))) for c in (a, b))
    return tot


def block6(Y, weighted=True):
    """Canonical coefficients (c_j - c3, j = 1, 2, 4, 5) of the soft block of A(A phi^5), vector between legs 5 and 1."""
    f = lambda s: frozenset(s)
    five = lambda x, y: {f('12'): x, f('23'): Y[f('23')], f('34'): Y[f('34')], f('123'): y, f('234'): Y[f('234')]}   # pentagon chords 45 = 123, 51 = 234
    xU, xV, yU, yV = Y[f('A12')], Y[f('12')], Y[f('A123')], Y[f('123')]   # hexagon chords 45 = A123, 45A = 123
    U, V, H = toy5(five(xU, yU)), toy5(five(xV, yV)), toy5(five(xV, yU))
    Dx, Dy = (U - H)/(xU - xV), (H - V)/(yU - yV)
    cr = lambda b: sum(Y[d] for d in Y if crosses(b, d, 'A12345'))
    P1, P5 = P(Y[f('A1')], cr(f('A1'))), P(Y[f('1234')], cr(f('1234')))   # 5A = 1234
    if not weighted:
        P1, P5 = 1/Y[f('A1')], 1/Y[f('1234')]
    e1, e5 = Y[f('A1')]*P1, Y[f('1234')]*P5
    g1, g5 = 1/Y[f('A1')] - P1, 1/Y[f('1234')] - P5
    c = [2*(P1*U + e5*g1*V) - 2*e1*e5*Dx, -2*e1*e5*Dx, 0, 2*e1*e5*Dy, -2*(P5*V + e1*g5*U) + 2*e1*e5*Dy]
    k = [-Y[f('A1')]/2, (xV - xU + Y[f('A1')])/2, 0, (yU - yV + Y[f('1234')])/2, -Y[f('1234')]/2]
    k[2] = -sum(k)
    return c, k


def regge6(weighted, trials=12, seed=5):
    """As regge, for the six-point block, in all nine channels; also the largest |k.A| relative to its terms."""
    R, worst, gauge = random.Random(seed), {}, 0
    ch = chords('A12345')
    for a in ch:
        w = -1e9
        for _ in range(trials):
            fixed = {b: mpf(R.uniform(.05, .95)) for b in ch}
            eta = {b: mpf(R.uniform(.5, 2)) for b in ch if crosses(a, b, 'A12345')}

            def coef(lam):
                c, k = block6({b: eta[b]*lam if b in eta else fixed[b] for b in ch}, weighted)
                return [abs(c[j] - c[2]) for j in (0, 1, 3, 4)], abs(sum(x*y for x, y in zip(c, k)))/max(abs(x*y) for x, y in zip(c, k))
            (lo, g1), (hi, g2) = coef(mpf(10)**4), coef(mpf(10)**5)
            gauge = max(gauge, g1, g2)
            w = max([w] + [float(log(y/x)/log(10)) + float(fixed[a]) for x, y in zip(lo, hi) if x])
        worst[''.join(sorted(a))] = round(w, 3)
    return worst, float(gauge)


if __name__ == '__main__':
    exact()
    for weighted in (True, False):
        name = 'weighted block' if weighted else 'Low completion'
        print(f'{name}: worst (exponent + Re Y_a) per channel:', {a: round(v, 3) for a, v in regge(weighted).items()})
        w, g = regge6(weighted)
        print(f'  six points, {name}: worst per channel {w}; largest relative |k.A| {g:.0e}')
