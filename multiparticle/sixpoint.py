"""Level-2 Gram matrix of the six-point Koba-Nielsen amplitude. Usage: python sixpoint.py gram|moments|twist|direct"""
import sys
import sympy as sp

c, D, z, k = sp.symbols("c D z kappa")  # c = 1 + m^2, kappa = k.p
Q = sp.Rational
METRIC0 = sp.diag((c**2 + c) / 2, -2*c, 2, 2/(D - 1), -1)  # features 1, E1, E1^2, |P1|^2, E2
METRIC1 = sp.diag(2*c, -4, 1)  # features P1, E1 P1, P2


def state(level, spin):
    """Scalar features, times powers of M = sqrt(1+c), of |phi, (level, spin)> at total level 2."""
    m2, M2, Ma2 = c - 1, 1 + c, level + c - 1
    qp3 = (Ma2 + m2 - M2) / 2
    p2p3, p2p, p3p = qp3/2 + k, (qp3 - Ma2)/2 + k, qp3 - m2
    e1, e2 = -(p3p + z*p2p), -(p3p + z**2*p2p)  # M E1, M E2
    norm = -m2 + 2*z*p2p3 - z**2*m2 + e1**2/M2
    weight = sum(sp.ff(2*p2p3 - c, j) / sp.factorial(j) * (-z)**j for j in range(level + 1))
    kk = (Ma2/4 - m2) * (-m2 + qp3**2/Ma2)  # k^2 times the square of p3 orthogonal to q
    out = []
    for f in (sp.Integer(1), e1, e1**2, norm, e2):
        poly = sp.Poly(sp.expand(sp.expand(weight*f).coeff(z, level)), k)
        a = [poly.coeff_monomial(k**i) for i in range(3)]
        out.append(sp.factor(a[0] + a[2]*kk/(D - 1) if spin == 0 else a[spin]))
    return sp.Matrix(out)


def phiphi():
    """Features of |phi phi> at level 2: P1 = P2 = p2, energy M/2."""
    M2 = 1 + c
    return sp.Matrix([1, M2/2, M2**2/4, M2/4 - c + 1, M2/2])


def gram(vectors):
    """Gram matrix in the metric METRIC0 (energies carry a factor M)."""
    s = sp.diag(1, 1/(1 + c), 1/(1 + c)**2, 1, 1/(1 + c))
    return sp.Matrix(len(vectors), len(vectors),
                     lambda i, j: sp.factor((vectors[i].T * METRIC0 * s * vectors[j])[0]))


def cmd_gram():
    """The theorem's three states: features, Gram matrix, determinant."""
    vec = [phiphi(), state(1, 0), state(1, 1)]
    for v in vec:
        print(list(v))
    g = gram(vec)
    for i in range(3):
        print([g[i, j] for j in range(3)])
    det = sp.factor(g.det())
    print("det =", det)
    assert sp.simplify(det + c**4 / (4*(D - 1)*(c + 1))) == 0
    b = (4*c + 5) / (2*c*(c + 1))
    ghost = sp.Matrix([2, -b, 1 - b*(c + 2)/4])
    norm = sp.factor((ghost.T * g * ghost)[0])
    print("norm of 2 v + w - b (u + (c+2) w/4) =", norm)
    assert sp.simplify(norm + (1 + 2*c) / (2*(1 + c)**2)) == 0


def cmd_moments():
    """Scalar moments m0, m1, m2 of arXiv:2609.28617 at level 2, and the polynomial C of its eq. 142."""
    a = sp.Symbol("a")
    g = gram([phiphi(), state(2, 0)])
    paper = ((D + 8)*a**2 + (2*D - 14)*a + 4) / (8*(D - 1))
    assert sp.simplify(g[0, 0].subs(c, a + 1) - paper) == 0
    C = sp.factor(-g.det().subs(c, a + 1) * 512*(D - 1)**3*(a + 2)**4 / (a*(a + 1))**2)
    print("C =", sp.collect(sp.expand(C), D))
    s = gram([phiphi(), state(2, 0), state(2, 2)]).subs(c, 0)
    print("string, c = 0:", s.applyfunc(sp.factor), "rank", s.rank())
    assert s.rank() == 1 and sp.simplify(s[0, 1] - (26 - D)*(9*D - 34)/(64*(D - 1)**2)) == 0


def cmd_twist():
    """Spin 1 at level 2, states |phi phi> and |(1,0) phi>: mirror ordering against the twisted ordering."""
    M2, e = 1 + c, 1 + c
    s = sp.diag(1, 1/M2, 1)
    v = sp.Matrix([1, M2/2, 1])
    u = sp.Matrix([(c + 1)/2, (c**2 + 2*c + 2)/4, (c + 2)/2])
    t = -sp.Matrix([e/2, (e**2 - 1)/4, (e - 1)/2])
    dot = lambda x, y: sp.factor((x.T * METRIC1 * s * y)[0])
    print("v.v, v.u, u.u, u.twisted:", dot(v, v), dot(v, u), dot(u, u), dot(u, t))
    print("mirror ordering:", sp.factor(dot(v, v)*dot(u, u) - dot(v, u)**2))
    print("twisted ordering:", sp.factor(-dot(v, v)*dot(u, t) - dot(v, u)**2))


def direct(cv, Dv):
    """Gram matrix from the F-polynomial form of the six-point integrand and explicit rotation averages."""
    R, y3, y4, y5, kl, kr, AB, Ak, kB, kk = sp.ring("y3 y4 y5 kl kr AB Ak kB kk", sp.QQ)
    ys = {3: y3, 4: y4, 5: y5}
    qq = lambda x: sp.QQ(sp.Rational(x).p, sp.Rational(x).q)
    m2, M2 = cv - 1, cv + 1
    res = {}
    top = {3: 1, 4: 2, 5: 1}

    def cut(f):
        return R.from_dict({m: v for m, v in f.items() if all(m[i] <= top[i + 3] for i in range(3))})

    for la in (0, 1):
        for lb in (0, 1):
            def side(level, kap):
                """Invariants of (p3, k): dots with the incoming total p of that side, and spatial dots."""
                Ma2 = level + m2
                qp3 = (Ma2 + m2 - M2) / 2
                p3p, qp = qp3 - m2, qp3 - Ma2
                e3 = -p3p                       # times M
                spat33, kksp = -m2 + e3**2/M2, Ma2/4 - m2
                return dict(p3p=qq(p3p), qp=qq(qp), qp3=qq(qp3), Ma2=Ma2,
                            s33=R(qq(spat33)), s3k=kap + kap*qq(p3p*1/M2),
                            skk=R(qq(kksp)) + kap**2*qq(1/M2), kap=kap)
            L, S = side(la, kl), side(lb, kr)
            # legs: p2 = q/2 + k, p1 = q/2 - k, q = p - p3; right side mirrored with p' = -p
            def dotLR(x, y):
                """x, y = (coefficient of p, of p3, of k) on each side; p' = -p."""
                eL = R(qq(x[0]*M2)) + R(qq(-x[1]))*L["p3p"] - qq(x[2])*L["kap"]   # M * energy
                eR = R(qq(y[0]*M2)) + R(qq(-y[1]))*S["p3p"] - qq(y[2])*S["kap"]
                spatial = qq(x[1]*y[1])*AB + qq(x[1]*y[2])*Ak + qq(x[2]*y[1])*kB + qq(x[2]*y[2])*kk
                return eL*eR*qq(1/M2) + spatial   # energies have opposite signs, so -E E' becomes +
            h = Q(1, 2)
            left = {1: (h, -h, -1), 2: (h, -h, 1), 3: (0, 1, 0)}
            right = {6: (h, -h, -1), 5: (h, -h, 1), 4: (0, 1, 0)}

            def dotLL(T, x, y):
                pp = -M2
                sym = lambda i, j: x[i]*y[j] + (x[j]*y[i] if i != j else 0)
                return (R(qq(sym(0, 0)*pp - sym(1, 1)*m2 + sym(2, 2)*(Q(T["Ma2"])/4 - m2)))
                        + R(qq(sym(0, 1)))*T["p3p"] + qq(sym(0, 2))*T["kap"] + qq(sym(1, 2))*T["kap"])

            def pdot(i, j):
                if i <= 3 and j <= 3:
                    return dotLL(L, left[i], left[j])
                if i >= 4 and j >= 4:
                    return dotLL(S, right[i], right[j])
                i, j = min(i, j), max(i, j)
                return dotLR(left[i], right[j])
            f = R(1)
            for i in range(1, 6):
                for j in range(i + 2, 6):
                    F = sum((sp.prod([ys[n] for n in range(l, j + 1)], start=R(1)) for l in range(i + 2, j + 1)), R(0))
                    x, term, power = 2*pdot(i, j), R(1), R(1)
                    F = cut(F)
                    for n in range(1, 5):   # (1+F)^x
                        term = cut(term*F)
                        power = power*(x - (n - 1))*qq(Q(1, n))
                        if not term:
                            break
                        f_add = power*term
                        acc = f_add if n == 1 else acc + f_add
                    f = cut(f*(1 + acc))
            coeff = {}
            for m, v in f.items():
                if m[:3] == (la, 2, lb):
                    coeff[m[3:]] = coeff.get(m[3:], 0) + v
            # rotation average over the relative orientation of the two sides
            pair = {2: ("3", "4"), 3: ("3", "k"), 4: ("k", "4"), 5: ("k", "k")}
            lsp = {("3", "3"): L["s33"], ("3", "k"): L["s3k"], ("k", "k"): L["skk"]}
            rsp = {("4", "4"): S["s33"], ("4", "k"): S["s3k"], ("k", "k"): S["skk"]}
            tot = R(0)
            for m, v in coeff.items():
                cross = [i for i in range(2, 6) for _ in range(m[i])]
                base = kl**m[0] * kr**m[1] * v
                if not cross:
                    tot += base
                elif len(cross) == 2:
                    a, b = pair[cross[0]], pair[cross[1]]
                    tot += base * lsp[tuple(sorted((a[0], b[0])))] * rsp[tuple(sorted((a[1], b[1])))] * qq(Q(1, Dv - 1))
                else:
                    assert len(cross) == 1
            for m, v in tot.items():
                res[(la, m[3], lb, m[4])] = v
    keys = [(0, 0), (1, 0), (1, 1)]
    return sp.Matrix(3, 3, lambda i, j: sp.Rational(str(res.get(keys[i] + keys[j], 0))))


def cmd_direct():
    """Compare the closed Gram matrix with the direct expansion at exact points."""
    g = gram([phiphi(), state(1, 0), state(1, 1)])
    for cv, Dv in ((Q(1), 4), (Q(1), 10), (Q(1, 2), 5), (Q(4, 3), 6), (Q(1, 7), 26), (Q(5, 2), 3)):
        a, b = direct(cv, Dv), g.subs({c: cv, D: Dv})
        print(cv, Dv, "equal" if a == b else ("DIFFERENT", a, b), "det", a.det())
        assert a == b


if __name__ == "__main__":
    {"gram": cmd_gram, "moments": cmd_moments, "twist": cmd_twist, "direct": cmd_direct}[sys.argv[1]]()
