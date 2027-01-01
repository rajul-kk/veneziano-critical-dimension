"""Critical dimension D_c(m^2)=min(D2,D3,D4,D5) of the Veneziano amplitude with external mass m^2. usage: dc.py"""
from mpmath import mp, mpf, sqrt, findroot, inf
mp.dps = 25

def _root(A, B, C):
    """Smaller root in d of A d(d+2) + B (d+2) + C, or inf if there is none."""
    p, q = 2*A + B, 2*B + C
    disc = p*p - 4*A*q
    return (-p - sqrt(disc))/(2*A) if disc >= 0 else inf

def branches(mu):
    """D at which the scalar (j=0) coefficient of level 2, 3, 4, 5 first vanishes."""
    b = (1 + mpf(mu))/2
    a = lambda n: (mpf(n) + 3)/2 - 3*b
    d2 = 4*a(2)**2/(1 - 4*b*b) if b < mpf(1)/2 else inf
    d3 = 3*a(3)**2/(1 - b*b)
    d4 = _root((b*b - mpf(1)/4)*(b*b - mpf(9)/4), (6*b*b - mpf(5)/2)*a(4)**2, 3*a(4)**4) if b < mpf(1)/2 else inf
    d5 = _root((1 - b*b)*(4 - b*b), (10*b*b - 15)*a(5)**2, 15*a(5)**4)
    return {2: d2 + 1, 3: d3 + 1, 4: d4 + 1, 5: d5 + 1}

def dc(mu):
    return min(branches(mu).values())

def crossings():
    """m^2 at which the binding level changes 2->4->5->3."""
    f = lambda i, j, x: findroot(lambda m: branches(m)[i] - branches(m)[j], x)
    return [f(2, 4, -0.525), f(4, 5, -0.516), f(5, 3, -0.39)]

if __name__ == "__main__":
    for m in crossings():
        print("switch at m^2 =", mp.nstr(m, 12), " D =", mp.nstr(dc(m), 12))
    for m in (-1, -0.75, -0.5, -0.25, 0, mpf(1)/3):
        print("m^2 =", mp.nstr(mpf(m), 5), " D_c =", mp.nstr(dc(m), 10))
