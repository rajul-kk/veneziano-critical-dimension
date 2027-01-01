"""Four massless vectors, D = 4 helicities, for Theorem 18: python fourvector.py [top level]

A(1-2-3+4+) = <12>^2[34]^2 F(S,T), A(1-2+3-4+) = <13>^2[24]^2 G(S,T); poles at S, T = N, F ~ S^(T-1) at fixed T.
"""
import sys
from fractions import Fraction as Q
from math import factorial


def rising(shift, n):
    """(y + shift)_n as a coefficient list in y."""
    p = [Q(1)]
    for k in range(n):
        p = [(p[i]*(shift + k) if i < len(p) else 0) + (p[i-1] if i else 0) for i in range(len(p) + 1)]
    return p


def gam(shift, n):
    """(shift)_n."""
    out = Q(1)
    for k in range(n):
        out *= shift + k
    return out


def jacobi(p, N, a, b):
    """Coefficients of p(y), y = -N(1-x)/2, on the Jacobi polynomials P_k^(a,b)(x)."""
    p = [c*(-N)**i for i, c in enumerate(p)]                        # powers of u = (1-x)/2
    out = [Q(0)]*len(p)
    for k in range(len(p) - 1, -1, -1):                             # P_k = (a+1)_k/k! 2F1(-k, k+a+b+1; a+1; u)
        c = [gam(Q(a + 1), k)/factorial(k)]
        for i in range(k):
            c.append(c[-1]*(i - k)*(k + a + b + 1 + i)/((a + 1 + i)*(i + 1)))
        out[k] = p[k]/c[k]
        p = [x - out[k]*y for x, y in zip(p, c)]
    return out


def second(betas):
    """Second divided difference in 1/(beta+1)."""
    u = [Q(1)/(b + 1) for b in betas]
    return [1/((u[i] - u[i-1])*(u[i] - u[i-2])) for i in range(3)]


# Tower (b, p): S-poles (T+b)_{N-1+p}/(b+1)_{N-1+p}, N >= 1-p; T-poles (S+b+p)_{N-1}/(b+1)_{N-1}, N >= 1.
# F0 is a sum of (weight, b, p) in which the poles at S = -1 and 0 cancel; G0 is a multiple of the tower (2, 0).
F0 = [(w, b, 2) for w, b in zip(second((3, 4, 5)), (3, 4, 5))] + [(Q(60), 3, 1), (Q(-60), 4, 1), (Q(80), 2, 0)]
G0 = Q(200)
# phi exchange alone: residue 1 at S = -1 and none at S = 0
PHI = [(Q(-2), 1, 2), (Q(3), 2, 2), (Q(-1), 1, 1)]


def poly(terms, N, channel):
    """Residue polynomial at S = N (channel 0) or at T = N (channel 1)."""
    out = [Q(0)]*(N + 2)
    for w, b, p in terms:
        n = N - 1 + p*(channel == 0)
        if n >= 0:
            for i, c in enumerate(rising(b + p*(channel == 1), n)):
                out[i] += w*c/gam(b + 1, n)
    return out


def level(N):
    """Exact test of one level: F0 > 0 on every spin 0..N+1, G0 > 0 on 2..N+1, and max |F0 in T|/G0."""
    f = jacobi(poly(F0, N, 0), N, 0, 0)
    b = jacobi(poly(F0, N, 1)[:N], N, 4, 0)
    c = jacobi(poly([(G0, 2, 0)], N, 0)[:N], N, 0, 4)
    return min(f) > 0, min(c) > 0, float(max(abs(x)/y for x, y in zip(b, c)))


def crossing(terms, S, T):
    """Relative difference of the S-pole sum and the T-pole sum, S, T < -1."""
    from mpmath import gammaprod as r, inf, mp, mpf, nsum
    mp.dps = 25
    S, T = mpf(S), mpf(T)
    v = [(mpf(w.numerator)/w.denominator, b, p) for w, b, p in terms]
    s = nsum(lambda N: sum(w*r([T+b+N-1+p, b+1], [T+b, b+N+p]) for w, b, p in v)/(N - S), [1, inf])
    t = nsum(lambda N: sum(w*r([S+b+p+N-1, b+1], [S+b+p, b+N]) for w, b, p in v)/(N - T), [1, inf])
    return float(s/t - 1)


if __name__ == '__main__':
    from concurrent.futures import ProcessPoolExecutor
    top = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    print('F0 at S = -1, 0 (must vanish):', any(poly(F0, -1, 0)), any(poly(F0, 0, 0)))
    print('PHI at S = -1, 0 (must be 1 and 0):', poly(PHI, -1, 0)[0], any(poly(PHI, 0, 0)))
    for S, T in ((-2.4, -1.6), (-3.3, -2.2), (-4.1, -3.3)):
        print(f'crossing error at ({S}, {T}): F0 {crossing(F0, S, T):.0e}, G0 {crossing([(G0, 2, 0)], S, T):.0e}')
    with ProcessPoolExecutor(4) as pool:
        out = list(pool.map(level, range(top, 0, -1)))[::-1]
    print(f'levels 1..{top}: F0 > 0 {all(x[0] for x in out)}, G0 > 0 {all(x[1] for x in out)}, max |F0 in T|/G0 = {max(x[2] for x in out):.3f}, last {out[-1][2]:.3f}')
    print('levels where F0 fails:', [i + 1 for i, x in enumerate(out) if not x[0]])
