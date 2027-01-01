"""g_n(q^2) in the bosonic string (two tachyons in place of two gluons), large n. Usage: python -X utf8 toy_g.py d(space dims, 25 or 9) n,n,... lam|fix values
Vertex (K.dX)^(1-q^2) exp(i k_R.X), Gram matrix = level-n residue of the four-tachyon tree, projection by harmonics of SO(d)."""
import sys, numpy as np, mpmath as mp, gmpy2
from scipy.special import roots_jacobi
d = int(sys.argv[1]); mode = sys.argv[3]; vals = sys.argv[4].split(',')
def setp(p): mp.mp.prec = p; gmpy2.get_context().precision = p
R = lambda x: gmpy2.mpfr(mp.nstr(mp.mpf(x), int(mp.mp.prec*.31)))
def geg(L, a, x):
    """C_0..C_L of index a at x"""
    o = [x*0+1, 2*a*x]
    for l in range(2, L+1): o.append((2*x*(l+a-1)*o[-1]-(l+2*a-2)*o[-2])/l)
    return o[:L+1]
def quad(k, a):
    """Gauss nodes, weights (sum 1) for (1-x^2)^(a-1/2)"""
    x = [mp.mpf(float(t)) for t in roots_jacobi(k, a-.5, a-.5)[0]]; w = []
    for i, c in enumerate(x):
        for _ in range(7):
            C = geg(k, mp.mpf(a), c); D = (-k*c*C[k]+(k+2*mp.mpf(a)-1)*C[k-1])/(1-c*c); c -= C[k]/D
        C = geg(k, mp.mpf(a), c); D = (-k*c*C[k]+(k+2*mp.mpf(a)-1)*C[k-1])/(1-c*c); x[i] = c; w.append(1/((1-c*c)*D*D))
    s = sum(w); return np.array([R(c) for c in x], dtype=object), np.array([R(t/s) for t in w], dtype=object)
def run(n, qs):
    setp(120+12*n); M2 = R(n-1); M = gmpy2.sqrt(M2); kap = gmpy2.sqrt(M2/4+1); a = d/2-1
    x, wx = quad(n+2, a); y, wy = quad(n+2, a-.5)
    def coef(E):
        o = E*0+1
        for k in range(n): o = o*(E+k)/(k+1)      # [w^n](1-w)^-E
        return o
    G = coef(-M2/2+2*kap*kap*x); C = geg(n, R(a), x); g0 = [(wx*c*c).sum() for c in C]
    c = [(wx*G*C[l]).sum()/C1/1 for l, C1 in zip(range(n+1), geg(n, R(a), R(1)))]   # Funk-Hecke eigenvalue
    cm = max(c); X = x[:, None]; Y = y[None, :]; sx = gmpy2.mpfr(1)*np.vectorize(gmpy2.sqrt, otypes=[object])(1-x*x); out = []
    H = {}
    for k in range(n+1):
        h = geg(n-k, R(a+k), x); H[k] = [(t*sx**k, None) for t in h]
    Cy = geg(n, R(a-.5), y); ny = [(wy*t*t).sum() for t in Cy]
    for q2 in qs:
        q2 = R(q2); q = gmpy2.sqrt(q2); J = 1-q2; a0 = (n-q2)/(2*M)
        E = 2*(-a0*M/2+kap*(a0*X+q*sx[:, None]*Y))+J; Kd = (R(1)/2+kap*X/M)*np.ones_like(Y)
        A = [E*0+1]; B = [E*0+1]
        for k in range(1, n+1): A.append(A[-1]*(E+k-1)/k); B.append(-B[-1]*Kd*(J-k+1)/k)
        f = sum(A[k]*B[n-k] for k in range(n+1)); fl = [R(0)]*(n+1)
        for k in range(n+1):
            fk = f@(wy*Cy[k])
            for i, (h, _) in enumerate(H[k]): fl[k+i] += (wx*h*fk).sum()**2/((wx*h*h).sum()*ny[k])
        N = R(mp.gamma(n+2*mp.mpf(str(q2)))/mp.factorial(n)/mp.gamma(2*mp.mpf(str(q2))))
        eps = cm*R(2)**(-60-6*n)
        part = [fl[l]/c[l]/N if c[l] > eps else R(0) for l in range(n+1)]; leak = max([float(fl[l]/max(fl)) for l in range(n+1) if c[l] <= eps]+[0])
        out.append((float(sum(part)), leak, float(sum(l*p for l, p in enumerate(part))/sum(part))))
    return out, float(min(c)/cm)
if __name__ == '__main__':
    prev = None
    for n in map(int, sys.argv[2].split(',')):
        o, cmin = run(n, [mp.mpf(v)*(n if mode == 'lam' else 1) for v in vals])
        s = ' '.join('%s: %.6g' % (v, g[0]) + (' (%.2f)' % (-np.log(g[0]/p[0])/np.log(n/prev[0])) if prev else '') + ' <l>%.1f' % g[2] for v, g, p in zip(vals, o, prev[1] if prev else o))
        print('d', d, 'n', n, mode, s, '| leak %.0e min c_l/max %.0e' % (max(g[1] for g in o), cmin), flush=True); prev = (n, o)
