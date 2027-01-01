"""Headline test: f = Yang-Mills single traces + c * sum of all three double traces * P(s,t,u), P = open-superstring four-photon function. Massive coloured states, no graviton? Usage: check_ym_plus_photon.py"""
import mpmath as mp
import numpy as np
from scipy.special import eval_gegenbauer, roots_gegenbauer
def P(s, t, u):
    f = lambda a, b: mp.gamma(-a)*mp.gamma(-b)/mp.gamma(1-a-b)
    return -(f(s, t)+f(t, u)+f(u, s))
e = mp.mpf(10)**-8
print("massless poles: s*P at s->0", [mp.nstr(e*P(e, t, -t-e), 4) for t in (-.3, -.71)])
al = 3.5
for m in range(1, 13):                       # residue at s = m of P as r/(m-s), in D = 10
    x, w = roots_gegenbauer(m+4, al); t = m*(x-1)/2
    r = np.array([float(mp.re((mp.mpf(m)-(m+e))*P(m+e, mp.mpf(a)+e/3, -m-e-mp.mpf(a)-e/3))) for a in t])
    c = [(w*r*eval_gegenbauer(l, al, x)).sum()/(w*eval_gegenbauer(l, al, x)**2).sum() for l in range(m+3)]
    print("level", m, "partial waves", np.array([0 if abs(v) < 1e-6*max(map(abs, c)) else v for v in c]).round(6))
print("softness |P| on |s|=Lambda+1/2 (worst phase):")
for t in (-.4, 0):
    print("t", t, [mp.nstr(max(abs(P(L*mp.expjpi(a), mp.mpf(t)+(1e-7 if t == 0 else 0), -L*mp.expjpi(a)-t)) for a in np.linspace(0.0, 2, 41)), 4) for L in (10.3, 40.3, 160.3)])
def T(N):
    G = []
    for i in range(N):
        for j in range(i):
            for z in (1, 1j):
                M = np.zeros((N, N), complex); M[i, j], M[j, i] = z, np.conj(z); G.append(M/2**.5)
    for k in range(1, N): G.append(np.diag([1.]*k+[-k]+[0]*(N-k-1)).astype(complex)/(k*(k+1))**.5)
    return np.array(G)
g = T(4); d = len(g); I = np.eye(d)
f = np.einsum('aij,bjk,cki->abc', g, g, g); f = (f-f.transpose(1, 0, 2)).imag
C = sum(np.einsum(q, I, I) for q in ('ab,cd->abcd', 'ad,bc->abcd', 'ac,bd->abcd')).reshape(d*d, d*d)
A = f.reshape(d*d, d)/np.sqrt((f**2).sum()/d); D3 = np.einsum('aij,bjk,cki->abc', g, g, g).real; D3 = (D3+D3.transpose(1, 0, 2)); D3 = D3.reshape(d*d, d); D3 = D3/np.sqrt((D3**2).sum()/d)
print("colour eigenvalues of the massive states", np.unique(np.linalg.eigvalsh(C).round(8)), "| on symmetric adjoint", np.unique(np.diag(D3.T@C@D3).round(8)), "| on antisymmetric adjoint", np.unique(np.diag(A.T@C@A).round(8)))
