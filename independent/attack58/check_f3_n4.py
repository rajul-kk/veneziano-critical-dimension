"""Theorem 35, n=4, D=4: Delta(++++) = c s_13 [12][34]/(<12><34>) (the F^3 amplitude). KK, BCJ, growth, and which component of s_12=0 carries a pole. Usage: check_f3_n4.py"""
import numpy as np
r = np.random.default_rng(3); C = lambda *s: r.normal(size=s)+1j*r.normal(size=s)
a = lambda X, i, j: X[i, 0]*X[j, 1]-X[i, 1]*X[j, 0]
def solve_lt(L, lt):              # fix lt[2], lt[3] by momentum conservation
    P = -(np.outer(L[0], lt[0])+np.outer(L[1], lt[1])); lt = lt.copy()
    lt[2:4] = np.linalg.solve(np.array([L[2], L[3]]).T, P); return lt
def S(L, T, i, j): return a(L, i, j)*a(T, i, j)
def Y(L, T): return a(T, 0, 1)*a(T, 2, 3)/(a(L, 0, 1)*a(L, 2, 3))
def Delta(L, T, o): return S(L, T, o[0], o[2])*a(T, o[0], o[1])*a(T, o[2], o[3])/(a(L, o[0], o[1])*a(L, o[2], o[3]))
L = C(4, 2); T = solve_lt(L, C(4, 2))
A = lambda *o: Delta(L, T, o)
print("KK", abs(A(0,1,2,3)+A(1,0,2,3)+A(1,2,0,3)), "BCJ", abs(S(L,T,0,1)*A(0,1,2,3)-S(L,T,0,2)*A(0,2,1,3)))
def rot(L, T, i, j, z):           # boost of legs i, j with p_i+p_j fixed, in SL2 acting on the doublet (i, j)
    G = C0 @ np.diag([z, 1/z]) @ np.linalg.inv(C0); L, T = L.copy(), T.copy()
    L[[i, j]] = G @ L[[i, j]]; T[[i, j]] = np.linalg.inv(G).T @ T[[i, j]]; return L, T
C0 = C(2, 2)
for pair, name in (((0, 1), "adjacent"), ((0, 2), "non-adjacent")):
    v = [abs(Delta(*rot(L, T, *pair, z), (0,1,2,3))) for z in (1e2, 1e3)]   # s_1j ~ z^2 here
    print(name, "power of boost parameter", np.log10(v[1]/v[0])/2)
for e in (1e-3, 1e-5):
    L1 = L.copy(); L1[1] = 0.7*L[0]+e*C0[0]                        # <12> -> 0 only
    T1 = solve_lt(L1, C(4, 2)*0+T)
    # all <ij> -> 0 : L_i = x_i l + e*..
    x = np.array([1, .7, -1.3, .4]); L2 = np.outer(x, L[0])+e*L; T2 = T.copy()
    # choose lt with sum x_i lt_i = O(e): solve on the exact space
    n = np.linalg.svd(L2.T)[2].conj()[2:]; T2 = (n.T.conj().T @ np.eye(4)).T if False else n.T @ C0
    assert np.abs(L2.T @ T2).max() < 1e-9
    print("e", e, "<12>=0: s12 %.1e |Delta| %.2e ; all <ij>=0: s12,s13 %.1e %.1e |Delta| %.2e" % (abs(S(L1,T1,0,1)), abs(Delta(L1,T1,(0,1,2,3))), abs(S(L2,T2,0,1)), abs(S(L2,T2,0,2)), abs(Delta(L2,T2,(0,1,2,3)))))
