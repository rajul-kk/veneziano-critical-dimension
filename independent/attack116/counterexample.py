"""W_w = {r norm 2 in II_{10,2} : r.w even}, w a root: closed under reflections, density 32/63. Usage: python counterexample.py"""
from itertools import product
import numpy as np, random
sw=np.array([1,0,3,2,5,4,7,6,9,8,11,10])
X=np.array(list(product((0,1),repeat=12))); q=(X[:,::2]*X[:,1::2]).sum(1)%2; R=X[q==1]
w=R[0]; S=R[(R@w[sw])%2==0]; keys={tuple(r) for r in S}
assert all(tuple((a+(a@b[sw])*b)%2) in keys for a in S for b in random.sample(list(S),60))
print('density',len(S),'/',len(R),'closed under reflections; 1024/2016 = 256/504:',1024*504==2016*256)
# E8 roots; image at a cusp with w in Lambda^perp: roots q with q.w even
E=[2*np.array(v) for v in []]
for i in range(8):
    for j in range(i):
        for a in (2,-2):
            for b in (2,-2):
                v=[0]*8; v[i]=a; v[j]=b; E.append(np.array(v))
E+= [np.array(s) for s in product((1,-1),repeat=8) if np.prod(s)==1]
E=np.array(E); assert len(E)==240                 # coordinates doubled, products divided by 4
w=E[0]; T=E[(E@w//4)%2==0]; print('images at such a cusp:',len(T),'(E7+A1 = 126+2)')
def tr(A): return A.T@A/4                          # must be a multiple of 1 (squares identity)
print('sum (q.x)^2: eigenvalues',sorted(set(np.round(np.linalg.eigvalsh(tr(T)/2),6))),'-> not proportional to x^2')
u=np.random.default_rng(1).normal(size=(8,2)); a,b=np.linalg.qr(u)[0].T; z=a+1j*b
print('sum (q.u)^6 at null u: all E8',abs(((E/2@z)**6).sum()).round(9),' E7+A1',abs(((T/2@z)**6).sum()).round(4),'-> violates the F^4 identity')
