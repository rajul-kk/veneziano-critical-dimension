"""Independent check of Prop 4.1, the rank lists and Lemma 6.2 ratios. Usage: python check.py"""
import numpy as np
from itertools import combinations, product
from fractions import Fraction as Fr
rng=np.random.default_rng(1)
# operators act on functions f(g)=phi(g^{-1}Q); right derivative along X: Q -> -X Q
for k in range(1,7):
    n=5; D=n+2*k; eta=np.diag([1.]*(n+k)+[-1.]*k)
    w=lambda a,b: np.outer(a,eta@b)-np.outer(b,eta@a)
    a=rng.normal(size=n); b=rng.normal(size=n); b-=a*(a@b)/(a@a); b*=np.linalg.norm(a)/np.linalg.norm(b)
    u=np.zeros(D,complex); u[:n]=a+1j*b
    I=np.eye(D); Q=rng.normal(size=D)
    # generic test function: f(Q)=(Q.u)^4 * h(Q_R), h arbitrary polynomial-exponential, and Coulomb potential
    c=rng.normal(size=k)
    def second(X,h,gr,he):  # X X [ (Q.u)^4 h(Q_R) ]
        v=-X@Q; v2=X@X@Q; l=eta@u
        A,A1,A2=Q@l,v@l,v2@l; R,R1,R2=Q[-k:],v[-k:],v2[-k:]
        g,g1=A**4,4*A**3*A1; g2=12*A*A*A1**2+4*A**3*A2
        return g2*h+2*g1*(gr@R1)+g*(R1@he@R1+gr@R2)
    R=Q[-k:]; r=np.linalg.norm(R)
    H=[(np.exp(c@R),c*np.exp(c@R),np.outer(c,c)*np.exp(c@R))]
    H.append((-np.log(r),-R/r**2,-np.eye(k)/r**2+2*np.outer(R,R)/r**4) if k==2 else
             (r**(2-k),(2-k)*r**(-k)*R,(2-k)*(r**(-k)*np.eye(k)-k*r**(-k-2)*np.outer(R,R))))
    out=[]
    for h in H:
        d=sum(second(w(u,I[n+k+m]),*h) for m in range(k)); e=sum(second(w(u,I[n+m]+I[n+k+m]),*h) for m in range(k))
        out.append((abs(d-e)/(1+abs(d)),abs(d)))
    comm=max(np.abs(w(u,I[n+m]+I[n+k+m])@w(u,I[n+m])-w(u,I[n+m])@w(u,I[n+m]+I[n+k+m])).max() for m in range(k))
    print(k,"DD-EE generic %.1e, Coulomb DD %.1e, comm %.1e"%(out[0][0],out[1][1],comm))
for k in range(1,7):
    print(k,sorted({N for N in range(4,17) for p in range(2**k+1) for s in range(2**k+1-p) if Fr(2*N+s)+Fr(64*p,2**k)==32}))
# F4, G2 ratios; B2 for k<=2
x=rng.normal(size=4)
lo=sum((x[i]+s*x[j])**6 for i,j in combinations(range(4),2) for s in(1,-1))
sh=sum(x**6)+sum((x@np.array((1,)+s)/2)**6 for s in product((1,-1),repeat=3))
print("F4",(lo+8*sh)/(x@x)**3)
t=.7; print("G2",[sum(np.cos(t+j*np.pi/3)**6 for j in range(3))+sum((3**.5*np.cos(t+np.pi/6+j*np.pi/3))**6 for j in range(3))/27 for t in(.1,.7)])
print("B2 k=1,2:",[(k,p,s) for k in(1,2) for p in range(2**k+1) for s in range(2**k+1) if s+64*p//2**k==8],[(p,s) for p in(0,1) for s in (0,1) if Fr(4,3)*(s+16*p)==8])
