"""lem:regionT random construction, and the entire function that defeats lem:zero when discs fill a strip. Usage: python check2.py"""
import numpy as np
from mpmath import mp, quad, exp, mpc, inf, pi
rng=np.random.default_rng(1)
g=np.diag([1.]*4+[-1.]*4)   # V=(4,4); full space adds q.qt=1
dot=lambda x,y:x@g@y
def vec(cons,norm,N=8):
    """random real v in V with v.x=c for (x,c) in cons and v^2=norm"""
    A=np.array([x@g for x,_ in cons]) if cons else np.zeros((0,N)); c=np.array([k for _,k in cons])
    while True:
        v0=(np.linalg.pinv(A)@c if cons else np.zeros(N)); 
        ns=np.linalg.svd(A)[2][len(cons):] if cons else np.eye(N)
        a,b=ns.T@rng.normal(size=ns.shape[0]),ns.T@rng.normal(size=ns.shape[0])
        # v0+a+t b
        w=v0+a; co=[dot(b,b),2*dot(w,b),dot(w,w)-norm]; d=co[1]**2-4*co[0]*co[2]
        if d>0: return w+(-co[1]+d**.5)/(2*co[0])*b
bad=0
for m in (2,3,4):
  for rest in (0,1):
    for _ in range(50):
        M2=rng.integers(0,4,size=m+2).astype(float); P2,Q2=50+rng.random(),70+rng.random()
        ga=np.append(rng.random(m-1)+.1,0); ga[-1]=-ga.sum(); de=np.append(rng.random(m-1)+.1,0); de[-1]=-de.sum()
        v=[vec([],-M2[r]-2*ga[r]*de[r]) for r in range(m-1)]
        S0=sum(v); target=Q2 if rest else P2
        n=-M2[m-1]-2*ga[-1]*de[-1]; x=vec([(S0,(target-dot(S0,S0)-n)/2)],n); v.append(x); S=S0+x
        l=vec([(S,(P2-Q2)/2)],0.) if rest else np.zeros(8)
        P=-(S+l); vj=vec([(P,(P2+(-M2[-1]-2)-(-M2[-2]-2))/2)],-M2[-1]-2); vi=P-vj
        chk=[dot(P,P)-P2,dot(P+l,P+l)-target,dot(vi,vi)+2+M2[-2],dot(vj,vj)+2+M2[-1],dot(l,l)]
        bad=max(bad,max(map(abs,chk)))
print("regionT: worst constraint violation",bad)
# f(z)=1/(2 pi i) int_L e^{e^t}/(t-z) dt, L around {Re t>0,|Im t|<pi}: entire, O(1/z) outside the half strip
mp.dps=20
def f(z):
    F=lambda t:exp(exp(t))/(t-z)
    return (quad(lambda x:F(mpc(x,-pi)),[4,2,0])+quad(lambda y:F(mpc(0,y))*1j,[-pi,0,pi])+quad(lambda x:F(mpc(x,pi)),[0,2,4]))/(2j*pi)
for z in (mpc(-50),mpc(-200),mpc(0,50),mpc(0,200),mpc(50,8),mpc(200,8)): print("|z f(z)| at",mp.nstr(z,4),mp.nstr(abs(z*f(z)),6))
print("|f(z)| inside: growth of e^{e^z} at z=2.5, 3:",[mp.nstr(abs(exp(exp(x))),4) for x in (2.5,3)])
