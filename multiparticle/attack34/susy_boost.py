"""Steps 4-5 in 4D N=4. Legs of an adjacent pair are boosted with P fixed, eta fixed (states co-rotate). Growth exponent in z of the largest component."""
import numpy as np, itertools
rng=np.random.default_rng(5)
def kin(n):
    l,t=[rng.normal(size=(n,2))+1j*rng.normal(size=(n,2)) for _ in 'ab']; t[:2]=-np.linalg.solve(l[:2].T,l[2:].T@t[2:]); return l,t
def boost(l,t,pair,z,G):
    i=list(pair); L=G@np.diag([z**.5,z**-.5])@np.linalg.inv(G); Pm=l[i].T@t[i]; Lt=np.linalg.inv(Pm)@np.linalg.inv(L)@Pm
    l,t=l.copy(),t.copy(); l[i]=l[i]@L.T; t[i]=t[i]@Lt; return l,t
br=lambda a,b:a[0]*b[1]-a[1]*b[0]
def forms(rows):                         # wedge of the rows as an antisymmetric form: all minors
    k,n=rows.shape; return np.array([np.linalg.det(rows[:,c]) for c in itertools.combinations(range(n),k)])
def ten4(v): return np.einsum('a,b,c,d->abcd',v,v,v,v)
def mhv(l,t):
    n=len(l); return ten4(forms(l.T))/np.prod([br(l[i],l[(i+1)%n]) for i in range(n)])
def nmhv(l,t):
    n=len(l); x=lambda i,j:sum((np.outer(l[k%n],t[k%n]) for k in range(i,j if j>i else j+n)),np.zeros((2,2),complex))
    eps=np.array([[0,1],[-1,0]]); th=lambda i,j:np.array([[l[k,a]*(k in {q%n for q in range(i,j if j>i else j+n)}) for k in range(n)] for a in (0,1)])
    r=0; out=0
    for s in range(2,n-1):
        for u in range(s+2,n):                      # R_{r;s u}, r = leg 0
            xrs,xsu,xru,xus=x(r,s),x(s,u),x(r,u),-x(s,u)
            L1=(l[r]@eps@xrs)@eps@xsu.T; L2=(l[r]@eps@xru)@eps@xus.T     # <r|x_rs x_su| , <r|x_ru x_us|
            Xi=L1@eps@th(r,u)*1.0+L2@eps@th(r,s)*1.0
            xsq=np.linalg.det(xsu)
            den=xsq*br(L1,l[u])*br(L1,l[u-1])*br(L2,l[s])*br(L2,l[s-1])
            out=out+br(l[s],l[s-1])*br(l[u],l[u-1])/den*ten4(forms(np.vstack([l.T,Xi])))
    return out/np.prod([br(l[i],l[(i+1)%n]) for i in range(n)])
sq=lambda t,i,j:br(t[i],t[j])
def expo(fn,n,pair,zs=(3e2,3e4)):
    l,t=kin(n); G=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)); v=[np.abs(fn(*boost(l,t,pair,z,G))).max() for z in zs]; return np.log(v[1]/v[0])/np.log(zs[1]/zs[0])
def cyc(l,t,fn,k):                       # relabel to test cyclic invariance of the NMHV superamplitude (component check of the formula)
    return fn(np.roll(l,-k,0),np.roll(t,-k,0))
s=lambda l,t,i,j:br(l[i],l[j])*sq(t,i,j)
cts={'F^4':(4,lambda l,t:ten4(forms(l.T))*sq(t,2,3)**2/br(l[0],l[1])**2),'D^2F^4 (x s13)':(4,lambda l,t:ten4(forms(l.T))*sq(t,2,3)**2/br(l[0],l[1])**2*s(l,t,0,2)),
 '5pt d8(Q)[12][23][34][45][51]':(5,lambda l,t:ten4(forms(l.T))*np.prod([sq(t,i,(i+1)%5) for i in range(5)])),
 '6pt d8(Q) prod_A([12]eta3+cyc)':(6,lambda l,t:ten4(forms(np.vstack([l.T,[[sq(t,1,2),sq(t,2,0),sq(t,0,1),0,0,0]]]))))}
if __name__=='__main__':
    l,t=kin(6); a=nmhv(l,t); b=cyc(l,t,nmhv,1); print('NMHV cyclicity: max|A| ratio',np.abs(a).max()/np.abs(b).max())
    for n in (4,5,6,7): print('SYM MHV n',n,[round(expo(mhv,n,(i,(i+1)%n)),3) for i in range(n)])
    print('SYM NMHV n 6',[round(expo(nmhv,6,(i,(i+1)%6)),3) for i in range(6)])
    for k,(n,fn) in cts.items(): print(k,{(i+1,(i+1)%n+1):round(expo(fn,n,(i,(i+1)%n)),3) for i in range(n)})
    # real (2,2) kinematics with s_ij>0 for i,j in 3..n and both boost directions c_j,c'_j>0 for j<n
    for n in (4,5,6,7,8):
        ok=0
        for _ in range(200):
            m=n-2; x=np.sort(rng.uniform(0,1,m)); X=rng.uniform(x[-2],x[-1]); Y=x[-1]+rng.uniform(.1,1); w=rng.uniform(.5,1.5,m)
            h=(X-x)*(Y-x); w[-1]=(w[:-1]*h[:-1]).sum()/-h[-1]; l3=np.c_[np.ones(m),x]*w[:,None]; t3=np.c_[np.ones(m),x]; P=-(l3.T@t3)
            qp,qm=np.outer([1,X],[1,Y]),np.outer([1,Y],[1,X]); dot=lambda A,B:A[0,0]*B[1,1]+A[1,1]*B[0,0]-A[0,1]*B[1,0]-A[1,0]*B[0,1]
            P2=dot(P,P); k=np.sqrt(-P2/(2*dot(qp,qm))); qp,qm=k*qp,k*qm; p1,p2=(P+qp+qm)/2,(P-qp-qm)/2; pj=[np.outer(a,b) for a,b in zip(l3,t3)]
            good=abs(np.linalg.det(p1))+abs(np.linalg.det(p2))<1e-9 and P2>0 and abs(dot(P,qp))+abs(dot(P,qm))<1e-9
            good&=all(dot(a,b)>0 for a,b in itertools.combinations(pj,2)); c=[-dot(q,p) for q in (qp,qm) for p in pj[:-1]]; good&=(min(c)>0 or max(c)<0); ok+=good
        print('n',n,'real (2,2) points with all signs right:',ok,'of 200')
