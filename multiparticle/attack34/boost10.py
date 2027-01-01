"""Step 4 in 10D: legs of a pair and their polarisations rotated together by SO(10,C), P fixed. Growth exponent of Yang-Mills (Berends-Giele) and t8F^4."""
import numpy as np, itertools
rng=np.random.default_rng(2); D=10; d=lambda a,b:a@b; c=lambda m:rng.normal(size=m)+1j*rng.normal(size=m)
def null(orth):                               # random null vector orthogonal to the given ones
    N=np.linalg.svd(np.array(orth))[2][len(orth):].conj().T if orth else np.eye(D); u,v=N@c(N.shape[1]),N@c(N.shape[1])
    return u+v*np.roots([d(v,v),2*d(u,v),d(u,u)])[0]
def kin(n):
    k=[null([]) for _ in range(n-2)]; P=-sum(k); q=null([]); a=d(P,P)/(2*d(P,q)); p1=a*q; k=[p1,P-p1]+k
    e=[]
    for p in k: v=c(D); w=c(D); e.append(v-w*d(v,p)/d(w,p))
    return k,e
def boost(k,e,i,j,z):
    P=k[i]+k[j]; r=k[i]-k[j]; m=null([P,r]); w=c(D); O=np.array([P,r,m]); 
    u=np.linalg.svd(O)[2][3:].conj().T; w=u@c(u.shape[1]); r2=d(r,r); w=w/np.sqrt(d(w,w)+0j)*np.sqrt(-r2+0j)   # w.w=-r.r, w perp P,r
    qp,qm=(r+w)/2,(r-w)/2; N=d(qp,qm); L=lambda v:v+(z-1)*qp*d(v,qm)/N+(1/z-1)*qm*d(v,qp)/N
    k,e=list(k),list(e)
    for a in (i,j): k[a]=L(k[a]); e[a]=L(e[a])
    return k,e
def ym(k,e):
    n=len(k); J={(i,i+1):e[i] for i in range(n-1)}; K=lambda i,j:sum(k[i:j])
    for L in range(2,n):
        for i in range(n-L):
            j=i+L; v=0
            for m in range(i+1,j):
                a,b,p,q=J[i,m],J[m,j],K(i,m),K(m,j); v=v+2*d(q,a)*b-2*d(p,b)*a+(p-q)*d(a,b)
            for m in range(i+1,j-1):
                for l in range(m+1,j): a,b,g=J[i,m],J[m,l],J[l,j]; v=v+2*b*d(a,g)-a*d(b,g)-g*d(a,b)
            J[i,j]=v/d(K(i,j),K(i,j)) if L<n-1 else v
    return d(J[0,n-1],e[-1])
def t8(k,e):
    f=[np.outer(p,x)-np.outer(x,p) for p,x in zip(k,e)]; t=lambda *a:np.trace(np.linalg.multi_dot([f[i] for i in a]))
    return t(0,1,2,3)+t(0,2,1,3)+t(0,1,3,2)-(t(0,1)*t(2,3)+t(0,2)*t(1,3)+t(0,3)*t(1,2))/4
def expo(fn,n,i,j,zs=(1e2,1e3)):
    k,e=kin(n); st=rng.bit_generator.state; v=[]
    for z in zs: rng.bit_generator.state=st; v.append(abs(fn(*boost(k,e,i,j,z))))
    return round(float(np.log(v[1]/v[0])/np.log(zs[1]/zs[0])),2)
k,e=kin(5); g=list(e); g[2]=k[2]; print('gauge check n=5: %.1e'%abs(ym(k,g)/ym(k,e)))
k,e=kin(4); g=list(e); g[2]=k[2]; print('gauge check t8F4: %.1e'%abs(t8(k,g)/t8(k,e)))
for n in (4,5,6,7): print('YM n',n,'pairs (1,2),(2,3),..:',[expo(ym,n,i,i+1) for i in range(n-1)],' non-adjacent (1,3):',expo(ym,n,0,2))
print('t8F4',[expo(t8,4,i,i+1) for i in range(3)])
for seed in range(4):
    rng=np.random.default_rng(100+seed); print('seed',seed,'YM (1,2) at |z| 1e3..1e5: n=7',expo(ym,7,0,1,(1e3,1e5)),' n=8',expo(ym,8,0,1,(1e3,1e5)))
rng=np.random.default_rng(50); print('YM n 8 all adjacent pairs, |z| 1e3..1e5:',[expo(ym,8,i,i+1,(1e3,1e5)) for i in range(7)])
