"""Part of the state gluon + leading Regge exchange (momentum q) that two gluons can make, per level n, EXCHANGE.md. Needs gmpy2. Usage: python -X utf8 reggeon.py [levels, e.g. 3,4,6,8] [bits]

v_q = level-n part of exp(sqrt2 sum q.a_-p/p) psi^i|0> in light-cone gauge along the large momentum. Two-gluon states: direction n, polarisations; Gram matrix = level-n residue of the four-gluon tree. Only states invariant under the SO(7) that fixes q and the light-cone axis matter.
par: polarisation i along q. perp: orthogonal to q (free index, summed)."""
import sys,time,numpy as np,mpmath as mp
mp.mp.prec=PREC=int(sys.argv[2]) if len(sys.argv)>2 else 200
import gmpy2; gmpy2.get_context().precision=PREC
R=lambda x: gmpy2.mpfr(mp.nstr(mp.mpf(x),int(PREC*.31))) if isinstance(x,mp.mpf) else gmpy2.mpfr(x)
sq=np.vectorize(gmpy2.sqrt,otypes=[object])
def quad(k):
    """Gauss nodes for (1-c^2)^2 on [-1,1], total weight 1"""
    x,_=__import__('scipy.special',fromlist=['x']).roots_jacobi(k,2,2); out=[]
    def P(c):
        a,b=mp.mpf(1),5*c
        for j in range(2,k+1): a,b=b,((2*j+3)*c*b-(j+3)*a)/j
        return b,(-k*c*b+(k+4)*a)/(1-c*c)
    for c in x:
        c=mp.mpf(float(c))
        for _ in range(8): f,d=P(c); c-=f/d
        out.append(c)
    w=[1/((1-c*c)*P(c)[1]**2) for c in out]; s=sum(w); return [R(c) for c in out],[R(a/s) for a in w]
# vectors have 9 components: 0 = light-cone axis, 1 = q, 2.. = the seven others; u = axis 2 for bra, (c, s) in axes 2, 3 for ket
def states(pts,u,mode):
    """list of structures; each {i: [(eps1, eps2)]}, i = free index (None for par); vectors as lists of 9 arrays"""
    n9,nq=pts; ns=sq(1-n9*n9-nq*nq); Z=n9*0; rho=sq(1-n9*n9)
    vec=lambda a,b,w: [a,b]+[w*x for x in u]
    n=vec(n9,nq,ns); e=[vec(Z,ns/rho,-nq/rho),vec(rho,-n9*nq/rho,-n9*ns/rho)]
    # basis orthogonal to u inside the seven
    perp=[]
    c,s=u[0],u[1]
    perp.append([Z,Z]+[Z-s,Z+c]+[Z]*5)
    for j in range(2,7): perp.append([Z,Z]+[Z+(1 if k==j else 0) for k in range(7)])
    inv=[[(e[a],e[b])] for a in range(2) for b in range(2)]+[[(p,p) for p in perp]]
    if mode=='par': return n,[{0:x} for x in inv]
    out=[{i:[([u[i]*y for y in a],b) for a,b in x] for i in range(7) if not(isinstance(u[i],int) and u[i]==0)} for x in inv]
    for a in range(2):
        for sw in (0,1):
            d={}
            for i in range(7):
                E=[Z,Z]+[Z+(1 if k==i else 0)-u[i]*u[k] for k in range(7)]
                d[i]=[(E,e[a]) if sw==0 else (e[a],E)]
            out.append(d)
    return n,out
def dot(a,b):
    r=0
    for x,y in zip(a,b): r=r+x*y
    return r
def run(n,q2s,mode,npts,seed=1):
    """rank, number of states tried, kept part for each q^2, part of the overlaps the states do not explain (must be 0)"""
    rng=np.random.default_rng(seed); th=np.arccos(rng.uniform(-1,1,npts)); ph=rng.uniform(0,np.pi,npts)
    n9=np.array([R(x) for x in np.cos(th)],dtype=object); nq=np.array([R(x) for x in np.sin(th)*np.cos(ph)],dtype=object)
    cs,ws=quad(n//2+4)
    I=[1,0,0,0,0,0,0]
    A=states((n9[:,None],nq[:,None]),I,mode)
    ns=len(A[1]); G=np.zeros((ns*npts,ns*npts),dtype=object)+R(0)
    for c,w in zip(cs,ws):
        s=gmpy2.sqrt(1-c*c); B=states((n9[None,:],nq[None,:]),[c,s,0,0,0,0,0],mode)
        z=dot(A[0],B[0]); t=n*(z-1)/2; pol=w*t**0
        for k in range(1,n): pol=pol*(t+k)
        cache={}
        def D(a,b):
            key=(id(a),id(b))
            if key not in cache: cache[key]=dot(a,b)
            return cache[key]
        for i in range(ns):
            for j in range(ns):
                tot=0
                for f in A[1][i]:
                    if f not in B[1][j]: continue
                    if f>4: continue            # axes 5, 6 give the same as axis 4
                    mult=3 if f==4 else 1
                    if mode=='par': mult=1
                    for a1,a2 in A[1][i][f]:
                        for b1,b2 in B[1][j][f]:
                            x11,x12,x21,x22=D(a1,b1),D(a1,b2),D(a2,b1),D(a2,b2); n1,n2=D(A[0],b1),D(A[0],b2); m1,m2=D(a1,B[0]),D(a2,B[0]); aa,bb=D(a1,a2),D(b1,b2)
                            w44=(x11*x22+x12*x21)/2+(aa*n1*n2+bb*m1*m2)/2+aa*bb*(z*z-1)/4
                            w84=x11*(x22*z-m2*n2)-x12*(x21*z-m2*n1)+m1*(x21*n2-x22*n1)
                            tot=tot+mult*(w44+w84/2)
                if not isinstance(tot,int): G[i*npts:(i+1)*npts,j*npts:(j+1)*npts]+=tot*pol
    # overlaps with v
    bs=[]
    for q2 in q2s:
        q2=R(q2); rq=gmpy2.sqrt(n*q2); rn=gmpy2.sqrt(R(n)); q=gmpy2.sqrt(q2)
        nn,st=states((n9,nq),I,mode); Kc=(1-n9)/2; Kd=(1+n9)/2; Ex=(n+q2)/2+(n-q2)/2*n9+rq*nq
        # sign of q: p1 = (sqrt n - a, -a e9 - q); 4-vectors as (time, 9 space)
        a=(n-q2)/(2*rn); p1=[rn-a,-a,-q]+[0]*7
        def ld(x,y): return dot(x[1:],y[1:])-x[0]*y[0]
        kc=[rn/2]+[rn/2*x for x in nn]; kd=[rn/2]+[-rn/2*x for x in nn]; K=[1,1]+[0]*8   # K.k_c ~ -(1-n9)
        def lc(e,k):    # gauge K.eps = 0
            e=[0]+list(e); f=ld(K,e)/ld(K,k); return [x-f*y for x,y in zip(e,k)]
        def ser(E,T):
            """coefficients up to n of (1-x)^E (1-Kc x)^T"""
            c1=[n9*0+1]; c2=[n9*0+1]
            for k in range(1,n+1): c1.append(-c1[-1]*(E-k+1)/k); c2.append(-c2[-1]*Kc*(T-k+1)/k)
            return lambda m: sum(c1[k]*c2[m-k] for k in range(m+1)) if m>=0 else 0
        s0,s1=ser(Ex,-q2),ser(Ex-1,-q2); f0,f0m,f1,f1m=s0(n),s0(n-1),s1(n),s1(n-1)
        b=np.zeros(ns*npts,dtype=object)+R(0)
        # polarisation of gluon 1, K.e1 = 0 and p1.e1 = 0
        def e1vec(i):
            e=[0,0]+([1]+[0]*7 if mode=='par' else [0]+[1 if k==i else 0 for k in range(7)]); f=ld(p1,e)/ld(p1,K); return [x-f*y for x,y in zip(e,K)]
        for j in range(ns):
            tot=0
            for f,terms in st[j].items():
                if f>2 and mode=='perp': continue   # same as axis 1, factor 6 below
                e1=e1vec(f)
                for x1,x2 in terms:
                    ec,ed=lc(x1,kc),lc(x2,kd)
                    g=-Kd*ld(e1,ed)*(ld(ec,kd)*f0+ld(ec,p1)*f1m) - Kc*ld(e1,ec)*(-ld(ed,kc)*f1+ld(ed,p1)*f1m) - Kc*(-ld(e1,kd)*ld(ec,ed)+ld(e1,ed)*ld(ec,kd))*f0 - Kd*(ld(e1,kc)*ld(ec,ed)-ld(e1,ec)*ld(kc,ed))*f1
                    tot=tot+(6 if (mode=='perp' and f==1) else 1)*g if f<2 else tot
            b[j*npts:(j+1)*npts]=tot
        bs.append(b)
    # pivoted Cholesky, right-hand sides carried along; norm of v_q times the n^2/(2 n!) of the residue
    N=len(G); d=np.array([G[i,i] for i in range(N)],dtype=object); L=[]; RHS=[b.copy() for b in bs]; kept=[R(0)]*len(bs); d0=max(d); r=0
    while True:
        p=max(range(N),key=lambda i:d[i])
        if d[p]<d0*R(2)**(-PREC*2//3): break
        c=G[p] if not L else G[p]-np.dot(np.array([l[p] for l in L],dtype=object),np.array(L,dtype=object))
        c=c/gmpy2.sqrt(d[p]); L.append(c); d=d-c*c; r+=1
        for k in range(len(bs)): y=RHS[k][p]/c[p]; kept[k]+=y*y; RHS[k]=RHS[k]-y*c
        if r==N: break
    lev=[float(max(abs(x) for x in rr)/max(abs(x) for x in b)) for rr,b in zip(RHS,bs)]
    th=[mp.gamma(n+2*mp.mpf(q))/mp.gamma(n+1)/mp.gamma(2*mp.mpf(q))*mp.mpf(n*n)/2/mp.factorial(n) for q in q2s]
    return r,N,[float(mp.mpf(str(k))/t)/(1 if mode=='par' else 7) for k,t in zip(kept,th)],lev
if __name__=='__main__':
    for n in map(int,(sys.argv[1] if len(sys.argv)>1 else '3,4,6,8').split(',')):
        for mode in ('par','perp'):
            Q=['.001','.2','1','4']+[str(n*x) for x in (.25,1)]; r,N,k,l=run(n,Q,mode,n*n//(3 if mode=='par' else 4)+8)
            print('n',n,mode,'rank',r,'of',N,'kept at q^2=.001,.2,1,4:',*['%.5f'%x for x in k[:4]],'q^2/n=.25,1:',*['%.5f'%x for x in k[4:]],'unexplained %.0e'%max(l),flush=True)
