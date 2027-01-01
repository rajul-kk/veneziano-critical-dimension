"""Superstring gluon tower: Im A/S^2 per pair of levels, fixed-point series (integrand of independent/attack66/disc.py, there in doubles). Usage: python -X utf8 gluonloop.py S [largest lower level] [extra nodes] [file for the profile in q^2 = -T, read by kept.py]"""
import sys,numpy as np,mpmath as mp
from math import sqrt,pi
BITS=320; ONE=1<<BITS; mp.mp.prec=BITS
S=mp.mpf(sys.argv[1]); fS=float(S); maxM=int(sys.argv[2]) if len(sys.argv)>2 else 99; ex=int(sys.argv[3]) if len(sys.argv)>3 else 6
P=[(n,m) for n in range(300) for m in range(min(n,maxM)+1) if sqrt(n)+sqrt(m)<fS**.5-1e-9]
N,M=max(p[0] for p in P),max(p[1] for p in P); K=N+M+ex
rt=np.array([ONE*i//(K+1) for i in range(1,K+1)],dtype=object); pw=[rt*0+ONE]
def pz(i):
    while len(pw)<=i: pw.append(pw[-1]*rt>>BITS)
    return pw[i]
A2,B2=2*N+1,2*M+1       # max powers of al, be after pulling 1/rw out
def mono(e): return np.outer(pz(e[2]),pz(e[3]))>>BITS
def mul(x,y,ma=A2,mb=B2):
    o={}
    for (i,j),u in x.items():
        for (k,l),v in y.items():
            if i+k<=ma and j+l<=mb:
                q=(i+k,j+l); o[q]=o[q]+u*v if q in o else u*v
    return {k:v>>BITS for k,v in o.items()}
def lin(*ts):
    o={}
    for c,x in ts:
        for k,v in x.items(): o[k]=o.get(k,0)+c*v
    return o
def T(e,j,k=1): return tuple(k*(j+x) for x in e)      # monomial (rw^j r)^k in powers (al,be,rz,rv)
def ok(e): return e[0]<=A2 and e[1]<=B2
def put(o,e,c): o[e[:2]]=o.get(e[:2],0)+c*mono(e)
neg=lambda e: tuple(-x for x in e)
def osc(r):
    o={}
    for j in range(0,max(N,M)+2):
        for e in (T(r,j),T(neg(r),j+1)):              # square roots
            k=1
            while ok(T(e,0,2*k)) and k<=N+1: put(o,T(e,0,2*k),k); k+=1
    return o
def ns(r,sg,cross,strip=False):
    """strip: multiply by 1+z, needed for the j = 0 term of r = rz or rv"""
    c=1 if cross else -1; o={}
    var=2 if r==(0,0,1,0) else 3
    def h(e,co):
        i=0
        while ok(T(e,0,2*i+1)) and i<=2*max(N,M)+3: put(o,T(e,0,2*i+1),co*(-c)**i); i+=1
    for j in range(0,2*max(N,M)+3):
        if not(strip and j==0): h(T(r,j),sg**j)
        h(T(neg(r),j+1),sg**j*(sg if cross else -sg))
    if strip:
        z=(pz(2)[:,None] if var==2 else pz(2)[None,:]); o={k:v+(v*z>>BITS) for k,v in o.items()}
        put(o,r,1)
    return o
one={(0,0):np.full((K,K),ONE,dtype=object)}
def zfac(sg):
    """2 rw Z = -sg prod (1-sg rw^(2n-1))^8/(1-rw^2n)^8, as series in rw"""
    top=max(A2,B2); c=[1]+[0]*top
    for n in range(1,top+1):
        for _ in range(8):
            if n%2: c=[c[i]-sg*(c[i-n] if i>=n else 0) for i in range(top+1)]
            else:
                for i in range(n,top+1): c[i]+=c[i-n]
    o={}
    for i,x in enumerate(c):
        if i<=min(A2,B2): put(o,(i,)*4,-sg*x)
    return o
def momentum(r13,r42):
    g={}
    def ln(e,co):
        k=1
        while ok(T(e,0,2*k)) and k<=N: put(g,T(e,0,2*k),-co*(-1)**k*ONE//(k)); k+=1
    for r,co in ((r13,1),(r42,1),((0,0,1,0),-1),((0,0,0,1),-1)):
        for j in range(0,max(N,M)+2):
            if not (co<0 and j==0): ln(T(r,j),co)
            ln(T(neg(r),j+1),co)
    Sf=int(S*ONE); f={(0,0):one[0,0]}
    G={(a//2,b//2):((v>>BITS)*Sf>>BITS) for (a,b),v in g.items()}
    for n in range(N+1):
        for m in range(M+1):
            if n+m==0: continue
            w=0
            for (p,q),v in G.items():
                if p<=n and q<=m and (n-p,m-q) in f and (p if n else q): w=w+(p if n else q)*v*f[n-p,m-q]
            f[n,m]=(w>>BITS)//(n or m) if not isinstance(w,int) else one[0,0]*0
    return {(2*a,2*b):v for (a,b),v in f.items()}
ORD={(1,1):((0,1,1,0),(0,1,0,1),(0,1,1,1),(0,1,0,0)),(1,-1):((0,1,1,1),(0,1,0,0),(0,1,1,0),(0,1,0,1)),
     (-1,1):((0,1,0,0),(0,1,1,1),(0,1,0,1),(0,1,1,0)),(-1,-1):((0,1,0,1),(0,1,1,0),(0,1,0,0),(0,1,1,1))}
z1=pz(2)+ONE; zz=np.outer(z1,z1)>>BITS             # (1+z)(1+v)
Z={sg:zfac(sg) for sg in (1,-1)}; X={sg:mul(ns((0,0,1,0),sg,1,True),ns((0,0,0,1),sg,1,True)) for sg in (1,-1)}
sc=lambda x: {k:v*zz>>BITS for k,v in x.items()}
nod=[(mp.mpf(i)/(K+1))**2 for i in range(1,K+1)]; full=[mp.mpf(1)]
for a in nod: full=[(full[i-1] if i else 0)-(a*full[i] if i<len(full) else 0) for i in range(len(full)+1)]
L=[]
for a in nod:
    q=[full[-1]]
    for c in full[-2:0:-1]: q.append(c+a*q[-1])
    v=mp.polyval(q,a); L.append([c/v for c in q[::-1]])
L=np.array(L,dtype=object)
def weights(t):
    b,Q=-t-1,S+1; I=[mp.hyp2f1(Q,b+1,b+2,-1)/(b+1)]
    for k in range(K-1): I.append((mp.mpf(2)**(1-Q)-(b+k+1)*I[-1])/(b+k+2-Q))
    return L@np.array(I,dtype=object)
shift=lambda x: {(a-1,b-1):v for (a,b),v in x.items()}
res={}
for o,(r12,r43,r13,r42) in ORD.items():
    PQ=[osc(r12),osc(r43)]; mom=momentum(r13,r42); a=[{},{},{},{}]
    for sg in (1,-1):
        F=mul(mul(ns(r12,sg,0),ns(r43,sg,0)),lin((1,X[sg]),(-1,sc(mul(ns(r13,sg,1),ns(r42,sg,1))))))
        z=Z[sg]
        for i,x in enumerate((sc(mul(PQ[0],PQ[1])),F,sc(lin((1,PQ[0]),(1,PQ[1]))),{(0,0):zz})): a[i]=lin((1,a[i]),(1,shift(mul(z,x))))
    a=[{k:v for k,v in x.items() if k[0]>=0 and k[1]>=0 and k[0]%2==0==k[1]%2} for x in a]
    S2=int(S*S*ONE); c0=lin((1,a[0]),(1,{k:v*S2>>BITS for k,v in a[1].items()}))
    res[o]=[mul(mom,x,2*N,2*M) for x in (c0,a[2],a[3])]
# 1/rw also carries 1/(rz rv): one power of z^(1/2) v^(1/2)
ir=np.array([mp.mpf(K+1)/i for i in range(1,K+1)],dtype=object)
prof={}; cx,cw=np.polynomial.legendre.leggauss(40); out={}
for n,m in P:
    k=mp.sqrt((S-n-m)**2-4*n*m)/(2*mp.sqrt(S)); tot=mp.mpf(0)
    mats={o:[x.get((2*n,2*m)) for x in r] for o,r in res.items()}
    for c,w in zip(cx[20:],cw[20:]):
        c=mp.mpf(float(c)); wt,wu=(weights((n+m-S)/2+s*k*mp.sqrt(S)*c)*ir for s in (1,-1)); s2=1-c*c; g=mp.mpf(0)
        for sw in (0,1):
            u,v=(wt,wu) if sw==0 else (wu,wt)
            for (sd,se),r in mats.items():
                for x,f in zip(r,(1,2*k*k*s2/8,4*k**4*s2**2/80)):
                    if x is not None: g+=f*((u if sd>0 else v)@(x@(v if se>0 else u)))/ONE
        tot+=float(w)*s2**3*g
        prof.setdefault((n,m),[]).append((float((S-n-m)/2-k*mp.sqrt(S)*c),float(w*s2**3*g)))
    out[n,m]=float((1+(n>m))*k**7/(2*mp.pi**3*mp.sqrt(S))*mp.pi**4/3*tot/2/S**2)     # 1/2: Z is stored as 2 rw Z
print('S',fS,'sum %.6f'%sum(out.values()))
for q,v in out.items(): print(q,'%.6e'%v)
if len(sys.argv)>4: __import__('pickle').dump((out,prof),open(sys.argv[4],'wb'))
