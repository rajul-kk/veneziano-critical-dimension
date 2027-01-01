"""Which strings can two gluons make, and what share of a pair of levels do they carry in the one-loop cut? Open superstring, coincident branes, EXCHANGE.md. Usage: python -X utf8 twogluons.py [top level] [energies S]

Light-cone NS Fock space, alpha' = 1. S2(n) = span of V(kappa, eps)|gluon>, kappa null, closed under the rotations J^{i-}. "every" = all X, Y at levels n, m; "two" = both in S2."""
import itertools
import sys
from math import pi, sqrt

import numpy as np
import scipy.sparse as sp
from scipy.special import beta
r2=sqrt(2)
# directions 0..7 = (plane a, sign +-) -> 2a, 2a+1; the adjoint of creation mu annihilates the conjugate direction
def basis(H):
    """list per half-level h of states: (boson part, fermion part); modes coded as (kind, p, mu)"""
    modes=[(2*p,p,mu,0) for p in range(1,H//2+1) for mu in range(8)]+[(r,r,mu,1) for r in range(1,H+1,2) for mu in range(8)]
    out=[[] for _ in range(H+1)]
    n=len(modes)
    st=[[] for _ in range(H+1)]; st[0]=[()]
    for i,(c,p,mu,f) in enumerate(modes):
        new=[list(x) for x in st]
        for h in range(H+1):
            for s in st[h]:
                k=1
                while h+k*c<=H and (k==1 or not f):
                    new[h+k*c].append(s+((i,k),)); k+=1
        st=new
    return modes,st
class Fock:
    def __init__(s,H):
        s.H=H; s.modes,s.st=basis(H); s.ix=[{x:i for i,x in enumerate(l)} for l in s.st]; s.id={m[1:]:i for i,m in enumerate(s.modes)}
        s.dim=[len(l) for l in s.st]; s.cache={}
        s.wt=[]
        for l in s.st:
            w=np.zeros((len(l),4),int)
            for i,x in enumerate(l):
                for j,k in x:
                    mu=s.modes[j][2]; w[i,mu//2]+=k*(1-2*(mu%2))
            s.wt.append(w)
    def cre(s,f,p,mu,h):
        """normalised creation: alpha_{-p}^mu (bosons, [a,a+]=p) or psi_{-p/2}^mu, from half-level h"""
        key=(f,p,mu,h)
        if key in s.cache: return s.cache[key]
        m=s.id[(p,mu,f)]; c=s.modes[m][0]; R,C,V=[],[],[]
        if h+c<=s.H:
            tgt=s.ix[h+c]
            for i,x in enumerate(s.st[h]):
                pos=0;sg=1;k=0
                for j,q in x:
                    if j<m:
                        pos+=1
                        if s.modes[j][3]: sg=-sg
                    elif j==m: k=q
                if f:
                    if k: continue
                    y=x[:pos]+((m,1),)+x[pos:]; v=sg
                else:
                    y=x[:pos]+((m,k+1),)+x[pos+(k>0):]; v=np.sqrt(p*(k+1))
                R.append(tgt[y]);C.append(i);V.append(v)
            M=sp.csr_matrix((V,(R,C)),shape=(s.dim[h+c],s.dim[h]))
        else: M=None
        s.cache[key]=M; return M
    def lin(s,f,p,vec,h):
        """sum_mu vec[mu] cre(mu)"""
        return sum(vec[mu]*s.cre(f,p,mu,h) for mu in range(8) if vec[mu]!=0)
def dot(a,b): return sum(a[2*i]*b[2*i+1]+a[2*i+1]*b[2*i] for i in range(4))
def pairs(F,n,rng):
    """columns: level-n states of gluon (kappa null, k+=0; 8 choices of eps) on the 8 gluon states; last = gauge direction (must vanish)"""
    ka=rng.normal(size=8); ka[7]=-(ka[0]*ka[1]+ka[2]*ka[3]+ka[4]*ka[5])/ka[6]
    H=2*n+1; r2=np.sqrt(2)
    e={0:np.ones(1)}
    for q in range(1,n+1): e[q]=sum(r2*(F.lin(0,p,ka,2*(q-p))@e[q-p]) for p in range(1,q+1))/q
    eps=[]
    for _ in range(6):
        v=rng.normal(size=8); v-=0; b=rng.normal(size=8); v=v-b*dot(v,ka)/dot(b,ka); eps.append((v,0.))
    eps.append((np.zeros(8),1.))
    # gauge: eps=k, eps.p = k.p with state momentum of gluon before: 2k.p + k^2 = -(n) -> k.p=-n/2 (sign fixed by vanishing)
    eps+=[(ka,-n/2),(ka,n/2)]
    cols=[]
    kp={r:{} for r in range(1,H+1,2)}
    def psi(vec,r,v,h): return F.lin(1,r,vec,h)@v
    for v,ep in eps:
        for j in range(8):
            up=np.zeros(8); up[j]=1; cj=j^1     # state psi^j; contraction of (a.psi) with it gives a[conj j]
            x=np.zeros(F.dim[H])
            s1=lambda w,h: psi(up,1,w,h)
            x+=r2*ep*s1(e[n],2*n)
            for q in range(n):                  # eps.alpha_{-p}, p=n-q
                p=n-q; w=s1(e[q],2*q); x+=F.lin(0,p,v,2*q+1)@w if np.any(v) else 0
            if np.any(v):
                for q in range(n):              # r2 kappa.psi_-r eps.psi_-s psi^j e_q, r+s = n-q
                    w=s1(e[q],2*q)
                    for r in range(1,2*(n-q),2):
                        t=2*(n-q)-r
                        x+=r2*psi(ka,r,psi(v,t,w,2*q+1),2*q+1+t)
                for q in range(n+1):            # one contraction with psi_{1/2}: created r/2 with r-1 = 2(n-q)
                    r=2*(n-q)+1
                    x+=r2*(psi(ka,r,e[q],2*q)*v[cj]-psi(v,r,e[q],2*q)*ka[cj])
            cols.append(x)
    return np.array(cols).T
def orbits(F,n):
    """dominant weight -> (row indices, orbit size)"""
    w=F.wt[2*n+1]; d={}
    for i,x in enumerate(map(tuple,w)): d.setdefault(x,[]).append(i)
    o={}
    for x in d: k=tuple(sorted(map(abs,x),reverse=True)); o[k]=o.get(k,0)+1
    return {k:(np.array(d[k]),o[k]) for k in o}
def LG(F,n):
    """Transverse Virasoro L_p and supercurrent G_r as functions, level n -> lower"""
    H=2*n+1
    A=lambda f,p,m,h: F.cre(f,p,m,h)                  # h -> h+c
    D=lambda f,p,m,h: F.cre(f,p,m^1,h-(p if f else 2*p)).T   # annihilation of component m: h -> h-c (adjoint of conj creation)
    def L(p):   # L_{+p}: H -> H-2p : 1/2 sum a_q.a_{p-q} (0<q<p) + sum_{q>0} a_-q.a_{p+q} + 1/2 sum_r (r+p/2..) psi psi
        M=sp.csr_matrix((F.dim[H-2*p],F.dim[H]))
        for m in range(8):
            for q in range(1,p): M=M+.5*D(0,q,m,H-2*(p-q))@D(0,p-q,m^1,H)
            for q in range(1,n-p+1): M=M+A(0,q,m,H-2*(p+q))@D(0,p+q,m^1,H)
            # fermions: 1/2 sum_r (r + p/2) :psi_{-r}.psi_{p+r}:  r half-integer, any sign
            for r2 in range(-H,H+1,2):
                s2=2*p+r2; r=r2/2
                if s2<=0 and r2>=0: continue
                if r2>0:
                    if s2>H: continue
                    M=M+.5*(r+p/2)*A(1,r2,m,H-s2)@D(1,s2,m^1,H)
                elif s2>0:       # both annihilate: psi_{|r|} psi_s
                    a=-r2
                    if a+s2>H: continue
                    M=M+.5*(r+p/2)*D(1,a,m,H-s2)@D(1,s2,m^1,H)
                else:            # psi_{|r|} psi_{-|s|} -> - psi_-|s| psi_|r|
                    a,b=-r2,-s2
                    if a>H: continue
                    M=M-.5*(r+p/2)*A(1,b,m^1,H-a)@D(1,a,m,H)
        return M
    def G(r2):  # G_{+r}: sum a_{-q}.psi_{r+q} + a_q.psi_{r-q}
        M=sp.csr_matrix((F.dim[H-r2],F.dim[H]))
        for m in range(8):
            for q in range(-n-1,n+2):
                s2=r2+2*q                      # psi index
                if q==0: continue
                if q>0:
                    if s2<=H: M=M+A(0,q,m,H-s2)@D(1,s2,m^1,H)
                else:
                    a=-q
                    if s2>0:
                        if H-s2-2*a>=0: M=M+D(0,a,m,H-s2)@D(1,s2,m^1,H)
                    elif 2*a<=H: M=M+A(1,-s2,m^1,H-2*a)@D(0,a,m,H)
        return M
    return L,G
def applyJ(F,n,Ls,Gs,c,X):
    """sum_i c_i J^{i-} X"""
    H=2*n+1; out=0
    for p,M in Ls.items():
        cr=sum(c[i]*F.cre(0,p,i,H-2*p) for i in range(8)); an=sum(c[i]*F.cre(0,p,i^1,H-2*p) for i in range(8)).T
        out=out+(cr@(M@X)-M.T@(an@X))/p
    for r,M in Gs.items():
        cr=sum(c[i]*F.cre(1,r,i,H-r) for i in range(8)); an=sum(c[i]*F.cre(1,r,i^1,H-r) for i in range(8)).T
        out=out+cr@(M@X)-M.T@(an@X)
    return out
def grow(U,Y):
    """extend the orthonormal columns U by the span of Y"""
    c=np.linalg.norm(Y,axis=0).max(); Y=Y-U@(U.T@Y); Y=Y-U@(U.T@Y); V,s,_=np.linalg.svd(Y,full_matrices=False)
    return np.concatenate([U,V[:,s>1e-9*c]],1)
def build(F,n):
    """{dominant weight: (rows, orbit size, orthonormal basis)} of S2(n): gluon pairs, then rotations of random members until nothing new appears"""
    H=2*n+1; o=orbits(F,n); rng=np.random.default_rng(5); S2={k:(i,m,np.zeros((len(i),0))) for k,(i,m) in o.items()}
    if n==0: return {k:(i,m,np.eye(len(i))) for k,(i,m) in o.items()}
    size=lambda: sum(m*U.shape[1] for i,m,U in S2.values())
    def close(draw):
        while True:
            a=size(); X=draw(); X/=np.linalg.norm(X,axis=0)
            for k,(i,m,U) in S2.items(): S2[k]=(i,m,grow(U,X[i]))
            if size()==a: return
    L,G=LG(F,n); Ls={p:L(p) for p in range(1,n+1)}; Gs={r:G(r) for r in range(1,H+1,2)}
    def rotated():
        X=np.zeros((F.dim[H],60))
        for r,U in blocks(F,n,S2): X[r]=U@rng.normal(size=(U.shape[1],60))
        return applyJ(F,n,Ls,Gs,rng.normal(size=8),X)
    close(lambda: pairs(F,n,rng)[:,:56]); a=size(); close(rotated)
    print('level',n,'states',F.dim[H],'made by two gluons',size(),'(in the k+ = 0 frame',str(a)+')',flush=True)
    return S2
def blocks(F,n,S2):
    """(rows, dense basis) for every weight"""
    H=2*n+1; st,ix=F.st[H],F.ix[H]
    for k,(rows,mult,U) in S2.items():
        seen=set()
        for perm in itertools.permutations(range(4)):
            for sg in itertools.product((0,1),repeat=4):
                w=[0]*4
                for a in range(4): w[perm[a]]=k[a]*(1-2*sg[a])
                if tuple(w) in seen: continue
                seen.add(tuple(w)); mp=[F.id[(p,2*perm[mu//2]+((mu%2)^sg[mu//2]),f)] for c,p,mu,f in F.modes]; r=[];s=[]
                for i in rows:
                    y=[(mp[j],q) for j,q in st[i]]; fe=[j for j,q in y if F.modes[j][3]]
                    s.append((-1)**sum(a>b for a,b in itertools.combinations(fe,2))); r.append(ix[tuple(sorted(y))])
                yield np.array(r),U*np.array(s)[:,None]
        assert len(seen)==mult
def traces(F,n,m,S,S2n,S2m):
    """traces over X at level n, Y at level m: over all states, and over S2 x S2"""
    x=sqrt(S/2); R,C,V,c=[],[],[],0
    for r,U in blocks(F,m,S2m): k=U.shape[1]; R.append(np.repeat(r,k)); C.append(np.tile(np.arange(c,c+k),len(r))); V.append(U.ravel()); c+=k
    Qm=sp.csr_matrix((np.concatenate(V),(np.concatenate(R),np.concatenate(C))),shape=(F.dim[2*m+1],c))
    A=amplitude(F,n,m,S,vec(m0=x),vec(m2=1),vec(m1=-x),vec(m4=1))
    B=amplitude(F,m,n,S,vec(m0=-x),vec(m3=1),vec(m1=x),vec(m5=1))
    keys=[(a,b) for a in A for b in B if a[:2]==b[:2]]; full={(a,b):B[b].T.multiply(A[a]).sum() for a,b in keys}; A={a:(Qm.T@M).T.tocsr() for a,M in A.items()}; B={b:(M@Qm).tocsr() for b,M in B.items()}; pr=dict.fromkeys(keys,0.)
    for r,U in blocks(F,n,S2n):
        def cols(M):
            M=M[r].tocsc(); c=np.flatnonzero(np.diff(M.indptr)); return c,U.T@M[:,c]
        a={k:cols(M) for k,M in A.items()}; b={k:cols(M) for k,M in B.items()}
        for k in keys:
            (c1,x1),(c2,x2)=a[k[0]],b[k[1]]
            if len(c1) and len(c2):
                _,i,j=np.intersect1d(c1,c2,assume_unique=True,return_indices=True)
                if len(i): pr[k]+=np.einsum('ij,ij->',x1[:,i],x2[:,j])
    return full,pr
def vec(**k):
    """m2=1 -> unit vector along direction 2"""
    v=np.zeros(8)
    for a,b in k.items(): v[int(a[1:])]=b
    return v
class Leg:
    """dressed creation / annihilation parts of one emission; types 1, a, k, e, ke"""
    def __init__(s,F,k,eps): s.F,s.k,s.e,s.c,s.x=F,k,eps,{},{}
    def exp(s,q,h,sg):
        """level-q part of exp(sg r2 sum k.a_-p/p), h -> h+2q"""
        key=(q,h,sg)
        if key not in s.x:
            s.x[key]=sp.identity(s.F.dim[h],format='csr') if q==0 else sum(sg*r2*(s.F.lin(0,p,s.k,h+2*(q-p))@s.exp(q-p,h,sg)) for p in range(1,q+1))*(1/q)
        return s.x[key]
    def C(s,t,a,h,sg=1):
        """creation monomial of type t times the exponential, h -> h+a"""
        key=(t,a,h,sg)
        if key in s.c: return s.c[key]
        F=s.F; out=None; add=lambda o,M: M if o is None else o+M
        if t=='1': out=s.exp(a//2,h,sg) if a%2==0 else None
        elif t=='a':
            if a%2==0:
                for p in range(1,a//2+1): out=add(out,F.lin(0,p,s.e,h+a-2*p)@s.exp(a//2-p,h,sg))
        elif t in 'ke' and len(t)==1:
            for r in range(1,a+1,2):
                if (a-r)%2==0: out=add(out,F.lin(1,r,s.k if t=='k' else s.e,h+a-r)@s.exp((a-r)//2,h,sg))
        else:
            for r in range(1,a+1,2):
                for u in range(1,a-r+1,2):
                    if (a-r-u)%2==0: out=add(out,F.lin(1,r,s.k,h+a-r)@F.lin(1,u,s.e,h+a-r-u)@s.exp((a-r-u)//2,h,sg))
        s.c[key]=out; return out
def flip(v): return v[[1,0,3,2,5,4,7,6]]
PIECE=[('1','1',r2,1),('a','1',1,0),('1','a',1,0),('ke','1',r2,0),('k','e',r2,0),('e','k',-r2,0),('1','ke',r2,0)]
odd=lambda t: t in 'ke' and len(t)==1
def amplitude(F,n,m,S,k1,e1,k4,e4):
    """{(flag p1, flag p3, kind, 2j): sparse <level m| :V1(z)V4(-1): |level n>}; kind 0: (1+z)^-S, kind 1: (1+z)^(-S-1)"""
    c1,c4=Leg(F,k1,e1),Leg(F,k4,e4); d1,d4=Leg(F,flip(k1),flip(e1)),Leg(F,flip(k4),flip(e4))      # annihilators as transposed creators
    X,Y=2*n+1,2*m+1; out={}
    def D(t1,t4,b,l):
        """annihilate b by leg 1, rest by leg 4 : X -> l; ordered d1 d4"""
        b4=X-l-b
        A,B=d1.C(t1,b,l,-1),d4.C(t4,b4,l+b,-1)
        if A is None or B is None: return None
        # transpose reverses fermion pairs inside 'ke': psi_k psi_e annihilators = -(create k, create e)^T
        return ((-1)**((t1=='ke')+(t4=='ke')))*(B@A).T.tocsr()
    def C(t1,t4,a,l):
        a4=Y-l-a; A,B=c1.C(t1,a,l+a4,1),c4.C(t4,a4,l,1)
        return None if A is None or B is None else A@B
    cd,cc={},{}
    for l in range(0,min(X,Y)+1):
        combos=[(p,q,0,p[2]*q[2]*(-1)**(odd(p[1])*odd(q[0]))) for p in PIECE for q in PIECE]
        E=[('e','1',1,0),('1','e',1,0)]
        combos+=[(p,q,1,S*(-1)**(odd(p[1])*odd(q[0]))) for p in E for q in E]
        for p,q,kind,co in combos:
            for a in range(0,Y-l+1):
                cm=C(p[0],q[0],a,l)
                if cm is None: continue
                for b in range(0,X-l+1):
                    dm=D(p[1],q[1],b,l)
                    if dm is None: continue
                    g4=(Y-l-a)-(X-l-b)              # twice the grade of leg 4
                    ph=1j**g4*(1j if kind else 1)
                    assert abs(ph.imag)<1e-12
                    key=(p[3],q[3],kind,a-b); M=co*ph.real*(cm@dm)
                    out[key]=out[key]+M if key in out else M
    return out
def beta_j(S,n,T,kind,j2):
    x=n-T+j2/2+kind/2
    return beta(x,S+kind-x)
cx,cw=np.polynomial.legendre.leggauss(40)
def level(G,n,m,S):
    """Im A of the ordered pair (n, m) at P = 0 from its traces"""
    k=sqrt((S-n-m)**2-4*n*m)/(2*sqrt(S)); T,U=(n+m-S)/2+k*sqrt(S)*cx,(n+m-S)/2-k*sqrt(S)*cx; s2=1-cx**2
    f={(0,0):1,(1,0):k*k*s2/8,(0,1):k*k*s2/8,(1,1):k**4*s2**2/80}; g=0
    for (a,b),v in G.items(): g=g+f[a[:2]]*v*beta_j(S,n,T,a[2],a[3])*beta_j(S,m,U,b[2],b[3])
    return k**7/(2*pi**3*sqrt(S))*pi**4/3*(cw*s2**3*g).sum()
if __name__=='__main__':
    top=int(sys.argv[1]) if len(sys.argv)>1 else 3; Ss=[float(x) for x in sys.argv[2:]] or [9.5]
    F=Fock(2*top+1); S2={n:build(F,n) for n in range(top+1)}
    for n in range(1,top+1):
        G=pairs(F,n,np.random.default_rng(3)); print('level',n,'pure-gauge gluon makes',min(abs(G[:,56:64]).max(),abs(G[:,64:]).max()))
    for S in Ss:
        for n in range(top+1):
            for m in range(n+1):
                if sqrt(n)+sqrt(m)<sqrt(S)-1e-9:
                    a,b=(level(g,n,m,S) for g in traces(F,n,m,S,S2[n],S2[m])); print('S',S,(n,m),'every/S^2 %.6e two/every %.6f'%(a/S**2*(1+(n>m)),b/a),flush=True)
