"""Base cases by linear algebra mod p with all polarisation products. Usage: base2.py n CASE "seeds"  (CASE: 11, zig111, snow111, snow222).
Unknown Q_T: R_T = (known zeros) * Q_T, multilinear in eps, Mandelstam degree <= level+1 and total crossing degree <= tot per edge. Condition: at t_e=-d, u>=0, R_T equals the flipped
tree's residue, so its degree across the flipped edge is <= (d+1) - (known zeros there)."""
import sys, io, contextlib, itertools, random, time, numpy as np
av=sys.argv; t0=time.time(); n=int(av[1]); case=av[2]; sd=av[3] if len(av)>3 else ''
sys.argv=['closure3.py',av[1],'5',sd]
buf=io.StringIO()
with contextlib.redirect_stdout(buf): exec(open('closure3.py').read())
P=2147483629; random.seed(5); rnd=lambda:random.randrange(P)
tree={'11':(1,(1,2),(3,(1,4,5))),'zig111':(1,(1,2),(3,(1,4,(1,5,6)))),'snow111':(1,(1,2),((1,3,4),(1,5,6))),'snow222':(2,(1,2),((2,3,4),(2,5,6))),'22':(2,(1,2),(3,(2,4,5)))}.get(case) or eval(case)   # or any tree (level,(branch,branch),(branch,branch)), branch = leg or (level,branch,branch)
leaf=lambda b:isinstance(b,int)
strip=lambda b:0 if leaf(b) else br(b[0],strip(b[1]),strip(b[2]))
INH=len(av)>4    # control: massless poles allowed (no zeros imposed, pairing only at u>=1): the superstring must survive
lv=lambda b:frozenset([b]) if leaf(b) else lv(b[1])|lv(b[2])
levl=lambda b:0 if leaf(b) else b[0]
def ledges(l,A,B):
    out=[(l,A,B)]
    def down(l,A,B):
        for i in (0,1):
            if not leaf(B[i]): e=(B[i][0],((l,)+tuple(A),B[1-i]),B[i][1:]); out.append(e); down(*e)
    down(l,A,B); down(l,B,A); return out
E=ledges(*tree); N1=range(1,n+1)
kn=lambda l,A,B:ek(l,tuple(map(strip,A)),tuple(map(strip,B)))
side=[lv(A[0])|lv(A[1]) for _,A,_ in E]
# internal vertices as triples of leaf sets
V=set()
for l,A,B in E:
    for X,Y in ((A,B),(B,A)): V.add(frozenset([lv(X[0]),lv(X[1]),lv(Y[0])|lv(Y[1])]))
V=sorted(V,key=lambda v:sorted(map(sorted,v))); assert len(V)==n-2
# linear-form vectors over s_ij, ep_ij, ee_ij, 1
ix={}
for a,b in itertools.combinations(N1,2): ix['s',a,b]=len(ix)
for a in N1:
    for b in N1:
        if a!=b: ix['p',a,b]=len(ix)
for a,b in itertools.combinations(N1,2): ix['e',a,b]=len(ix)
D=len(ix)
def vec(items,const=0):
    v=np.zeros(D+1,dtype=np.int64)
    for k in items: v[ix[k]]+=1
    v[D]=const; return v
S2=lambda I:vec([('s',a,b) for a,b in itertools.combinations(sorted(I),2)])
def cost_path(x,y): # leaves/vertices -> edges separating them
    def on(z,I):
        if isinstance(z,int): return z in I
        return not any(c>=frozenset(N1)-I for c in z)      # vertex lies on side I iff no branch contains the complement... complement inside one branch means it is on side I
    def inside(z,I):
        if isinstance(z,int): return z in I
        return any(c>=frozenset(N1)-I for c in z)
    return tuple(int(inside(x,I)!=inside(y,I)) for I in side)
away=lambda v,z:sorted([c for c in v if not (z in c if isinstance(z,int) else any(c>=w for w in [frozenset.union(*[q for q in z if q!=r]) for r in z]))],key=sorted)[0]
sg=[]                                   # Mandelstam generators
for v,w in itertools.combinations(V,2):
    A,B=away(v,w),away(w,v); sg.append((vec([('s',min(a,b),max(a,b)) for a in A for b in B]),cost_path(v,w)))
eg={i:[(vec([('p',i,j) for j in away(v,i)]),cost_path(i,v),(i,)) for v in V] for i in N1}
ee=[(vec([('e',a,b)]),cost_path(a,b),(a,b)) for a,b in itertools.combinations(N1,2)]
# known zeros
zer=[[] if INH else sorted(pts[kn(*e)]) for e in E]; bud=[e[0]+1-len(z) for e,z in zip(E,zer)]; budT=[tot(e[0],tuple(map(strip,e[1])),tuple(map(strip,e[2])))-len(z) for e,z in zip(E,zer)]
tI=[lv(A[0])|lv(B[0]) for _,A,B in E]  # t := s_{A0 B0};  zeros in R are functions of t with t<->u symmetric pattern
sub=lambda b,c:tuple(x-y for x,y in zip(b,c))
mons=[]
gens=[g[0] for g in sg]; gid={}
allg=list(gens)
for i in N1:
    for k,(v,c,l) in enumerate(eg[i]): gid['p',i,k]=len(allg); allg.append(v)
for (v,c,l) in ee: gid[('e',)+l]=len(allg); allg.append(v)
def srec(k,b,p,m):
    if k==len(sg): mons.append(tuple(m)); return
    while min(b)>=0 and min(p)>=0:
        srec(k+1,b,p,m); m=m+[k]; b=sub(b,sg[k][1]); p=sub(p,sg[k][1])
def rec(left,b,m):
    if min(b)<0: return
    if not left: srec(0,b,tuple(bud),m); return
    i=left[0]
    for k,(v,c,l) in enumerate(eg[i]): rec(left[1:],sub(b,c),m+[gid['p',i,k]])
    for (v,c,l) in ee:
        if l[0]==i and l[1] in left: rec([x for x in left[1:] if x!=l[1]],sub(b,c),m+[gid[('e',)+l]])
if min(bud)>=0: rec(list(N1),tuple(budT),[])
print(case,'levels',[e[0] for e in E],'known zeros',zer,'budgets pp',bud,'all',budT,'unknowns',len(mons),flush=True)
def solve(rows,hom=False):              # random solution mod p of rows.(x,1)=0; hom: drop constants
    M=np.array(rows,dtype=np.int64)%P
    if hom: M=M.copy(); M[:,D]=0
    x=np.array([rnd() for _ in range(D)]+[1],dtype=np.int64); r=0; piv=[]
    for j in range(D):
        h=np.nonzero(M[r:,j])[0]
        if len(h)==0: continue
        M[[r,r+h[0]]]=M[[r+h[0],r]]; M[r]=M[r]*pow(int(M[r,j]),-1,P)%P
        o=np.nonzero(M[:,j])[0]; o=o[o!=r]; M[o]=(M[o]-M[o,j][:,None]*M[r]%P)%P
        piv.append(j); r+=1
        if r==len(M): break
    assert not M[r:].any()
    for k,j in enumerate(piv): x[j]=0
    for k,j in enumerate(piv): x[j]=(-sum(int(M[k,i])*int(x[i]) for i in range(D) if i not in piv)-int(M[k,D]))%P
    if hom: x[D]=0
    return x
cons=[]
for a in N1:
    cons.append(vec([('s',min(a,b),max(a,b)) for b in N1 if b!=a])); cons.append(vec([('p',a,b) for b in N1 if b!=a]))
lvl=lambda I,a:S2(I)+vec([],a)
for I,e in zip(side,E): cons.append(lvl(I,e[0]))
G=np.array(allg)
mlen=max(map(len,mons)) if mons else 0
MI=np.array([list(m)+[len(allg)]*(mlen-len(m)) for m in mons]) if mons else np.zeros((0,1),int)
rows=[]; info=[]; conds=[]
for q,(l,A,B) in enumerate(E):
    H=sum(levl(x) for x in A+B)
    for C,F in ((B[0],B[1]),(B[1],B[0])):                         # flipped tree: (A0,C)|(A1,F)
        J=lv(A[0])|lv(C)
        for d in range(1,4):
            if l+d-H<(1 if INH else 0): continue
            fe=kn(d,(A[0],C),(A[1],F))
            nz=0 if INH else len(pts[fe]); dead=(not INH) and R[fe][0] in zero; qb=-1 if dead else d+1-nz; qT=-1 if dead else TOT[fe]-nz
            same=[('s',a,b) for a,b in itertools.combinations(N1,2) if (a in J)==(b in J)]+[('p',a,b) for a in N1 for b in N1 if a!=b and (a in J)==(b in J)]+[('e',a,b) for a,b in itertools.combinations(N1,2) if (a in J)==(b in J)]
            base=cons+[lvl(J,d)]; dcon=base+[vec([k]) for k in same]
            # degree across the flipped edge of the zero factors of the other edges
            df=0; dirn=solve(dcon,True)
            tval=lambda v,I:int(sum(int(v[ix['s',a,b]]) for a,b in itertools.combinations(sorted(I),2))%P)
            for r,(e2,z) in enumerate(zip(E,zer)):
                if r!=q and tval(dirn,tI[r]): df+=len(z)
            if not INH and set(zer[q])&{-d if J==tI[q] or J==frozenset(N1)-tI[q] else l-H+d}: continue
            info.append((side[q],sorted(J),d,qb-df,qT-df)); pdir=dcon+[vec([k]) for k in ix if k[0]!='s']
            conds.append((base,dcon,qT-df)); conds.append((base,pdir,qb-df))
if not mons: print('no unknowns: R_T = 0'); sys.exit()
from concurrent.futures import ThreadPoolExecutor
ne=len(allg)-len(ee); sec={}                 # eps.eps pattern never mixes under the substitutions: independent sectors
for k,m in enumerate(mons): sec.setdefault(tuple(g for g in m if g>=ne),[]).append(k)
def nullsp(rows):
    """Echelon solve of rows.(x,1)=0 mod p: particular solution and nullspace basis."""
    M=np.array(rows,dtype=np.int64)%P; r=0; piv=[]
    for j in range(D):
        h=np.nonzero(M[r:,j])[0]
        if len(h)==0: continue
        M[[r,r+h[0]]]=M[[r+h[0],r]]; M[r]=M[r]*pow(int(M[r,j]),-1,P)%P
        o=np.nonzero(M[:,j])[0]; o=o[o!=r]; M[o]=(M[o]-M[o,j][:,None]*M[r]%P)%P
        piv.append(j); r+=1
        if r==len(M): break
    fr=[j for j in range(D) if j not in set(piv)]
    x=np.zeros(D,dtype=np.int64); x[piv]=-M[:r,D]%P
    K=np.zeros((len(fr),D),dtype=np.int64)
    for k,f in enumerate(fr): K[k,f]=1; K[k,piv]=-M[:r,f]%P
    return x,K
def points(c):
    base,dcon,lim=c; x,K=nullsp(base); _,Kd=nullsp(dcon); GG=G.astype(object); out=[]
    gx=GG[:,:D]@x.astype(object)+GG[:,D]; gK=(GG[:,:D]@K.T.astype(object))%P; gd=(GG[:,:D]@Kd.T.astype(object))%P
    for _ in range(npt):
        a=np.array([rnd() for _ in K],dtype=object); b=np.array([rnd() for _ in Kd],dtype=object)
        out.append((np.append((gx+gK@a)%P,1).astype(np.int64),np.append((gd@b)%P,0).astype(np.int64),lim))
    return out
def rowsfor(mi,pt):
    g0,g1,lim=pt; pol=np.zeros((mlen+1,len(mi)),dtype=np.int64); pol[0]=1
    for c in range(mlen):
        a,b=g0[mi[:,c]],g1[mi[:,c]]; new=pol*a%P; new[1:]=(new[1:]+pol[:-1]*b)%P; pol=new
    return pol[max(lim+1,0):]
def rank(M):
    r=0; m=M.shape[0]
    for j in range(M.shape[1]):
        h=np.nonzero(M[r:,j])[0]
        if len(h)==0: continue
        if h[0]: M[[r,r+h[0]]]=M[[r+h[0],r]]
        M[r,j:]=M[r,j:]*pow(int(M[r,j]),-1,P)%P
        o=r+1+np.nonzero(M[r+1:,j])[0]
        if len(o): M[o,j:]=(M[o,j:]-M[o,j][:,None]*M[r,j:]%P)%P
        r+=1
        if r==m: break
    return r
big=max(map(len,sec.values()),default=0);
if __import__('os').environ.get('COUNT'): print('  sectors',len(sec),'largest',big); sys.exit()
npt=big//max(1,len(conds))+12
print('  sectors',len(sec),'largest',big,'points per condition',npt,flush=True)
PT=[p for c in conds for p in points(c)]
def job(it):
    p,ks=it; mi=MI[ks]; out=[]; tot=0
    for a in range(len(PT)): out.append(rowsfor(mi,PT[a]))
    M=np.concatenate(out); g=np.random.default_rng(1)
    if len(M)>len(ks)+40:                                     # random compression keeps the rank with probability 1-O(1/P)
        C=np.zeros((len(ks)+40,len(ks)),dtype=np.int64)
        for s0 in range(0,len(M),len(C)):
            B_=M[s0:s0+len(C)]; q=g.permutation(len(C))[:len(B_)]
            C[q]=(C[q]+B_*g.integers(1,P,size=(len(B_),1))%P)%P
        full=rank(C); 
        if full<len(ks): full=rank(M)
    else: full=rank(M)
    return p,len(ks),full
with ThreadPoolExecutor(4) as ex: res=list(ex.map(job,sorted(sec.items(),key=lambda x:-len(x[1]))))
free=[(len(p),k,r) for p,k,r in res if r<k]
print('  rank',sum(r for _,_,r in res),'of',len(mons),'=> free solutions',sum(k-r for _,k,r in res),'(eps.eps pairs, unknowns, rank):',free[:12],'time %.1f'%(time.time()-t0),flush=True)
