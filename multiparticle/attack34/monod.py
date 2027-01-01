"""Dimension of the residue space allowed by monodromy at s_I=-k (zero in orderings where I is not planar), and of all solutions at s_I=+K."""
import numpy as np, itertools, sys
from math import factorial
rng=np.random.default_rng(3)
def kin(n,I,val):
    pr=list(itertools.combinations(range(n),2)); ix={p:i for i,p in enumerate(pr)}
    rows=[[1.0 if i in p else 0 for p in pr] for i in range(n)]+[[1.0 if p[0] in I and p[1] in I else 0 for p in pr]]
    M=np.array(rows); b=np.zeros(n+1); b[-1]=val
    x=rng.normal(size=len(pr)); x-=np.linalg.pinv(M)@(M@x-b)
    return lambda i,j:x[ix[min(i,j),max(i,j)]]
def null(n,I,val,kill):
    s=kin(n,I,val); idx={}
    def key(o):
        k=o.index(0); o=o[k:]+o[:k]; r=(o[0],)+o[:0:-1]
        return (o,1) if o<=r else (r,(-1)**n)
    for p in itertools.permutations(range(1,n)): idx.setdefault(key((0,)+p)[0],len(idx))
    def planar(o): 
        m=[o[i] in I for i in range(n)]; return sum(m[i]!=m[i-1] for i in range(n))==2
    G=np.zeros((len(idx),)*2,complex)
    for l in range(n):
        for p in itertools.permutations([x for x in range(n) if x!=l]):
            if p[-1]!=min(p): continue
            r=np.zeros(len(idx),complex); ph=0
            for j in range(n-1):
                k,sg=key(p[:j]+(l,)+p[j:]); r[idx[k]]+=sg*np.exp(1j*np.pi*ph); ph+=s(l,p[j])
            for q in (r,r.conj()): G+=np.outer(q.conj(),q)
    keep=[i for o,i in idx.items() if not kill or planar(o)]
    e=np.linalg.eigvalsh(G[np.ix_(keep,keep)]); return int((e<1e-9*e[-1]).sum()),e
for n in (4,5,6,7):
    for m in range(2,n//2+1):
        I=set(range(m)); 
        print('n',n,'|I|',m,'rank Res F expected',factorial(m-2)*factorial(n-m-2),'allowed at s_I=-1,-2,-3:',[null(n,I,-k,True)[0] for k in (1,2,3)],
          'generic s_I',null(n,I,-.37,True)[0],'| all orderings, s_I=+1:',null(n,I,1,False)[0],'generic:',null(n,I,.37,False)[0],flush=True)
