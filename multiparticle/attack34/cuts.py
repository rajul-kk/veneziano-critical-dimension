"""Monodromy on multi-channel cuts: dimension of residue vectors with several compatible channels at levels (expected 1 once n-4 or n-3 channels are cut),
and equality of |entries| of the maximal-residue vector over the orderings compatible with the tree."""
import numpy as np, itertools
rng=np.random.default_rng(4)
def run(n,cuts):
    pr=list(itertools.combinations(range(n),2)); ix={p:i for i,p in enumerate(pr)}
    M=np.array([[float(i in p) for p in pr] for i in range(n)]+[[float(set(p)<=set(I)) for p in pr] for I,_ in cuts]); b=np.array([0.]*n+[-k for _,k in cuts])
    x=rng.normal(size=len(pr)); x-=np.linalg.pinv(M)@(M@x-b); s=lambda i,j:x[ix[min(i,j),max(i,j)]]
    def key(o):
        k=o.index(0); o=o[k:]+o[:k]; r=(o[0],)+o[:0:-1]; return (o,1) if o<=r else (r,(-1)**n)
    idx={}
    for p in itertools.permutations(range(1,n)): idx.setdefault(key((0,)+p)[0],len(idx))
    pl=lambda o,I:sum((o[i] in I)!=(o[i-1] in I) for i in range(n))==2
    G=np.zeros((len(idx),)*2,complex)
    for l in range(n):
        for p in itertools.permutations([y for y in range(n) if y!=l]):
            if p[-1]!=min(p): continue
            r=np.zeros(len(idx),complex); ph=0
            for j in range(n-1):
                k,g=key(p[:j]+(l,)+p[j:]); r[idx[k]]+=g*np.exp(1j*np.pi*ph); ph+=s(l,p[j])
            for q in (r,r.conj()): G+=np.outer(q.conj(),q)
    keep=[i for o,i in idx.items() if all(pl(o,I) for I,_ in cuts)]
    w,v=np.linalg.eigh(G[np.ix_(keep,keep)]); d=int((w<1e-9*w[-1]).sum()); a=np.abs(v[:,0]); return d,len(keep),a.max()/a.min()
A,B,C,D,E=(0,1),(0,1,2),(4,5),(2,3),(3,4)
for n,c in ((5,[(A,1)]),(5,[(A,2),(E,1)]),(6,[(A,1),(B,2)]),(6,[(A,2),(C,1)]),(6,[(A,1),(D,3)]),(6,[(A,2),(B,3),(C,1)]),(6,[(A,2),(D,1),(C,2)])):
    d,m,r=run(n,c); print('n',n,'cuts',c,'dimension',d,'of',m,'orderings; max/min |entry| %.6f'%r if len(c)==n-3 else '')
